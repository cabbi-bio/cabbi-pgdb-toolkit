#!/usr/bin/env python3
"""Experimental growth and gene-essentiality observations for IFO0880Cyc.

Source: the Maranas group's iRhto_memote repository (release 2, 2023-03-01), which carries the
EXPERIMENTAL data the iRhto1108 model was validated against, in memote's experiment format:
  data/essentiality/knockout.csv            1,079 genes, essential Yes/No
  data/growth/growth_viability_carbon.csv   13 carbon sources
  data/growth/growth_viability_nitrogen.csv  6 nitrogen sources

These are OBSERVATIONS, not model predictions, and the notes say so. The model's own
predictions (Dinh et al. 2019, Table 3: 84.5% accuracy) are deliberately not loaded; adding
them would need FBA runs and would risk being read as evidence.

Gene essentiality comes from the genome-wide T-DNA insertion study of Coradetti et al. 2018
(PMID 29521624) in IFO0880, as compiled for the model by Dinh et al. 2019 (PMID 31720216).

Model gene IDs (rtNNNN) carry the JGI protein ID in notes.protein_id (RT09990 -> PID_9990).
Release 2 is used, falling back to release 1 for 4 genes dropped since; the two releases agree
on the protein ID for all 1,082 genes they share, so the fallback is safe.

Writes, run from cabbi_biocyc/:
  out/rt_gene_essentiality.tsv            reference table, one row per gene
  registry/gene_edits_essentiality.tsv    gene notes + one organism note, merged by gene_edits.py
"""
import csv, glob, json, os

CORADETTI, DINH = "29521624", "31720216"
MEMOTE = "../iRhto_memote/"
SOURCE = "Coradetti 2018 via iRhto_memote"


def model_gene_pids():
    """model gene id -> PID_<JGI protein id>, release 2 first, release 1 as fallback."""
    out = {}
    for path in (MEMOTE + "model_files/release1/iRhtoC.json", MEMOTE + "model_files/iRhtoC.json"):
        for g in json.load(open(path))["genes"]:
            p = g.get("notes", {}).get("protein_id")
            if p:
                out[g["id"]] = "PID_%d" % int(p[2:])
    return out


def pgdb_ids():
    ids = set()
    for f in glob.glob("build/ifo0880/*.pf"):
        ids |= {l.split("\t")[1].strip() for l in open(f) if l.startswith("ID\t")}
    return ids


def growth_rows():
    """(kind, compound name, grows) for each observation."""
    M = json.load(open(MEMOTE + "model_files/iRhtoC.json"))
    mets = {m["id"]: m.get("name") for m in M["metabolites"]}
    rxns = {r["id"]: r for r in M["reactions"]}
    out = []
    for kind in ("carbon", "nitrogen"):
        for x in csv.DictReader(open(MEMOTE + "data/growth/growth_viability_%s.csv" % kind), delimiter="\t"):
            rx = rxns[x["exchange"]]
            name = mets[list(rx["metabolites"])[0]]
            out.append((kind, name, x["growth"].strip().lower() == "yes"))
    return out


def main():
    g2p, valid = model_gene_pids(), pgdb_ids()
    rows, edits, skipped = [], [], []
    for x in csv.DictReader(open(MEMOTE + "data/essentiality/knockout.csv"), delimiter="\t"):
        gene, ess = x["gene"], x["essential"].strip().lower() == "yes"
        pid = g2p.get(gene)
        if pid not in valid:
            skipped.append(gene)
            continue
        rows.append({"gene_id": pid, "model_gene": gene, "essential": "yes" if ess else "no"})
        note = (
            "Gene essentiality was tested experimentally in IFO0880: this gene was classed as "
            + ("ESSENTIAL (no viable disruption mutant was recovered)" if ess else
               "NOT essential (viable disruption mutants were recovered)")
            + " in the genome-wide T-DNA insertion study of Coradetti et al. 2018, as compiled for "
              "the iRhto1108 metabolic model by Dinh et al. 2019. This is an experimental "
              "observation, not a model prediction. Essentiality here is scored under "
              "nutrient-rich growth (the model pairs this data set with a YPD plus glucose "
              "medium), so genes needed only to make nutrients that a rich medium already "
              "supplies, such as the amino-acid biosynthesis genes ADE2, LEU9 and PRO1, come "
              "out as non-essential.")
        edits.append({"gene_id": pid, "current_name": "", "action": "comment", "value": note,
                      "pmid": CORADETTI, "source": SOURCE, "status": "apply",
                      "why": "experimental gene-essentiality observation"})

    g = growth_rows()
    def names(kind, grows):
        return ", ".join(sorted(n for k, n, ok in g if k == kind and ok == grows))
    org = (
        "Growth substrates tested experimentally in IFO0880 and compiled for the iRhto1108 "
        "metabolic model (Dinh et al. 2019). Supports growth as sole carbon source: %s. Supports "
        "growth as sole nitrogen source: %s. Does not support growth as sole nitrogen source: %s. "
        "These are experimental observations, not model predictions. Gene pages carry the matching "
        "essentiality observations for %d genes (Coradetti et al. 2018 |CITS: [%s]|), of which %d "
        "were classed as essential under nutrient-rich growth." %
        (names("carbon", True), names("nitrogen", True), names("nitrogen", False),
         len(rows), CORADETTI, sum(1 for r in rows if r["essential"] == "yes")))
    edits.append({"gene_id": "ORGANISM", "current_name": "", "action": "comment", "value": org,
                  "pmid": DINH, "source": "iRhto_memote growth viability data", "status": "apply",
                  "why": "experimental growth observations"})

    with open("out/rt_gene_essentiality.tsv", "w", newline="") as o:
        w = csv.DictWriter(o, ["gene_id", "model_gene", "essential"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: int(r["gene_id"][4:])))
    with open("registry/gene_edits_essentiality.tsv", "w", newline="") as o:
        w = csv.DictWriter(o, ["gene_id", "current_name", "action", "value", "pmid", "source",
                               "status", "why"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(edits)

    print("out/rt_gene_essentiality.tsv         %d genes (%d essential, %d not)"
          % (len(rows), sum(1 for r in rows if r["essential"] == "yes"),
             sum(1 for r in rows if r["essential"] == "no")))
    print("registry/gene_edits_essentiality.tsv %d notes (%d gene + 1 organism)" % (len(edits), len(rows)))
    print("growth observations: %d carbon, %d nitrogen (%d negative)"
          % (sum(1 for k, _, _ in g if k == "carbon"), sum(1 for k, _, _ in g if k == "nitrogen"),
             sum(1 for _, _, ok in g if not ok)))
    if skipped:
        print("skipped (no gene in the PGDB): %d %s" % (len(skipped), skipped))


if __name__ == "__main__":
    main()
