#!/usr/bin/env python3
"""Zhao-lab chromosomal integration sites (Xu et al. 2025, PMID 39956426) for IFO0880Cyc.

Source: Illinois Data Bank IDB-4854964 (CC BY), Tables S2/S3/S4, downloaded to
ref/zhao_sites/. The sites were found with CRISPR-COPIES on NCBI GCA_000988875.2, whose
sequences are identical to the JGI v4 scaffolds (out/rt_ncbi_jgi_scaffolds.tsv, all 30
identical and same orientation), so coordinates carry over unchanged. Flanking genes are
given as NCBI locus tags AAT19DRAFT_<n>, where <n> is the JGI protein ID = our PID_<n>.

Writes, run from cabbi_biocyc/:
  out/rt_integration_sites.tsv        all 1,937 predicted sites on scaffold coordinates
  out/rt_integration_sites.gff3       genome-browser track (21 characterized sites)
  registry/gene_edits_integration.tsv gene notes for the flanking genes (fed to gene_edits.py)
"""
import csv, collections, glob, os, re

PMID = "39956426"
REF = "ref/zhao_sites/"
SRC = {"TableS2_GenomeWideIntegrationSites.txt": "genome-wide",
       "TableS3_TranscriptomicSiteSelection.txt": "transcriptomic",
       "TableS4_ExperimentalCharacterizationSites.txt": "characterized"}
EFF = "Integration efficiency (number of correct colonies/total colonies picked)"


def read(name):
    with open(REF + name, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pid(locus):
    """AAT19DRAFT_10333 -> PID_10333; tRNA genes (AAT19DRAFT_t13) have no protein ID."""
    n = locus.split("_", 1)[1]
    return "PID_" + n if n.isdigit() else ""


def build_genes():
    g = {}
    for f in glob.glob("build/ifo0880/*.pf"):
        scaf, cur = os.path.basename(f)[:-3], None
        for l in open(f):
            k, _, v = l.rstrip("\n").partition("\t")
            if k == "ID":
                cur = g.setdefault(v, {"scaffold": scaf, "name": ""})
            elif k == "NAME":
                cur["name"] = v
            elif k in ("STARTBASE", "ENDBASE"):
                cur[k.lower()] = int(v)
    return g


def main():
    scaf = {r["ncbi_accession"]: r for r in csv.DictReader(open("out/rt_ncbi_jgi_scaffolds.tsv"), delimiter="\t")}
    assert all(r["match"] == "identical" and r["strand"] == "+" for r in scaf.values())
    genes = build_genes()

    sites, warn = {}, collections.Counter()
    for fn, kind in SRC.items():
        for r in read(fn):
            s = scaf[r["Accession"]]
            loc = int(r["Location"])
            key = r["ID"]   # CRISPR-COPIES site ID: unique in Table S2 and used by S3/S4
            rec = sites.setdefault(key, {
                "scaffold": s["jgi_scaffold"], "location": loc, "ncbi_accession": r["Accession"],
                "strand": r["Strand"], "left_gene": pid(r["Left Gene"]), "right_gene": pid(r["Right Gene"]),
                "left_locus_tag": r["Left Gene"], "right_locus_tag": r["Right Gene"],
                "intergenic_size": r["Intergenic Size"], "relative_orientation": r["Relative Orientation"],
                "guide_sequence": r["Guide Sequence"], "pam": r["PAM"], "gc_content": r["GC Content"],
                "copies_id": r["ID"], "levels": set(), "site_name": "", "criteria": "", "efficiency": "",
                "efficiency_pct": "", "left_gene_expr": r.get("Left Gene Expr", ""),
                "right_gene_expr": r.get("Right Gene Expr", "")})
            rec["levels"].add(kind)
            if kind == "characterized":
                rec["site_name"] = r["Sites"]
                rec["criteria"] = r["Criteria"]
                e = r[EFF]
                rec["efficiency"] = e
                m = re.fullmatch(r"(\d+)of(\d+)", e.strip())
                assert m, e
                rec["efficiency_pct"] = "%.0f" % (100 * int(m.group(1)) / int(m.group(2)))
            # sanity: the site should sit between its two flanking genes
            for side in ("left", "right"):
                g = genes.get(rec[side + "_gene"])
                if g:
                    if g["scaffold"] != rec["scaffold"]:
                        warn["flanking gene on another scaffold"] += 1
                    lo, hi = sorted((g["startbase"], g["endbase"]))
                    if lo <= loc <= hi:
                        warn["site inside a gene"] += 1

    assert len(sites) == 1937, len(sites)
    rows = sorted(sites.values(), key=lambda r: (int(r["scaffold"].split("_")[1]), r["location"]))
    for r in rows:
        r["levels"] = "+".join(sorted(r.pop("levels")))
    cols = ["scaffold", "location", "strand", "site_name", "criteria", "efficiency", "efficiency_pct",
            "levels", "left_gene", "right_gene", "left_locus_tag", "right_locus_tag", "intergenic_size",
            "relative_orientation", "left_gene_expr", "right_gene_expr", "guide_sequence", "pam",
            "gc_content", "copies_id", "ncbi_accession"]
    with open("out/rt_integration_sites.tsv", "w", newline="") as o:
        w = csv.DictWriter(o, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    chars = [r for r in rows if r["site_name"]]
    with open("out/rt_integration_sites.gff3", "w") as o:
        o.write("##gff-version 3\n")
        o.write("# Characterized chromosomal integration sites for R. toruloides IFO0880.\n")
        o.write("# Xu et al. 2025, Metab Eng 89:22-32, PMID:%s; data IDB-4854964 (CC BY).\n" % PMID)
        o.write("# Coordinates: JGI Rhoto_IFO0880_4 scaffolds (= NCBI GCA_000988875.2, identical).\n")
        for r in chars:
            attrs = ("ID=%s;Name=%s;efficiency=%s;efficiency_percent=%s;criteria=%s;"
                     "left_gene=%s;right_gene=%s;guide=%s;pam=%s" %
                     (r["site_name"], r["site_name"], r["efficiency"], r["efficiency_pct"],
                      r["criteria"], r["left_gene"], r["right_gene"], r["guide_sequence"], r["pam"]))
            o.write("\t".join([r["scaffold"], "Xu_et_al_2025", "transgene_insertion_site",
                               str(r["location"]), str(r["location"] + 22), ".", r["strand"], ".", attrs]) + "\n")

    # GFF2 "tracks" files for the Pathway Tools genome browser (Tracks button).
    # The browser's track format is GFF version 2 and it IGNORES the seqname column,
    # drawing every feature on whichever replicon is displayed, so write one file per
    # scaffold. Name is shown above a feature and Note below it; score sets the colour.
    tdir = "out/rt_integration_tracks"
    os.makedirs(tdir, exist_ok=True)
    for old in glob.glob(tdir + "/*.gff"):
        os.remove(old)
    per_scaffold = collections.defaultdict(list)
    for r in chars:
        per_scaffold[r["scaffold"]].append(r)
    for sc, rs in sorted(per_scaffold.items()):
        with open("%s/%s_integration_sites.gff" % (tdir, sc), "w") as o:
            o.write("##color blue\n")
            for r in sorted(rs, key=lambda x: x["location"]):
                note = ("%s criteria, integration efficiency %s%% (%s correct colonies), between %s "
                        "and %s" % (r["criteria"], r["efficiency_pct"],
                                    r["efficiency"].replace("of", " of "),
                                    r["left_gene"], r["right_gene"]))
                o.write("\t".join([sc, "Xu_et_al_2025", "integration_site", str(r["location"]),
                                   str(r["location"] + 22), r["efficiency_pct"], r["strand"], ".",
                                   'Name=%s; Note="%s"' % (r["site_name"], note)]) + "\n")

    # gene notes: one per flanking gene of a characterized site
    per_gene = collections.defaultdict(list)
    for r in chars:
        for side, other in (("left", "right"), ("right", "left")):
            if r[side + "_gene"]:
                per_gene[r[side + "_gene"]].append((r, side, other))
    edits = []
    for g, items in sorted(per_gene.items(), key=lambda kv: int(kv[0][4:])):
        parts = []
        for r, side, other in sorted(items, key=lambda x: x[0]["site_name"]):
            parts.append(
                "%s lies in the intergenic region of %s bp between this gene and %s, on the %s side of "
                "this gene. It was predicted under the %s criteria, and integration succeeded in %s of the "
                "colonies tested (%s%%)" %
                (r["site_name"], r["intergenic_size"], r[other + "_gene"] or r[other + "_locus_tag"],
                 "right" if side == "left" else "left", r["criteria"].lower(),
                 r["efficiency"].replace("of", " of "), r["efficiency_pct"]))
        edits.append({"gene_id": g, "current_name": "", "action": "comment",
                      "value": ("Neighbour of a chromosomal integration site characterized in IFO0880 by Xu et "
                                "al. 2025, who tested 21 CRISPR-Cas9 sites predicted with CRISPR-COPIES and "
                                "found 12 with an integration efficiency of 50% or more. " + "; ".join(parts) +
                                ". The sites are intergenic, so integration does not disrupt this gene, but a "
                                "construct inserted there sits next to it. Full site table: "
                                "out/rt_integration_sites.tsv; data: Illinois Data Bank IDB-4854964."),
                      "pmid": PMID, "source": "Xu 2025 Table S4", "status": "apply",
                      "why": "flanking gene of a characterized integration site"})
    with open("registry/gene_edits_integration.tsv", "w", newline="") as o:
        w = csv.DictWriter(o, ["gene_id", "current_name", "action", "value", "pmid", "source", "status", "why"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(edits)

    print("out/rt_integration_sites.tsv        %d sites (%d characterized)" % (len(rows), len(chars)))
    print("out/rt_integration_sites.gff3       %d features" % len(chars))
    print("registry/gene_edits_integration.tsv %d gene notes" % len(edits))
    print("out/rt_integration_tracks/           %d GFF2 track files (one per scaffold)" % len(per_scaffold))
    print("levels:", dict(collections.Counter(r["levels"] for r in rows)))
    print("checks:", dict(warn) or "all sites are intergenic and on the expected scaffold")


if __name__ == "__main__":
    main()
