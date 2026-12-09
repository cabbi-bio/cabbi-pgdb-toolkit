#!/usr/bin/env python3
"""Match a genome-scale model's genes to the JGI genome annotation the PGDB was built from.

This is step 1 of the settled method: match genes by JGI protein ID, and list
what does not match rather than guessing. It needs only the model JSON and the
GFF3 in the PGDB's input/ directory, so it runs before any flat-file export and
without a Pathway Tools licence.

Usage:
    python3 genome_model_crosswalk.py --model iRhtoC.json --gff <pgdb>/input/*.gff3 \
        -o out/crosswalk.tsv
"""
import argparse, collections, csv, json, re, sys

PSEUDO = {"SPONT", "UNKNOWN", "TRUE"}


def parse_gff(path):
    """Return {proteinId: (gene_id, scaffold, start, end, strand, name)} and scaffold stats."""
    prot, scaffolds = {}, collections.Counter()
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(
                (k, v) for k, _, v in (a.partition("=") for a in f[8].split(";")) if k)
            pid = attrs.get("proteinId")
            scaffolds[f[0]] += 1
            if pid:
                prot[pid] = (attrs.get("ID", ""), f[0], f[3], f[4], f[6],
                             attrs.get("Name", ""))
    return prot, scaffolds


def model_genes(path):
    """Return {model_gene_id: (protein_id, common_name, sc_id)} from a COBRA JSON.

    iRhto stores the JGI protein id in `notes.protein_id` as e.g. "RT08802",
    which is JGI proteinId 8802 -- NOT the model's own gene id (`rt0434`).
    Confusing the two matches almost nothing, so the prefix is parsed explicitly.
    `annotation.sc_id` is the S. cerevisiae (SGD) cross-reference.
    """
    model = json.load(open(path))
    out = {}
    for g in model.get("genes", []):
        gid = g.get("id", "")
        if gid in PSEUDO:
            continue
        notes = g.get("notes") or {}
        ann = g.get("annotation") or {}
        raw = notes.get("protein_id")
        pid = None
        if raw:
            m = re.fullmatch(r"[Rr][Tt]0*(\d+)", str(raw))
            pid = m.group(1) if m else str(raw)
        out[gid] = (pid, g.get("name") or "", ann.get("sc_id") or "")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    prot, scaffolds = parse_gff(args.gff)
    genes = model_genes(args.model)

    print("GFF3 : %d gene features, %d with a proteinId, %d scaffolds" %
          (sum(scaffolds.values()), len(prot), len(scaffolds)))
    named = sorted(scaffolds, key=lambda s: (len(s), s))
    print("       scaffolds present (first 12): %s" % ", ".join(named[:12]))
    for want in ("scaffold_3", "scaffold_4", "scaffold_5"):
        print("       %-12s %s" % (want,
              "present (%d genes)" % scaffolds[want] if want in scaffolds else "ABSENT"))

    matched, unmatched, nopid = [], [], []
    for gid, (pid, name, sc) in sorted(genes.items()):
        if pid is None:
            nopid.append(gid)
        elif pid in prot:
            matched.append((gid, pid, name, sc) + prot[pid])
        else:
            unmatched.append((gid, pid, name, sc))

    with open(args.out, "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["model_gene", "protein_id", "model_name", "sc_id", "status",
                    "gff_gene_id", "scaffold", "start", "end", "strand", "gff_name"])
        for row in matched:
            w.writerow([row[0], row[1], row[2], row[3], "matched"] + list(row[4:]))
        for gid, pid, name, sc in unmatched:
            w.writerow([gid, pid, name, sc, "protein_id_not_in_genome"] + [""] * 6)
        for gid in nopid:
            w.writerow([gid, "", genes[gid][1], genes[gid][2],
                        "no_protein_id_in_model"] + [""] * 6)

    print("\nModel: %d real genes (pseudo-genes dropped)" % len(genes))
    print("  matched to genome        : %d" % len(matched))
    print("  protein id not in genome : %d  %s" %
          (len(unmatched), [u[0] for u in unmatched[:8]]))
    print("  no protein id in model   : %d  %s" % (len(nopid), nopid[:8]))
    print("  model genes with a name  : %d" % sum(1 for v in genes.values() if v[1]))
    print("  model genes with an sc_id: %d" % sum(1 for v in genes.values() if v[2]))
    print("\nwrote %s" % args.out)


if __name__ == "__main__":
    main()
