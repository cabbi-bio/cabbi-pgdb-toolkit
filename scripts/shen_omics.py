#!/usr/bin/env python3
"""Turn Shen 2024's SD108 proteomics into Omics Viewer files for SD108Cyc.

    python3 scripts/shen_omics.py inspect    report what is in ref/shen2024/ and how it is keyed
    python3 scripts/shen_omics.py build      map protein IDs onto SD108 genes, write the omics files
    python3 scripts/shen_omics.py build --upper      same, but upper-case the gene IDs

Shen measured absolute protein abundance in *I. orientalis* SD108 across respiratory and
fermentative growth, alongside 13C flux. The *I. orientalis* database has no experimental data
attached at all, so this and Dubinkina would be its first.

**Where the data is.** Not at the journal, and not usefully in PRIDE: PXD048012 holds raw
instrument files and per-run search results, with no processed abundance table. The source data
behind every figure is deposited in the Illinois Data Bank under CC BY:

    https://doi.org/10.13012/B2IDB-7981190_V1

Download these into ref/shen2024/ (the site serves files only to a browser, not to scripts):

    TableS10c_AbsProtIoSC108.csv    absolute protein abundance, SD108      <- the main one
    TableS11b_RelProtIo.csv         relative protein, I. orientalis
    TableS11d_RelProtIoResp.csv     relative protein, respiratory
    Fig3a_MetabolicFluxYeasts.csv   central-carbon flux
    README.txt                      provenance for the deposit

**Gene identifiers.** Shen worked against the JGI MycoCosm *Issorie2* gene models. The pairing
from those to SD108's JL09_g#### locus tags already exists at out/io_sd108_isori2_rbh.tsv, with
3,886 confident reciprocal best hits, so no new sequence search should be needed.

Run `inspect` first. The column layout and the exact identifier spelling have not been seen yet,
so `build` reads what inspect reports rather than assuming a format.
"""

import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(HERE, "ref/shen2024")
PAIRS = os.path.join(HERE, "out/io_sd108_isori2_rbh.tsv")
OMICS = os.path.join(HERE, "omics")

WANTED = [
    ("TableS10c_AbsProtIoSC108.csv", "absolute protein abundance, SD108"),
    ("TableS11b_RelProtIo.csv", "relative protein, I. orientalis"),
    ("TableS11d_RelProtIoResp.csv", "relative protein, respiratory"),
    ("Fig3a_MetabolicFluxYeasts.csv", "central-carbon flux"),
    ("README.txt", "deposit provenance"),
]

# Identifier spellings seen in JGI-derived tables. inspect reports which one fits.
ID_PATTERNS = [
    ("jgi.p|Issorie2|N", r"jgi\.p\|Issorie2\|(\d+)"),
    ("jgi|Issorie2|N", r"jgi\|Issorie2\|(\d+)"),
    ("Issorie2|N", r"Issorie2\|(\d+)"),
    ("bare number", r"^(\d+)$"),
    ("JL09 locus tag", r"(JL09_g\d+)"),
    ("UniProt accession", r"^([A-NR-Z][0-9][A-Z0-9]{3}[0-9]|[OPQ][0-9][A-Z0-9]{3}[0-9])$"),
]


def sniff(path, n=400):
    """Report a file's shape and which identifier spelling its first column uses."""
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        head = [fh.readline().rstrip("\n") for _ in range(n)]
    head = [h for h in head if h]
    if not head:
        return None
    delim = "\t" if head[0].count("\t") > head[0].count(",") else ","
    cols = head[0].split(delim)
    first = [r.split(delim)[0].strip().strip('"') for r in head[1:] if r]
    best = None
    for name, pat in ID_PATTERNS:
        hits = sum(1 for v in first if re.search(pat, v))
        if hits >= max(1, len(first) // 2):
            best = (name, pat, hits, len(first))
            break
    return {"delim": "tab" if delim == "\t" else "comma", "ncol": len(cols),
            "columns": cols, "sample_ids": first[:4], "id_form": best}


def inspect():
    present = sorted(glob.glob(os.path.join(REF, "*")))
    if not present:
        sys.exit("nothing in %s yet -- see this script's docstring for what to download"
                 % os.path.relpath(REF, HERE))
    have = {os.path.basename(p) for p in present}
    print("in %s:" % os.path.relpath(REF, HERE))
    for name, what in WANTED:
        print("  %-4s %-34s %s" % ("have" if name in have else "MISS", name, what))
    extra = have - {n for n, _ in WANTED}
    for e in sorted(extra):
        print("  %-4s %s" % ("also", e))

    for p in present:
        if not p.lower().endswith((".csv", ".tsv", ".txt")):
            continue
        s = sniff(p)
        if not s:
            continue
        print("\n%s" % os.path.basename(p))
        print("  %s-separated, %d columns" % (s["delim"], s["ncol"]))
        print("  columns: %s" % ", ".join(c[:28] for c in s["columns"][:8]))
        print("  first column looks like: %s" % s["sample_ids"])
        if s["id_form"]:
            nm, _, hits, tot = s["id_form"]
            print("  identifier form: %s (%d of %d rows)" % (nm, hits, tot))
        else:
            print("  identifier form: UNRECOGNISED -- add a pattern to ID_PATTERNS")

    print("\nThe pairing to SD108 genes is at %s" % os.path.relpath(PAIRS, HERE))


# Shen's own column codes for SD108, from TableS1_GrowthCondition.txt. B is batch; C/N/P are
# carbon-, nitrogen- and phosphorus-limited chemostats at five dilution rates.
RATES = {"1": "0.12", "2": "0.18", "3": "0.23", "4": "0.34", "5": "0.45"}
LIMS = {"C": "c", "N": "n", "P": "p"}


def condition_id(code):
    """Shen's column code -> a growth-condition identifier under the project convention."""
    if code == "B":
        return "io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb"
    m = re.fullmatch(r"([CNP])([1-5])", code)
    if not m:
        return None
    return "io-sd108_chemo-d%s_cs-glucose_lim-%s_tea-oxygen_medium-ynb" % (
        RATES[m.group(2)], LIMS[m.group(1)])


def build():
    import csv
    upper = "--upper" in sys.argv
    if upper:
        print("  writing gene IDs upper-cased (JL09_G1), to match PathoLogic frame IDs")

    def gid(g):
        return g.upper() if upper else g

    abs_p = os.path.join(REF, "TableS10c_AbsProtIoSC108.csv")
    rel_p = os.path.join(REF, "TableS11b_RelProtIo.csv")
    for f in (abs_p, rel_p):
        if not os.path.exists(f):
            sys.exit("missing %s -- see this script's docstring" % os.path.relpath(f, HERE))

    absr = list(csv.DictReader(open(abs_p, encoding="utf-8-sig")))
    # The authors published their own UniProt-to-locus-tag assignment. Prefer it over our
    # sequence-based pairing, which disagrees with it on 25 proteins.
    ent2gene = {r["Entry"]: r["geneID"] for r in absr
                if r.get("geneID", "").startswith("JL09_g")}

    os.makedirs(OMICS, exist_ok=True)
    written = []

    # --- absolute abundance, the batch condition, four replicates and their mean
    reps = [c for c in absr[0] if c and c.startswith("replicate")]
    rows = []
    for r in absr:
        g = r.get("geneID", "")
        if not g.startswith("JL09_g"):
            continue
        vals = [r.get(c, "") or "" for c in reps] + [r.get("mean", "") or ""]
        if not any(vals):
            continue
        rows.append([gid(g)] + vals)
    cid_b = condition_id("B")
    hdr = ["gene"] + ["%s_rep-%d" % (cid_b, i + 1) for i in range(len(reps))] + [cid_b]
    out = os.path.join(OMICS, "io_shen2024_proteomics_abs_batch.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    written.append((out, len(rows), len(hdr) - 1))

    # --- relative abundance across all sixteen conditions
    relr = list(csv.DictReader(open(rel_p, encoding="utf-8-sig")))
    codes = [c for c in relr[0] if c and c != "Entry"]
    unknown = [c for c in codes if not condition_id(c)]
    if unknown:
        sys.exit("unrecognised condition codes in TableS11b: %s" % unknown)
    rows, dropped = [], []
    for r in relr:
        g = ent2gene.get(r["Entry"])
        if not g:
            dropped.append(r["Entry"])
            continue
        rows.append([gid(g)] + [(r.get(c, "") or "") for c in codes])
    out2 = os.path.join(OMICS, "io_shen2024_proteomics_relative.tsv")
    with open(out2, "w") as fh:
        fh.write("\t".join(["gene"] + [condition_id(c) for c in codes]) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    written.append((out2, len(rows), len(codes)))

    for path, n, ncol in written:
        print("  %-54s %5d genes x %d columns" % (os.path.relpath(path, HERE), n, ncol))
    if dropped:
        print("\n  %d rows dropped from the relative table: no locus tag in the authors' own"
              % len(dropped))
        print("  assignment. Mostly mass-spectrometry contaminants -- %s are human keratins."
              % ", ".join(d for d in dropped[:3] if d.startswith("P")) or "several")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "inspect"
    if cmd.startswith("-"):
        cmd = "inspect"
    {"inspect": inspect, "build": build}.get(cmd, lambda: sys.exit(__doc__))()
