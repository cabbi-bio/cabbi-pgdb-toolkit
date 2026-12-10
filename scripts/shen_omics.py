#!/usr/bin/env python3
"""Turn Shen 2024's SD108 proteomics into Omics Viewer files for SD108Cyc.

    python3 scripts/shen_omics.py inspect    report what is in ref/shen2024/ and how it is keyed
    python3 scripts/shen_omics.py build      map protein IDs onto SD108 genes, write the omics files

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


def build():
    sys.exit("run `inspect` first and report what it says -- build is shaped to the real layout, "
             "which has not been seen yet")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "inspect"
    {"inspect": inspect, "build": build}.get(cmd, lambda: sys.exit(__doc__))()
