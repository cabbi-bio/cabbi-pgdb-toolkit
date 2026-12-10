#!/usr/bin/env python3
"""Turn Dubinkina 2024's SD108 expression data into Omics Viewer files for SD108Cyc.

    python3 scripts/dubinkina_omics.py extract    stage 1 -- pull the SD108 columns out of Table S2
    python3 scripts/dubinkina_omics.py build      stage 2 -- map gene IDs and write the omics files

Dubinkina profiled 12 I. orientalis strains across acid stress. SD108 is one of them, and carries
the most samples of any strain: 27, being nine conditions in triplicate.

**The gene identifiers are the obstacle.** The paper mapped its reads to *Pichia kudriavzevii*
CBS573 as annotated by JGI Mycocosm (portal `Pickud1`), so Table S2 is keyed on `jgi.p|Pickud1|N`.
SD108Cyc is keyed on `JL09_g####` locus tags from GenBank GCA_000764455.1. These are different
annotations of different strains, so the two ID sets have no shared numbering and nothing to join
on but sequence.

Bridging them needs the Pickud1 protein FASTA from JGI Mycocosm:

    https://mycocosm.jgi.doe.gov/Pickud1/Pickud1.home.html  ->  Download -> filtered proteins

That download needs a JGI account. Save it as ref/dubinkina2024/Pickud1_proteins.fasta and stage 2
will do the rest: reciprocal best hits against the SD108 proteins with scripts/rbh_pair.py, then
the omics files.

Stage 1 needs none of that and runs now.
"""

import os
import re
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
XLSX = os.path.join(HERE, "ref/dubinkina2024/TableS2_TPM.xlsx")
TPM = os.path.join(HERE, "out/io_dubinkina_sd108_tpm.tsv")
PICKUD = os.path.join(HERE, "ref/dubinkina2024/Pickud1_proteins.fasta")

# Sample-column name -> condition. The acid treatments are deliberately left unnamed: the growth
# condition convention has no way to record a compound's concentration yet, so 40 g/L and 80 g/L
# of the same acid would collide on one identifier. That is open meeting item E.
CONDITIONS = {
    "0h_ctrl":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-5.5", "control, pH 5.5"),
    "0h_pH3":   ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-3.0", "pH 3.0, at 0 h"),
    "1h_pH25":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.5", "pH 2.5, 1 h"),
    "1h_pH20":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.0", "pH 2.0, 1 h"),
    "1h_pH15":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-1.5", "pH 1.5, 1 h"),
}
UNNAMEABLE = {
    "1h_40_3HP": "3-hydroxypropanoic acid, 40 g/L, 1 h",
    "1h_80_3HP": "3-hydroxypropanoic acid, 80 g/L, 1 h",
    "1h_40_citraM": "citramalate, 40 g/L, 1 h",
    "1h_80_citraM": "citramalate, 80 g/L, 1 h",
}


def extract():
    try:
        from openpyxl import load_workbook
    except ImportError:
        sys.exit("needs openpyxl:  pip3 install openpyxl")
    if not os.path.exists(XLSX):
        sys.exit("missing %s -- see ref/README.md" % XLSX)

    wb = load_workbook(XLSX, read_only=True, data_only=True)
    ws = wb["Table S2"]
    rows = ws.iter_rows(min_row=2, values_only=True)
    hdr = [h for h in next(rows) if h is not None]
    sd_idx = [(i, h) for i, h in enumerate(hdr) if "SD108" in str(h)]
    if not sd_idx:
        sys.exit("no SD108 columns found in Table S2")

    out = [["gene_id_pickud1"] + [h for _, h in sd_idx]]
    n = 0
    for r in rows:
        gid = r[0]
        if gid is None:
            continue
        out.append([str(gid)] + ["" if r[i] is None else repr(round(float(r[i]), 4))
                                 for i, _ in sd_idx])
        n += 1
    wb.close()

    os.makedirs(os.path.dirname(TPM), exist_ok=True)
    with open(TPM, "w") as fh:
        for row in out:
            fh.write("\t".join(row) + "\n")

    print("%s" % TPM)
    print("  %d genes x %d SD108 samples" % (n, len(sd_idx)))
    groups = {}
    for _, h in sd_idx:
        key = re.sub(r"^SD108_", "", str(h))
        key = re.sub(r"_rep\d+$", "", key)
        groups[key] = groups.get(key, 0) + 1
    print("  conditions:")
    for k in sorted(groups):
        name = CONDITIONS.get(k, (None,))[0]
        note = name if name else "NOT NAMEABLE YET -- %s (meeting item E)" % UNNAMEABLE.get(k, k)
        print("    %-14s n=%d  %s" % (k, groups[k], note))
    print("\nStage 2 needs %s" % os.path.relpath(PICKUD, HERE))
    print("See this script's docstring for where to get it.")


def build():
    if not os.path.exists(TPM):
        sys.exit("run `extract` first")
    if not os.path.exists(PICKUD):
        sys.exit(
            "missing %s\n\n"
            "Table S2 is keyed on JGI Mycocosm Pickud1 gene models, and SD108Cyc is keyed on\n"
            "GenBank JL09_g#### locus tags. Nothing joins them but sequence, so the Pickud1\n"
            "protein FASTA is required:\n\n"
            "    https://mycocosm.jgi.doe.gov/Pickud1/Pickud1.home.html -> Download -> proteins\n\n"
            "A JGI account is needed for that download."
            % os.path.relpath(PICKUD, HERE)
        )
    sys.exit("stage 2 is not written yet -- the mapping input has never been available to test against")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "extract"
    {"extract": extract, "build": build}.get(cmd, lambda: sys.exit(__doc__))()
