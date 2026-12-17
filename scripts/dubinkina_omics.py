#!/usr/bin/env python3
"""Turn Dubinkina 2024's SD108 expression data into Omics Viewer files for SD108Cyc.

    python3 scripts/dubinkina_omics.py extract    stage 1 -- pull the SD108 columns out of Table S2
    python3 scripts/dubinkina_omics.py build      stage 2 -- map gene IDs and write the omics files
    python3 scripts/dubinkina_omics.py build --upper     same, but upper-case the gene IDs

PathoLogic upper-cases gene frame IDs when it builds, keeping the mixed-case spelling as a
synonym, so `JL09_g1` should resolve in the Omics Viewer. If a test load shows it does not,
re-run with --upper.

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

import glob
import gzip
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
XLSX = os.path.join(HERE, "ref/dubinkina2024/TableS2_TPM.xlsx")
TPM = os.path.join(HERE, "out/io_dubinkina_sd108_tpm.tsv")
PICKUD = os.path.join(HERE, "ref/dubinkina2024/Pickud1_proteins.fasta")
# JGI's download keeps its own name and is gzipped, so take whatever Pickud1 protein file is
# there rather than making anyone rename it.
PICKUD_GLOBS = [
    "ref/dubinkina2024/Pickud1*proteins*.fasta",
    "ref/dubinkina2024/Pickud1*proteins*.aa.fasta",
    "ref/dubinkina2024/Pickud1*proteins*.fasta.gz",
    "ref/dubinkina2024/Pickud1*proteins*.aa.fasta.gz",
    "ref/dubinkina2024/Pickud1*.aa.fasta.gz",
]
SD108_FAA = os.path.join(HERE, "ref/ncbi_io/ncbi_dataset/data/GCA_000764455.1/protein.faa")
PAIRS = os.path.join(HERE, "out/io_sd108_pickud1_rbh.tsv")
OMICS = os.path.join(HERE, "omics")

# JGI FASTA headers vary by portal and vintage. Table S2 keys on the numeric protein ID in
# "jgi.p|Pickud1|N", so whichever header form the download uses, we reduce it to that N.
PICKUD_HEADER_PATTERNS = [
    r"jgi\.p\|Pickud1\|(\d+)",
    r"jgi\|Pickud1\|(\d+)",
    r"^Pickud1\|(\d+)",
    r"^(\d+)\b",
]

# Sample-column name -> condition.
#
# The acid treatments carry a dose, which the convention could not record until the
# `conc-<compound>-<value><unit>` modifier was adopted (meeting item E, decision 2). The unit
# suffix follows the `stress-3hp-20gl` example already documented in scripts/conditions.py --
# without it, "40" does not say 40 of what.
#
# Methods, Dubinkina 2024: all cultures are YNB broth with amino acids and 2% glucose. The HCl
# series is "YNB broth of various pHs adjusted by HCl"; for the acids, "the pH of the YNB broth
# containing 3-HP and citramalate was adjusted to pH 3 using HCl". So the acid conditions are
# pH 3.0, and differ from each other only in compound and dose.
#
# These identifiers carry no `medium-ynb`, matching their five siblings below. Every Dubinkina
# condition is YNB and ought to say so; adding it is a separate migration, since it would rename
# conditions already published in two omics files. See STATUS.md.
CONDITIONS = {
    "0h_ctrl":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-5.5", "control, pH 5.5"),
    "0h_pH3":   ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-3.0", "pH 3.0, at 0 h"),
    "1h_pH25":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.5", "pH 2.5, 1 h"),
    "1h_pH20":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.0", "pH 2.0, 1 h"),
    "1h_pH15":  ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-1.5", "pH 1.5, 1 h"),
}
# The acid treatments. Kept in their own file rather than folded into CONDITIONS: they are a
# separate experiment with its own pH 3.0 baseline, not another point on the HCl pH series.
ACIDS = {
    "1h_40_3HP": ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-40gl_ph-3.0",
                  "3-hydroxypropanoic acid, 40 g/L, 1 h, pH 3.0"),
    "1h_80_3HP": ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-80gl_ph-3.0",
                  "3-hydroxypropanoic acid, 80 g/L, 1 h, pH 3.0"),
    "1h_40_citraM": ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-40gl_ph-3.0",
                     "citramalate, 40 g/L, 1 h, pH 3.0"),
    "1h_80_citraM": ("io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-80gl_ph-3.0",
                     "citramalate, 80 g/L, 1 h, pH 3.0"),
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
        note = name if name else ACIDS.get(k, (k,))[0]
        print("    %-14s n=%d  %s" % (k, groups[k], note))
    print("\nStage 2 needs %s" % os.path.relpath(PICKUD, HERE))
    print("See this script's docstring for where to get it.")


def find_pickud():
    """Locate the Pickud1 protein FASTA, decompressing a .gz copy if that is what was downloaded."""
    if os.path.exists(PICKUD):
        return PICKUD
    for pat in PICKUD_GLOBS:
        for hit in sorted(glob.glob(os.path.join(HERE, pat))):
            if not hit.endswith(".gz"):
                return hit
            plain = hit[:-3]
            if not os.path.exists(plain):
                with gzip.open(hit, "rb") as fi, open(plain, "wb") as fo:
                    shutil.copyfileobj(fi, fo)
                print("  decompressed %s" % os.path.relpath(plain, HERE))
            return plain
    return None


def pick_header_pattern(path):
    """Work out which header form this FASTA uses, rather than assuming one."""
    heads = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                heads.append(line[1:].strip())
                if len(heads) >= 50:
                    break
    if not heads:
        sys.exit("%s has no FASTA headers" % path)
    for pat in PICKUD_HEADER_PATTERNS:
        hits = sum(1 for h in heads if re.search(pat, h))
        if hits >= max(1, len(heads) // 2):
            return pat, hits, len(heads)
    sys.exit(
        "cannot find a Pickud1 protein ID in these headers, so the file cannot be joined to\n"
        "Table S2. First few headers:\n  %s\n\n"
        "Expected the numeric ID used by 'jgi.p|Pickud1|N'. If the download uses another form,\n"
        "add its pattern to PICKUD_HEADER_PATTERNS." % "\n  ".join(heads[:3])
    )


def run_rbh():
    pat, hits, seen = pick_header_pattern(PICKUD)
    print("  Pickud1 headers: %d of first %d matched %s" % (hits, seen, pat))
    cmd = [sys.executable, os.path.join(HERE, "scripts/rbh_pair.py"),
           "--a", SD108_FAA, "--a-id", r"(JL09_g\d+)",
           "--b", PICKUD, "--b-id", pat,
           "-o", PAIRS]
    print("  running reciprocal best hits (this takes a few minutes)")
    r = subprocess.run(cmd)
    if r.returncode != 0:
        sys.exit("rbh_pair.py failed")


def load_pairs():
    """Pickud1 protein ID -> SD108 locus tag, confident reciprocal best hits only."""
    m, ambiguous = {}, 0
    with open(PAIRS) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ia, ib = hdr.index("a_id"), hdr.index("b_id")
        ic, icl = hdr.index("confident"), hdr.index("class")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= max(ia, ib, ic, icl):
                continue
            if f[icl] != "RBH" or f[ic] not in ("yes", "True", "true", "1"):
                continue
            if not f[ib]:
                continue
            if f[ib] in m:          # two SD108 genes claiming one Pickud1 gene
                ambiguous += 1
                continue
            m[f[ib]] = f[ia]
    return m, ambiguous


def build():
    if not os.path.exists(TPM):
        sys.exit("run `extract` first")
    located = find_pickud()
    if not located:
        sys.exit(
            "missing %s\n\n"
            "Table S2 is keyed on JGI Mycocosm Pickud1 gene models, and SD108Cyc is keyed on\n"
            "GenBank JL09_g#### locus tags. Nothing joins them but sequence, so the Pickud1\n"
            "protein FASTA is required:\n\n"
            "    https://mycocosm.jgi.doe.gov/Pickud1/Pickud1.home.html -> Download -> proteins\n\n"
            "A JGI account is needed for that download."
            % os.path.relpath(PICKUD, HERE)
        )
    globals()["PICKUD"] = located
    print("  Pickud1 proteins: %s" % os.path.relpath(located, HERE))
    if not os.path.exists(SD108_FAA):
        sys.exit("missing SD108 proteins: %s -- run scripts/fetch_ref.py" % SD108_FAA)

    if not os.path.exists(PAIRS):
        run_rbh()
    pairs, ambiguous = load_pairs()
    print("  %d Pickud1 genes map confidently to an SD108 gene" % len(pairs))
    if ambiguous:
        print("  %d dropped: more than one SD108 gene claimed the same Pickud1 gene" % ambiguous)

    # --- read the extracted TPM matrix
    with open(TPM) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        samples = hdr[1:]
        data = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gid = re.sub(r".*\|", "", f[0])          # jgi.p|Pickud1|123 -> 123
            data[gid] = f[1:]

    hit = {g: v for g, v in data.items() if g in pairs}
    print("  %d of %d Table S2 genes carried through to SD108" % (len(hit), len(data)))
    if not hit:
        sys.exit("nothing mapped -- the ID forms in the two files do not correspond")

    # --- group replicate columns by condition
    groups = {}
    for i, sname in enumerate(samples):
        key = re.sub(r"_rep\d+$", "", re.sub(r"^SD108_", "", sname))
        groups.setdefault(key, []).append(i)

    def mean(vals):
        nums = [float(v) for v in vals if v not in ("", None)]
        return sum(nums) / len(nums) if nums else None

    import math
    os.makedirs(OMICS, exist_ok=True)
    written = []

    upper = "--upper" in sys.argv
    if upper:
        print("  writing gene IDs upper-cased (JL09_G1), to match PathoLogic frame IDs")

    def write(path, header, rows):
        if upper:
            rows = [[r[0].upper()] + r[1:] for r in rows]
        with open(path, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
        written.append((path, len(rows)))

    named = [k for k in groups if k in CONDITIONS]
    acids = [k for k in groups if k in ACIDS]
    ctrl = "0h_ctrl"

    # mean TPM per named condition
    rows = []
    for g, vals in sorted(hit.items(), key=lambda kv: pairs[kv[0]]):
        out = [pairs[g]]
        for k in sorted(named):
            m = mean([vals[i] for i in groups[k]])
            out.append("" if m is None else "%.4g" % m)
        rows.append(out)
    write(os.path.join(OMICS, "io_dubinkina2024_rnaseq_tpm_means.tsv"),
          ["gene"] + [CONDITIONS[k][0] for k in sorted(named)], rows)

    # log2 fold change against the pH 5.5 control
    if ctrl in groups:
        rows = []
        for g, vals in sorted(hit.items(), key=lambda kv: pairs[kv[0]]):
            base = mean([vals[i] for i in groups[ctrl]])
            if not base:
                continue
            out = [pairs[g]]
            any_val = False
            for k in sorted(k for k in named if k != ctrl):
                m = mean([vals[i] for i in groups[k]])
                if m is None:
                    out.append("")
                else:
                    out.append("%.4f" % math.log2((m + 1.0) / (base + 1.0)))
                    any_val = True
            if any_val:
                rows.append(out)
        write(os.path.join(OMICS, "io_dubinkina2024_rnaseq_log2fc_vs_ph5.5.tsv"),
              ["gene"] + [CONDITIONS[k][0] for k in sorted(k for k in named if k != ctrl)], rows)

    # the acid treatments, in their own file
    if acids:
        rows = []
        for g, vals in sorted(hit.items(), key=lambda kv: pairs[kv[0]]):
            out = [pairs[g]]
            for k in sorted(acids):
                m = mean([vals[i] for i in groups[k]])
                out.append("" if m is None else "%.4g" % m)
            rows.append(out)
        write(os.path.join(OMICS, "io_dubinkina2024_rnaseq_tpm_acids.tsv"),
              ["gene"] + [ACIDS[k][0] for k in sorted(acids)], rows)

    print()
    for path, n in written:
        print("  %-62s %d genes" % (os.path.relpath(path, HERE), n))
    if acids:
        print("\n  The acid file uses the conc-<compound>-<value><unit> modifier adopted for\n"
              "  meeting item E, so 40 g/L and 80 g/L no longer collide. It is loadable.")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "extract"
    if cmd.startswith("-"):
        cmd = "extract"
    {"extract": extract, "build": build}.get(cmd, lambda: sys.exit(__doc__))()
