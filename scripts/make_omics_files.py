#!/usr/bin/env python3
"""Make Pathway Tools Omics Viewer files for IFO0880 from published Rt datasets.

Every file: tab-delimited, one header row, first column = gene ID as it exists in the
IFO0880 PGDB (PID_<JGI protein id>, the .pf ID / accession), then numeric columns.
Column headers are condition IDs from registry/conditions.tsv (replicates add _rep-N).
Missing values are left blank (never 0).

Datasets
  Jagtap et al. 2021 (PMID 34491401), github raogroupuiuc/rt88_growth
    - authors' limma results (out_conts_new.txt): FC columns are sign(logFC)*2^|logFC|;
      converted back to log2 ratios. Keyed on JGI mRNA_N -> proteinId.
    - log2 CPM per sample (CPM_normalized_log2.txt; edgeR, prior.count=3, low-count filtered)
  Li et al. 2026 (doi:10.1016/j.ymben.2025.08.010), Rt proteomics, Table 4a abs. abundance g/gDCW
    - UniProt -> JGI: paper's Gene ID when it is a JGI GeneCatalog protein, else reciprocal
      best hit to UP000199069 (out/rt_li2026_to_jgi.tsv). Several UniProt entries hitting one
      gene are summed. Unquantified rows are dropped.

usage: make_omics_files.py   (run from cabbi_biocyc/)
"""
import csv, collections, glob, math, os, re, statistics
import openpyxl

OUT = "omics"
REG = {r["condition_id"]: r for r in csv.DictReader(open("registry/conditions.tsv"), delimiter="\t")}


def cid(prefix_match):
    hits = [c for c in REG if c == prefix_match]
    assert len(hits) == 1, prefix_match
    return hits[0]


J = {  # Jagtap group label -> condition id
    "Glc": cid("rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp"),
    "Xyl": cid("rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp"),
    "Ac": cid("rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp"),
    "So": cid("rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp"),
    "YP": cid("rt-ifo0880_batch_cs-none_lim-none_tea-oxygen_medium-yp"),
}
L = {  # Li sample prefix -> condition id
    "B": cid("rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb"),
    "N": cid("rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb"),
    "P": cid("rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb"),
}


def pgdb_ids():
    ids = set()
    for f in glob.glob("build/ifo0880/*.pf"):
        ids |= {l.split("\t")[1].strip() for l in open(f) if l.startswith("ID\t")}
    return ids


def fmt(x):
    return "" if x is None else ("%.6g" % (x + 0.0)).replace("-0", "0") if x == 0 else ("%.6g" % x)


def write(name, cols, rows, log):
    path = os.path.join(OUT, name)
    with open(path, "w") as o:
        o.write("gene\t" + "\t".join(cols) + "\n")
        for g in sorted(rows, key=lambda k: int(k.split("_")[1])):
            o.write(g + "\t" + "\t".join(fmt(v) for v in rows[g]) + "\n")
    log.append((name, len(rows), len(cols)))


def unquote(s):
    return s.strip().strip('"')


def jagtap(valid, log):
    m2p = {r["jgi_mrna_id"]: r["jgi_protein_id"]
           for r in csv.DictReader(open("out/rt_jgi_mrna_to_protein.tsv"), delimiter="\t")}
    # --- authors' contrasts ---
    lines = open("ref/rt88_growth/out_conts_new.txt").read().splitlines()
    hdr = [unquote(h) for h in lines[0].split("\t")]
    stats = {}
    for line in lines[1:]:
        f = [unquote(x) for x in line.split("\t")][1:]   # drop R rowname
        stats[f[0]] = dict(zip(hdr, f))

    def l2(fc):
        if fc in ("", "NA"):
            return None
        v = float(fc)
        return math.copysign(math.log2(abs(v)), v)

    vs_glc, vs_yp, full = {}, {}, {}
    for mrna, s in stats.items():
        g = "PID_" + m2p[mrna]
        assert g in valid, g
        vs_glc[g] = [l2(s["FC.%s_vs_Glc" % k]) for k in ("Xyl", "Ac", "So")]
        vs_yp[g] = [l2(s["FC.%s_vs_YP" % k]) for k in ("Glc", "Xyl", "Ac", "So")]
        full[g] = s
    write("rt_jagtap2021_rnaseq_log2fc_vs_glucose.tsv", [J[k] for k in ("Xyl", "Ac", "So")], vs_glc, log)
    write("rt_jagtap2021_rnaseq_log2fc_vs_yp.tsv", [J[k] for k in ("Glc", "Xyl", "Ac", "So")], vs_yp, log)
    # full stats, re-keyed, for reference (FDRs etc.)
    with open(os.path.join(OUT, "rt_jagtap2021_rnaseq_limma_stats.tsv"), "w") as o:
        keep = [h for h in hdr if h.startswith(("FC.", "FDR.", "rawP.", "Fstat", "Amean"))]
        o.write("gene\tjgi_mrna_id\t" + "\t".join(k.replace("FC.", "log2FC.") for k in keep) + "\n")
        for g in sorted(full, key=lambda k: int(k.split("_")[1])):
            s = full[g]
            vals = [fmt(l2(s[k])) if k.startswith("FC.") else s[k].replace("NA", "") for k in keep]
            o.write(g + "\t" + s["gene_id"] + "\t" + "\t".join(vals) + "\n")
    log.append(("rt_jagtap2021_rnaseq_limma_stats.tsv", len(full), "reference"))
    # --- log2 CPM per sample and condition means ---
    lines = open("ref/rt88_growth/CPM_normalized_log2.txt").read().splitlines()
    samples = [unquote(h) for h in lines[0].split("\t")]
    order = [s for k in ("Glc", "Xyl", "Ac", "So", "YP") for s in samples if s.split(".")[1] == k]
    per, means = {}, {}
    for line in lines[1:]:
        f = line.split("\t")
        g = "PID_" + m2p[unquote(f[0])]
        v = dict(zip(samples, map(float, f[1:])))
        per[g] = [v[s] for s in order]
        means[g] = [statistics.mean(v[s] for s in samples if s.split(".")[1] == k)
                    for k in ("Glc", "Xyl", "Ac", "So", "YP")]
    write("rt_jagtap2021_rnaseq_log2cpm_samples.tsv",
          ["%s_rep-%s" % (J[s.split(".")[1]], s.split(".")[2]) for s in order], per, log)
    write("rt_jagtap2021_rnaseq_log2cpm_means.tsv", [J[k] for k in ("Glc", "Xyl", "Ac", "So", "YP")], means, log)


def li(valid, log):
    jgi_ok = {"PID_" + r["jgi_protein_id"]
              for r in csv.DictReader(open("out/rt_jgi_mrna_to_protein.tsv"), delimiter="\t")}
    mp = {r["uniprot"]: r for r in csv.DictReader(open("out/rt_li2026_to_jgi.tsv"), delimiter="\t")}
    # Where the paper's Gene ID and a full-length identical sequence match point at different genes,
    # the sequence wins: Li's A0A0K3CCU2 is JGI 11924 (STL4_rt) at 100% identity over the whole of
    # both proteins, not the paper's 12221 (TNA1), which pairs just as cleanly with A0A0K3C9C4.
    # Without this the measurements land on the wrong gene page. See scripts/review_queue.py.
    seq_overrides = {}
    for r in csv.DictReader(open("out/rt_jgi_uniprot_rbh.tsv"), delimiter="\t"):
        if (r["class"] == "RBH" and r["confident"] == "yes" and float(r["pident"]) >= 99
                and float(r["a_cov"]) >= 0.99 and float(r["b_cov"]) >= 0.99):
            seq_overrides[r["b_id"]] = "PID_" + r["a_id"]
    wb = openpyxl.load_workbook("ref/li2026/Li_et_al_Protein_Abundance_2026.xlsx", read_only=True)
    rows = list(wb["Table 4a. abs_prot_Rt"].iter_rows(values_only=True))
    hdr = rows[2]
    samp = [h for h in hdr[2:] if h and re.fullmatch(r"[BNP]\d", str(h))]
    assert hdr[2:2 + len(samp)] == tuple(samp), hdr
    agg = collections.defaultdict(lambda: [0.0] * len(samp))
    n_rows, n_multi, skipped, how = 0, collections.Counter(), collections.Counter(), collections.Counter()
    for r in rows[3:]:
        acc, gid, vals = r[0], r[1], r[2:2 + len(samp)]
        if not acc:
            continue
        if any(v is None for v in vals):
            skipped["unquantified"] += 1; continue
        cand = "PID_%s" % gid if gid is not None else ""
        override = seq_overrides.get(acc)
        if override and override in valid and cand and cand != override:
            g = override; how["sequence_over_paper_id"] += 1
        elif cand in jgi_ok:
            g = cand; how["paper_gene_id"] += 1
        elif mp.get(acc, {}).get("jgi_protein_id_by_rbh"):
            g = "PID_" + mp[acc]["jgi_protein_id_by_rbh"]; how["rbh"] += 1
        else:
            skipped["no_jgi_match"] += 1; continue
        assert g in valid, g
        n_multi[g] += 1
        agg[g] = [a + float(v) for a, v in zip(agg[g], vals)]
        n_rows += 1
    print("Li Rt: rows used %d (%s); genes %d; genes with >1 UniProt entry summed %d; skipped %s"
          % (n_rows, dict(how), len(agg), sum(1 for v in n_multi.values() if v > 1), dict(skipped)))
    write("rt_li2026_proteomics_abs_samples.tsv",
          ["%s_rep-%s" % (L[s[0]], s[1:]) for s in samp], dict(agg), log)
    means = {g: [statistics.mean(v[i] for i, s in enumerate(samp) if s[0] == k) for k in "BNP"]
             for g, v in agg.items()}
    write("rt_li2026_proteomics_abs_means.tsv", [L[k] for k in "BNP"], means, log)
    fc = {g: [math.log2(m[1] / m[0]) if m[0] > 0 and m[1] > 0 else None,
              math.log2(m[2] / m[0]) if m[0] > 0 and m[2] > 0 else None] for g, m in means.items()}
    write("rt_li2026_proteomics_log2fc_vs_replete.tsv", [L["N"], L["P"]], fc, log)


def li_yl(log):
    """Li 2026 Yarrowia (strain W29) -> YARLIY64008Cyc gene frames via confident RBH pairs.
    Keyed on the PGDB frame ID (e.g. G2OZE-10820), as that database has no .pf-style IDs here."""
    Y = {k: cid("yl-w29_batch_cs-glucose_lim-%s_tea-oxygen_medium-ynb" % v)
         for k, v in (("B", "none"), ("N", "n"), ("P", "p"))}
    mp = {r["uniprot"]: r for r in csv.DictReader(open("out/yl_li2026_to_yarliy64008cyc.tsv"), delimiter="\t")}
    wb = openpyxl.load_workbook("ref/li2026/Li_et_al_Protein_Abundance_2026.xlsx", read_only=True)
    rows = list(wb["Table 4b. abs_prot_Yl"].iter_rows(values_only=True))
    hdr = rows[2]
    samp = [h for h in hdr[2:] if h and re.fullmatch(r"[BNP]\d", str(h))]
    assert hdr[2:2 + len(samp)] == tuple(samp), hdr
    agg = collections.defaultdict(lambda: [0.0] * len(samp))
    n, skipped, multi = 0, collections.Counter(), collections.Counter()
    for r in rows[3:]:
        acc, vals = r[0], r[2:2 + len(samp)]
        if not acc:
            continue
        if any(v is None for v in vals):
            skipped["unquantified"] += 1; continue
        m = mp.get(acc)
        if not m or m["confident"] != "yes" or not m["yarliy64008cyc_frame"]:
            skipped["no_confident_frame"] += 1; continue
        g = m["yarliy64008cyc_frame"]
        multi[g] += 1
        agg[g] = [a + float(v) for a, v in zip(agg[g], vals)]
        n += 1
    print("Li Yl: rows used %d; genes %d; genes with >1 UniProt entry summed %d; skipped %s"
          % (n, len(agg), sum(1 for v in multi.values() if v > 1), dict(skipped)))
    key = lambda g: int(re.sub(r"\D", "", g.split("-")[-1]) or 0)

    def w(name, cols, data):
        with open(os.path.join(OUT, name), "w") as o:
            o.write("gene\t" + "\t".join(cols) + "\n")
            for g in sorted(data, key=key):
                o.write(g + "\t" + "\t".join(fmt(v) for v in data[g]) + "\n")
        log.append((name, len(data), len(cols)))

    w("yl_li2026_proteomics_abs_samples.tsv", ["%s_rep-%s" % (Y[s[0]], s[1:]) for s in samp], dict(agg))
    means = {g: [statistics.mean(v[i] for i, s in enumerate(samp) if s[0] == k) for k in "BNP"]
             for g, v in agg.items()}
    w("yl_li2026_proteomics_abs_means.tsv", [Y[k] for k in "BNP"], means)
    fc = {g: [math.log2(m[1] / m[0]) if m[0] > 0 and m[1] > 0 else None,
              math.log2(m[2] / m[0]) if m[0] > 0 and m[2] > 0 else None] for g, m in means.items()}
    w("yl_li2026_proteomics_log2fc_vs_replete.tsv", [Y["N"], Y["P"]], fc)


def main():
    os.makedirs(OUT, exist_ok=True)
    valid = pgdb_ids()
    log = []
    jagtap(valid, log)
    li(valid, log)
    li_yl(log)
    for name, n, c in log:
        print("%-48s genes=%-5d columns=%s" % (name, n, c))


if __name__ == "__main__":
    main()
