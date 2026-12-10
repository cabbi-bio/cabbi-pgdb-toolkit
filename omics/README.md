# Omics Viewer files for CABBI PGDBs

The SD108 files from Dubinkina 2024 and Shen 2024 have not been loaded yet; see
[`TEST-LOAD-SD108.md`](TEST-LOAD-SD108.md).

Most files are for *R. toruloides* IFO0880 (IFO0880Cyc). The `yl_` files are for *Y. lipolytica* (YARLIY64008Cyc); see the end.

Generated 9 Dec 2026 by `scripts/make_omics_files.py` from published data. Regenerate with
`python3 scripts/make_omics_files.py`, run from `cabbi_biocyc/`.

## Format (all files)

- Tab-delimited, **one header row**.
- **Column 1 = gene ID in the IFO0880 database** (`PID_<JGI protein id>`, e.g. `PID_8376` = ATH1).
  Every ID was checked against the build package.
- Other columns: numbers. Headers are condition IDs from `registry/conditions.tsv`
  (convention `<org>-<strain>_<mode>_cs-<carbon>_lim-<limit>_tea-<acceptor>[_<modifier>...]`).
  Replicate columns end in `_rep-N`.
- A blank cell means not measured or not detected. It is **not** zero.

## Files

### Jagtap et al. 2021, RNA-seq on four carbon sources (PMID 34491401)
Source: github `raogroupuiuc/rt88_growth` (authors' edgeR/limma output). YP medium + glucose, xylose,
acetate or soybean oil, plus YP alone; 3 replicates each; 8,072 genes after the authors' low-count filter.

| File | Values | Use in the Omics Viewer as |
|---|---|---|
| `rt_jagtap2021_rnaseq_log2fc_vs_glucose.tsv` | log2 fold change vs glucose: xylose, acetate, soy oil | **relative, log ratios** (start here) |
| `rt_jagtap2021_rnaseq_log2fc_vs_yp.tsv` | log2 fold change vs YP alone: glucose, xylose, acetate, soy oil | relative, log ratios |
| `rt_jagtap2021_rnaseq_log2cpm_means.tsv` | mean log2 CPM per condition (5 columns) | absolute |
| `rt_jagtap2021_rnaseq_log2cpm_samples.tsv` | log2 CPM per sample (15 columns) | absolute |
| `rt_jagtap2021_rnaseq_limma_stats.tsv` | all contrasts, with raw p, FDR and ANOVA columns | reference only (not for the viewer) |

The fold changes are the authors' limma estimates, converted from their signed fold-change format
(±2^|log2FC|) back to log2. They agree with the per-sample means to within 0.0001.
To restrict to significant genes, use the FDR columns in the stats file (FDR < 0.05).

### Li et al. 2026, proteomics under N and P limitation (doi:10.1016/j.ymben.2025.08.010)
Source: github `Xili-hope/Rhoto_Yarli_DNL_regulation`, Table 4a (absolute abundance, g protein / g dry
cell weight, TMT with UPS2 calibration). YNB + glucose: nutrient-replete (B), N-limited (N), P-limited (P);
3 replicates each; 2,383 genes.

| File | Values | Use in the Omics Viewer as |
|---|---|---|
| `rt_li2026_proteomics_log2fc_vs_replete.tsv` | log2(N/replete), log2(P/replete) from condition means | **relative, log ratios** (start here) |
| `rt_li2026_proteomics_abs_means.tsv` | mean abundance per condition, g/gDCW | absolute |
| `rt_li2026_proteomics_abs_samples.tsv` | abundance per sample, g/gDCW (9 columns) | absolute |

Gene matching: the paper's own gene ID was used where it is a JGI protein ID (2,283 rows). Otherwise
the protein was matched to UniProt's IFO0880 reference proteome by sequence (109 rows). Where two
UniProt entries landed on one gene (9 genes), their abundances were summed. Left out: 254 unquantified
rows (blank in the paper too) and 95 with no confident JGI match. The ratios equal the paper's own N/B
ratios (median difference 4e-7).

### Li et al. 2026, *Yarrowia lipolytica* proteomics, for YARLIY64008Cyc
Same study, design and units as the Rt files above (Table 4b). **Column 1 here is the YARLIY64008Cyc gene
frame ID** (e.g. `G2OZE-10513`), not a JGI ID. Load these files into the *Yarrowia* database, not IFO0880.

| File | Values | Use in the Omics Viewer as |
|---|---|---|
| `yl_li2026_proteomics_log2fc_vs_replete.tsv` | log2(N/replete), log2(P/replete) | **relative, log ratios** (start here) |
| `yl_li2026_proteomics_abs_means.tsv` | mean abundance per condition, g/gDCW | absolute |
| `yl_li2026_proteomics_abs_samples.tsv` | abundance per sample, g/gDCW (9 columns) | absolute |

2,295 genes. Strain caveat: the paper used **W29**, but the database is **NRRL Y-64008**. Proteins were
matched by reciprocal best hit (DIAMOND), and only confident pairs were used (identity of at least 40%, at
least 60% coverage of both proteins). Left out: 70 unquantified rows and 24 without a confident match.
The ratios equal the paper's own N/B values (all 2,295 within 0.01).

Spot check: under N limitation, cytosolic ribosomal proteins fall (median log2 -1.5). Glutamate synthase
and amidase rise (+1.2).

## Loading a file into the Omics Viewer

On the website or in the desktop app, open **Cellular Overview**, then the Omics Viewer /
"Overlay experimental data" option (wording varies by version). Then:
1. Choose the file. Tell it the **first row is a header**.
2. The **identifier column is column 1**. Data columns are 2 onward; choose one, or several to animate.
3. Set the data type as in the tables above. For the log2 fold-change files, choose relative values
   given as log ratios, so 0 = no change, red = up, blue/green = down.

Spot checks that should light up:
- **Acetate vs glucose:** glyoxylate shunt strongly up (ICL1 `PID_14022` +7.3, MLS1 `PID_9457` +4.6).
- **Xylose vs glucose:** xylulokinase XKS1 (`PID_16850`) unchanged at 0, the paper's key finding (poor XKS1
  expression drives an arabitol bypass).

## Gene-ID correction (9 Dec 2026)

Where the paper's Gene ID and a full-length identical sequence match disagree, the **sequence
wins**. `make_omics_files.py` applies this automatically, using confident reciprocal best hits at
>=99% identity and >=99% coverage of both proteins (`out/rt_jgi_uniprot_rbh.tsv`).

It fires on 12 Li Rt rows and changes the outcome for exactly one:

- **A0A0K3CCU2** is JGI **11924** (STL4_rt), 100% identity over the whole of both proteins. The
  paper labels it 12221 (TNA1), a different gene. Its measurements were on TNA1's page and are now
  on STL4_rt's. TNA1's own accession (A0A0K3C9C4) was never detected in the study, so TNA1 correctly
  carries no measurements.
- The other 11 are rows where the paper gives two gene IDs (e.g. `9176|9177`); the sequence picks
  one. The output is unchanged for these -- the old code reached the same gene -- but the reason is
  now explicit rather than a fallback.

Found while building `review/rt_li2026_id_review.tsv` (see `scripts/review_queue.py`).
