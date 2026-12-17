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

Verified on the live web server, 17 Dec 2026.

1. Open the database's summary page, then **Metabolism -> Cellular Overview** (it is under
   Metabolism, *not* Analysis; the grey **Metabolic Map** button on the summary page goes to the
   same place). Wait for the map to finish drawing.
2. In the **OPERATIONS** panel on the right, under *Overlay Experimental Data (Omics Viewer)*,
   click **Upload Single Omics Data from File**.
3. In the dialog:
   - **Choose File** -- the `.tsv`.
   - *Items in the first column of the file are:* **Gene names and/or identifiers** (the default).
   - *Data column(s) to use:* type column **numbers** separated by spaces, e.g. `1 2 3`. There is
     no list of names to pick from. The gene column is number 0, so `1` is the second column of
     the file. The key section above says which is which.
   - *Select type of values:* **Relative** or **Absolute**, per the tables above.
   - *Data values use a:* **0-centered scale** for log ratios, **1-centered scale** for plain
     ratios. Getting this wrong miscolours the map with no error message.
4. **Submit**. The map recolours and an Omics Control Panel opens on the left.
5. For numbers rather than colours: **OPERATIONS -> Invoke Omics DataTable -> For all Omics data**.
6. To clear it: **OPERATIONS -> Remove Omics Data**.

**There is no "first row is a header" setting, and no file format that gives one.** Pathway Tools
reads our header row as data, fails to find a gene called `gene`, and reports *"1 names or ids
could not be matched to objects in the database: gene"*. That warning is expected and harmless.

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

<!-- BEGIN COLUMN KEYS -- generated by scripts/omics_keys.py, do not edit by hand -->

## Column key for each file

Pathway Tools throws the header row away. It numbers the columns instead -- the upload
dialog asks which to use with *"the first column is numbered 0"*, and the views then
call them **Step 1 ... Step n** (Cellular Overview, Omics DataTable) or **C1 ... Cn**
(Omics Dashboard). Nothing in the application ever shows a condition name.

So keep this page open while reading a loaded file. The number in the first column is
what you type into the dialog; the step number is what the viewer will call it.

### `io_dubinkina2024_rnaseq_log2fc_vs_ph5.5.tsv`

4 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-3.0` | pH 3.0 at 0 h (Dubinkina 2024) |
| `2` | Step 2 / C2 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-1.5` | Acute low-pH stress, pH 1.5 vs pH 5.5 control (Dubinkina 2024, SD108 arm) |
| `3` | Step 3 / C3 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.0` | pH 2.0, 1 h (Dubinkina 2024) |
| `4` | Step 4 / C4 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.5` | pH 2.5, 1 h (Dubinkina 2024) |

### `io_dubinkina2024_rnaseq_tpm_acids.tsv`

4 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-40gl_ph-3.0` | 3-hydroxypropanoic acid, 40 g/L, 1 h, pH 3.0 (Dubinkina 2024) |
| `2` | Step 2 / C2 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-40gl_ph-3.0` | Citramalate, 40 g/L, 1 h, pH 3.0 (Dubinkina 2024) |
| `3` | Step 3 / C3 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-80gl_ph-3.0` | 3-hydroxypropanoic acid, 80 g/L, 1 h, pH 3.0 (Dubinkina 2024) |
| `4` | Step 4 / C4 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-80gl_ph-3.0` | Citramalate, 80 g/L, 1 h, pH 3.0 (Dubinkina 2024) |

### `io_dubinkina2024_rnaseq_tpm_means.tsv`

5 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-5.5` | Control, pH 5.5 (Dubinkina 2024) |
| `2` | Step 2 / C2 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-3.0` | pH 3.0 at 0 h (Dubinkina 2024) |
| `3` | Step 3 / C3 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-1.5` | Acute low-pH stress, pH 1.5 vs pH 5.5 control (Dubinkina 2024, SD108 arm) |
| `4` | Step 4 / C4 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.0` | pH 2.0, 1 h (Dubinkina 2024) |
| `5` | Step 5 / C5 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_ph-2.5` | pH 2.5, 1 h (Dubinkina 2024) |

### `io_shen2024_proteomics_abs_batch.tsv`

5 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-1` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) (replicate 1) |
| `2` | Step 2 / C2 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-2` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) (replicate 2) |
| `3` | Step 3 / C3 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-3` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) (replicate 3) |
| `4` | Step 4 / C4 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-4` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) (replicate 4) |
| `5` | Step 5 / C5 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) |

### `io_shen2024_proteomics_relative.tsv`

16 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb` | Batch, glucose, unlimited; growth rate 0.52 per hour (Shen 2024) |
| `2` | Step 2 / C2 | `io-sd108_chemo-d0.12_cs-glucose_lim-c_tea-oxygen_medium-ynb` | Carbon-limited chemostat, glucose, dilution rate 0.12 per hour (Shen 2024) |
| `3` | Step 3 / C3 | `io-sd108_chemo-d0.18_cs-glucose_lim-c_tea-oxygen_medium-ynb` | Carbon-limited chemostat, glucose, dilution rate 0.18 per hour (Shen 2024) |
| `4` | Step 4 / C4 | `io-sd108_chemo-d0.23_cs-glucose_lim-c_tea-oxygen_medium-ynb` | Carbon-limited chemostat, glucose, dilution rate 0.23 per hour (Shen 2024) |
| `5` | Step 5 / C5 | `io-sd108_chemo-d0.34_cs-glucose_lim-c_tea-oxygen_medium-ynb` | Carbon-limited chemostat, glucose, dilution rate 0.34 per hour (Shen 2024) |
| `6` | Step 6 / C6 | `io-sd108_chemo-d0.45_cs-glucose_lim-c_tea-oxygen_medium-ynb` | Carbon-limited chemostat, glucose, dilution rate 0.45 per hour (Shen 2024) |
| `7` | Step 7 / C7 | `io-sd108_chemo-d0.12_cs-glucose_lim-n_tea-oxygen_medium-ynb` | Ammonium-limited chemostat D=0.12 (Shen 2024) |
| `8` | Step 8 / C8 | `io-sd108_chemo-d0.18_cs-glucose_lim-n_tea-oxygen_medium-ynb` | Nitrogen-limited chemostat, glucose, dilution rate 0.18 per hour (Shen 2024) |
| `9` | Step 9 / C9 | `io-sd108_chemo-d0.23_cs-glucose_lim-n_tea-oxygen_medium-ynb` | Nitrogen-limited chemostat, glucose, dilution rate 0.23 per hour (Shen 2024) |
| `10` | Step 10 / C10 | `io-sd108_chemo-d0.34_cs-glucose_lim-n_tea-oxygen_medium-ynb` | Nitrogen-limited chemostat, glucose, dilution rate 0.34 per hour (Shen 2024) |
| `11` | Step 11 / C11 | `io-sd108_chemo-d0.45_cs-glucose_lim-n_tea-oxygen_medium-ynb` | Nitrogen-limited chemostat, glucose, dilution rate 0.45 per hour (Shen 2024) |
| `12` | Step 12 / C12 | `io-sd108_chemo-d0.12_cs-glucose_lim-p_tea-oxygen_medium-ynb` | Phosphorus-limited chemostat, glucose, dilution rate 0.12 per hour (Shen 2024) |
| `13` | Step 13 / C13 | `io-sd108_chemo-d0.18_cs-glucose_lim-p_tea-oxygen_medium-ynb` | Phosphorus-limited chemostat, glucose, dilution rate 0.18 per hour (Shen 2024) |
| `14` | Step 14 / C14 | `io-sd108_chemo-d0.23_cs-glucose_lim-p_tea-oxygen_medium-ynb` | Phosphorus-limited chemostat, glucose, dilution rate 0.23 per hour (Shen 2024) |
| `15` | Step 15 / C15 | `io-sd108_chemo-d0.34_cs-glucose_lim-p_tea-oxygen_medium-ynb` | Phosphorus-limited chemostat, glucose, dilution rate 0.34 per hour (Shen 2024) |
| `16` | Step 16 / C16 | `io-sd108_chemo-d0.45_cs-glucose_lim-p_tea-oxygen_medium-ynb` | Phosphorus-limited chemostat, glucose, dilution rate 0.45 per hour (Shen 2024) |

### `rt_jagtap2021_rnaseq_limma_stats.tsv`

26 data columns. Column 0 is `gene`, the gene identifier.

Not an Omics Viewer file -- these columns are statistics, not growth conditions, so none of them is in the registry. Listed for completeness.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `jgi_mrna_id` | -- |
| `2` | Step 2 / C2 | `Amean` | -- |
| `3` | Step 3 / C3 | `log2FC.Glc_vs_YP` | -- |
| `4` | Step 4 / C4 | `rawP.Glc_vs_YP` | -- |
| `5` | Step 5 / C5 | `FDR.Glc_vs_YP` | -- |
| `6` | Step 6 / C6 | `log2FC.Xyl_vs_YP` | -- |
| `7` | Step 7 / C7 | `rawP.Xyl_vs_YP` | -- |
| `8` | Step 8 / C8 | `FDR.Xyl_vs_YP` | -- |
| `9` | Step 9 / C9 | `log2FC.Ac_vs_YP` | -- |
| `10` | Step 10 / C10 | `rawP.Ac_vs_YP` | -- |
| `11` | Step 11 / C11 | `FDR.Ac_vs_YP` | -- |
| `12` | Step 12 / C12 | `log2FC.So_vs_YP` | -- |
| `13` | Step 13 / C13 | `rawP.So_vs_YP` | -- |
| `14` | Step 14 / C14 | `FDR.So_vs_YP` | -- |
| `15` | Step 15 / C15 | `log2FC.Xyl_vs_Glc` | -- |
| `16` | Step 16 / C16 | `rawP.Xyl_vs_Glc` | -- |
| `17` | Step 17 / C17 | `FDR.Xyl_vs_Glc` | -- |
| `18` | Step 18 / C18 | `log2FC.Ac_vs_Glc` | -- |
| `19` | Step 19 / C19 | `rawP.Ac_vs_Glc` | -- |
| `20` | Step 20 / C20 | `FDR.Ac_vs_Glc` | -- |
| `21` | Step 21 / C21 | `log2FC.So_vs_Glc` | -- |
| `22` | Step 22 / C22 | `rawP.So_vs_Glc` | -- |
| `23` | Step 23 / C23 | `FDR.So_vs_Glc` | -- |
| `24` | Step 24 / C24 | `Fstat.ANOVA` | -- |
| `25` | Step 25 / C25 | `rawP.ANOVA` | -- |
| `26` | Step 26 / C26 | `FDR.ANOVA` | -- |

### `rt_jagtap2021_rnaseq_log2cpm_means.tsv`

5 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp` | YP + glucose (YPG) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp` | YP + xylose (YPX) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp` | YP + acetate (YPA) |
| `4` | Step 4 / C4 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp` | YP + soybean oil (YPS) |
| `5` | Step 5 / C5 | `rt-ifo0880_batch_cs-none_lim-none_tea-oxygen_medium-yp` | YP only (no added carbon), control |

### `rt_jagtap2021_rnaseq_log2cpm_samples.tsv`

15 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp_rep-1` | YP + glucose (YPG) (replicate 1) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp_rep-2` | YP + glucose (YPG) (replicate 2) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp_rep-3` | YP + glucose (YPG) (replicate 3) |
| `4` | Step 4 / C4 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp_rep-1` | YP + xylose (YPX) (replicate 1) |
| `5` | Step 5 / C5 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp_rep-2` | YP + xylose (YPX) (replicate 2) |
| `6` | Step 6 / C6 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp_rep-3` | YP + xylose (YPX) (replicate 3) |
| `7` | Step 7 / C7 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp_rep-1` | YP + acetate (YPA) (replicate 1) |
| `8` | Step 8 / C8 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp_rep-2` | YP + acetate (YPA) (replicate 2) |
| `9` | Step 9 / C9 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp_rep-3` | YP + acetate (YPA) (replicate 3) |
| `10` | Step 10 / C10 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp_rep-1` | YP + soybean oil (YPS) (replicate 1) |
| `11` | Step 11 / C11 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp_rep-2` | YP + soybean oil (YPS) (replicate 2) |
| `12` | Step 12 / C12 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp_rep-3` | YP + soybean oil (YPS) (replicate 3) |
| `13` | Step 13 / C13 | `rt-ifo0880_batch_cs-none_lim-none_tea-oxygen_medium-yp_rep-1` | YP only (no added carbon), control (replicate 1) |
| `14` | Step 14 / C14 | `rt-ifo0880_batch_cs-none_lim-none_tea-oxygen_medium-yp_rep-2` | YP only (no added carbon), control (replicate 2) |
| `15` | Step 15 / C15 | `rt-ifo0880_batch_cs-none_lim-none_tea-oxygen_medium-yp_rep-3` | YP only (no added carbon), control (replicate 3) |

### `rt_jagtap2021_rnaseq_log2fc_vs_glucose.tsv`

3 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp` | YP + xylose (YPX) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp` | YP + acetate (YPA) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp` | YP + soybean oil (YPS) |

### `rt_jagtap2021_rnaseq_log2fc_vs_yp.tsv`

4 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-yp` | YP + glucose (YPG) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-xylose_lim-none_tea-oxygen_medium-yp` | YP + xylose (YPX) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp` | YP + acetate (YPA) |
| `4` | Step 4 / C4 | `rt-ifo0880_batch_cs-soyoil_lim-none_tea-oxygen_medium-yp` | YP + soybean oil (YPS) |

### `rt_li2026_proteomics_abs_means.tsv`

3 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb` | YNB(-AA) + 20 g/L glucose, nutrient replete |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.05 g/L (NH4)2SO4) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, P-limited |

### `rt_li2026_proteomics_abs_samples.tsv`

9 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-1` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 1) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-2` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 2) |
| `3` | Step 3 / C3 | `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-3` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 3) |
| `4` | Step 4 / C4 | `rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-1` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.05 g/L (NH4)2SO4) (replicate 1) |
| `5` | Step 5 / C5 | `rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-2` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.05 g/L (NH4)2SO4) (replicate 2) |
| `6` | Step 6 / C6 | `rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-3` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.05 g/L (NH4)2SO4) (replicate 3) |
| `7` | Step 7 / C7 | `rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-1` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 1) |
| `8` | Step 8 / C8 | `rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-2` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 2) |
| `9` | Step 9 / C9 | `rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-3` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 3) |

### `rt_li2026_proteomics_log2fc_vs_replete.tsv`

2 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `rt-ifo0880_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.05 g/L (NH4)2SO4) |
| `2` | Step 2 / C2 | `rt-ifo0880_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, P-limited |

### `yl_li2026_proteomics_abs_means.tsv`

3 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `yl-w29_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb` | YNB(-AA) + 20 g/L glucose, nutrient replete |
| `2` | Step 2 / C2 | `yl-w29_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.1 g/L (NH4)2SO4) |
| `3` | Step 3 / C3 | `yl-w29_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, P-limited |

### `yl_li2026_proteomics_abs_samples.tsv`

9 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `yl-w29_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-1` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 1) |
| `2` | Step 2 / C2 | `yl-w29_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-2` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 2) |
| `3` | Step 3 / C3 | `yl-w29_batch_cs-glucose_lim-none_tea-oxygen_medium-ynb_rep-3` | YNB(-AA) + 20 g/L glucose, nutrient replete (replicate 3) |
| `4` | Step 4 / C4 | `yl-w29_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-1` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.1 g/L (NH4)2SO4) (replicate 1) |
| `5` | Step 5 / C5 | `yl-w29_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-2` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.1 g/L (NH4)2SO4) (replicate 2) |
| `6` | Step 6 / C6 | `yl-w29_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb_rep-3` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.1 g/L (NH4)2SO4) (replicate 3) |
| `7` | Step 7 / C7 | `yl-w29_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-1` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 1) |
| `8` | Step 8 / C8 | `yl-w29_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-2` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 2) |
| `9` | Step 9 / C9 | `yl-w29_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb_rep-3` | YNB(-AA,-NH4,-PO4) + glucose, P-limited (replicate 3) |

### `yl_li2026_proteomics_log2fc_vs_replete.tsv`

2 data columns. Column 0 is `gene`, the gene identifier.

| Type this | Shown as | Condition | What it was |
|---|---|---|---|
| `1` | Step 1 / C1 | `yl-w29_batch_cs-glucose_lim-n_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, N-limited (0.1 g/L (NH4)2SO4) |
| `2` | Step 2 / C2 | `yl-w29_batch_cs-glucose_lim-p_tea-oxygen_medium-ynb` | YNB(-AA,-NH4,-PO4) + glucose, P-limited |

<!-- END COLUMN KEYS -->
