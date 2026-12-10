# What is in the two databases, and how to see it

Both are live at **https://cabbi-biocyc.igb.illinois.edu**

---

## *R. toruloides* IFO 0880 — `IFO0880Cyc`

Rebuilt from the JGI annotation, then edited. 8,490 genes, 30 contigs, 316 pathways, 1,714
enzymatic and 9 transport reactions, 861 enzymes, 134 transporters, 1,613 compounds, 6,522 UniProt
links. Cellular Overview generated.

**10,089 edits applied on top of the build:**

| What | How many | Where it came from |
|---|---|---|
| Gene names | 91 | Jagtap 2021 key genes |
| | 10 | Cao 2022 Tables S1a/S1b |
| | 4 | split names in the build (PHO91/PHO87, ASP3-4/ASP3-1) |
| Synonyms | 8,490 | JGI transcript ID (`mRNA_N`) for every gene |
| | 60 | Jagtap 2021 key genes |
| | 31 | restored from the old database (curators lensor, krhodges) |
| Notes on gene pages | 1,079 | gene essentiality, Coradetti 2018 — experimental results only |
| | 177 | Jagtap 2021 key genes |
| | 34 | Xu 2025 integration sites |
| | 16 | Cao 2022 TAL targets |
| | 7 | iRhto1108 model, carbon vs nitrogen limitation |
| | 1 | organism-level growth viability |

**To see it:** search **ACC1**. The page shows the curated name, the `mRNA_N` synonym, a cited note,
and numbered references at the bottom. **ATH1** and **ATP1** were the build checks.

**Omics:** 8 files, linked from the summary page under "Experimental data files".

---

## *I. orientalis* SD108 — `SD108Cyc`

**A new database. It did not exist before.** 7,107 genes, 2,324 scaffolds, 333 pathways, 2,724
enzymatic reactions, 1,783 named genes. Cellular Overview generated.

NCBI labels all 7,107 genes "hypothetical protein" and nothing else, so names and functions were
built from three sources, and **every gene page says which one it used**:

| Source | What it gave |
|---|---|
| iIsor850 metabolic model | 850 names — the only source specific to this organism |
| *P. kudriavzevii* CBS573 proteome, matched by sequence | 2,763 functions |
| *S. cerevisiae*, matched by sequence | 932 names, 1,494 budding-yeast links |

**3,378 genes remain hypothetical** — about half the genome. That is the open annotation question.

**127 gene names were then corrected**, with 51 synonyms added, using the rule that a contested
name is demoted rather than kept:

- **JL09_G20** → named **ARO10**, with `PDC6` kept as a synonym
- **JL09_G72** → left as the bare locus tag `JL09_g72`, with `ERG5` demoted to a synonym

**To see it:** search either of those two gene IDs.

**Omics:** 5 files, linked from the summary page.

---

## Finding it in the organism chooser

It is listed as **Pichia kudriavzevii SD108** — the same organism as *Issatchenkia orientalis*,
under its other accepted name. Directly above it sits plain **Pichia kudriavzevii**, which is a
different, uncurated database. The two differ only by the strain suffix.

If SD108 does not appear in the chooser at all, the browser is holding a week-old copy of the
database list. A private window shows it.
