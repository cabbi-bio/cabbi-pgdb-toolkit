# Cited gene edits for the live IFO0880 database (no rebuild)

Written 9 Dec 2026. This is how dataset notes, names and synonyms get into the live database from now
on. A researcher-reviewable table becomes a Lisp file, and you run that file once in Pathway Tools on
the server.

```
registry/gene_edits_ifo0880.tsv      <- source of truth; edit status to apply/review/skip
        |  python3 scripts/gene_edits.py build   (regenerates the table from the papers; overwrites hand edits!)
        |  python3 scripts/gene_edits.py lisp    (table -> Lisp; only status=apply rows)
        v
out/ifo0880_gene_edits_2026-12-09.lisp   -> run on the server (below)
review/ifo0880_gene_names_review.tsv        -> 63 name changes for researchers to decide
```

## What this first batch contains (8,904 edits)

| Edits | Count | Source |
|---|---|---|
| Cited notes, TAL engineering targets | 16 genes | Cao et al. 2022, PMID 35701887 (Tables S1a, S1b) |
| Cited notes, key genes with fold changes | 177 genes | Jagtap et al. 2021, PMID 34491401 (Key Genes table) |
| Gene names, newest published name | 38 | genes with no name yet, or where the paper picks one of two paralogue names (e.g. ACS2,ACS1 -> ACS1) |
| Gene names, split of comma-joined build names | 41 (+ 51 synonyms) | e.g. IMA1,IMA2 -> IMA1, with IMA2 as a synonym, as the old database had them |
| Other synonyms restored from the old database | 31 | curated names lost in the rebuild (HFA1, DAL7, Rgt2, gal83, PDH2 and so on) |
| Synonyms: published names not applied as main name | 64 | so a search for HXK2 or SDH3 still finds the gene |
| Synonyms: JGI transcript IDs `mRNA_N` | 8,490 | the Jagtap data use these, so the site search now finds them |

Every renamed gene keeps its old name as a synonym. Each note is a separate paragraph ending in
`|CITS: [PMID]|`, and the PMID also goes in the gene's Citations slot.

**Not automatic: 63 name changes** (`review/ifo0880_gene_names_review.tsv`). The published name either
conflicts with an existing real name, is a label rather than a gene symbol ("Snf3 / Rgt2",
"PKA subunits (TPK)"), or is already used by another gene. Several are swaps: Jagtap's HXK1/HXK2,
MDH1/MDH2 and GPD1/GPD2 are the reverse of the SGD-based names in the database, so renaming one of a
pair without the other would give two genes the same name. Researchers fill in the decision column.
Then set those rows to `apply` in the table, regenerate the Lisp, and run it again; the edits already
made are skipped.

**Wording to confirm with the Zhao lab:** Table S1a is described only as "gene targets and primers". The
note says each coding sequence was "cloned for overexpression", which is inferred from the primers
(start codon plus homologous arms) and the abstract. Only ACL1 and ACC1 have effects stated in the abstract.

## Publication records (added 9 Dec, file `-v2`)

The first run showed the citations as [1] and [2] on the gene page, but the **References tab was empty**:
the database had no Publication records for the two PMIDs. A read-only probe
(`out/ifo0880_probe_publications.lisp`) showed the record format: `PUB-<PMID>` with PUBMED-ID, TITLE,
AUTHORS, SOURCE and YEAR. From v2 on, the generator fetches these details from PubMed and caches them
in `registry/publications.tsv`, ASCII-folded because of the US-ASCII problem. The Lisp then creates any
missing records. Re-running v2 skips all 8,904 gene edits that were already made and only adds the 2
records. Use `python3 scripts/gene_edits.py lisp -v3` and so on for later batches.

## Both Maranas models (added 9 Dec, file `-v3`)

The researchers want iRhtoC (carbon-limited) and iRhtoN (nitrogen-limited) in one database. A comparison
of `iRhto_memote/model_files/iRhto{C,N}.json` shows:
- **The same 1,111 genes and 2,251 reactions.** Only the biomass reaction and the 6 acyl-CoA
  composition reactions differ. Compared with C, the N biomass has about 7.7 times more triacylglycerol
  and 29% less protein; its oleoyl-CoA share is 42% (versus 21%) and its linoleoyl-CoA share 17% (versus 36%).
- **6 genes differ between the versions:** ARD1, SOR1, SOR2, XKS1 and two xylose isomerase genes. These
  differences are **not biological**. iRhtoC has the Maranas group's 2023 xylose/arabitol update, and
  iRhtoN was never updated. Worth telling the Maranas group.

v3 adds:
- **An organism-level note** describing both versions, citing Dinh et al. 2019 (PMID 31720216). It goes on
  the PGDB's organism record, found as the one Organisms instance whose name contains "toruloides". If
  none or several match, the dry run reports `"ORGANISM"` as not found and skips that note.
- **Version notes on those 6 genes,** plus the iRhtoN name OARm_rt as a synonym of ARD1.
- **The Dinh 2019 reference record.**

**v3 includes everything in v2,** so run v3 on its own. Edits already made are skipped.

**Conditions (from Dinh et al. 2019, section 4.7.1):** glucose chemostats at a dilution rate of 0.1 per hour.
These are now in `registry/conditions.tsv` and named in the organism note:
- `rt-ifo0880_chemo-d0.10_cs-glucose_lim-c_tea-oxygen_medium-ynb`: iRhtoC; YNB with 0.8 g/L glucose.
- `rt-ifo0880_chemo-d0.10_cs-glucose_lim-n_tea-oxygen_medium-ynb`: iRhtoN; YNB without ammonium sulfate,
  with 20 g/L glucose and 0.05 g/L ammonium sulfate.

## Integration sites (added 9 Dec, file `-v4`)

`scripts/integration_sites.py` reads the Zhao lab's tables (Illinois Data Bank IDB-4854964, CC BY;
Xu et al. 2025, PMID 39956426) from `ref/zhao_sites/` and writes:

| File | What |
|---|---|
| `out/rt_integration_sites.tsv` | all 1,937 predicted CRISPR-COPIES sites on our scaffold coordinates, with flanking genes as `PID_N`; the 21 characterized ones carry efficiency and criteria |
| `out/rt_integration_sites.gff3` | genome-browser track of the 21 characterized sites |
| `registry/gene_edits_integration.tsv` | 34 gene notes, merged automatically into the main edit table |

The sites were found on NCBI GCA_000988875.2, whose sequences are identical to our JGI scaffolds, so
coordinates carry over unchanged. Checks that passed: every flanking gene exists in the database, every
site lies between its two flanking genes and on the expected scaffold, and no site falls inside a gene.
Note the sites' performance varies: 12 of the 21 reached 50% efficiency or better, while several
(Site3-gRNA1, Site4-gRNA1, Site5-gRNA1, Site7, Site14, Site15) gave no correct colonies. Each gene note
gives its site's own figure.

`gene_edits.py build` now merges any `registry/gene_edits_<topic>.tsv` file, so other scripts can add
edits the same way.

**Showing the sites in the genome browser (tested 9 Dec, works):** in the DESKTOP app, display a
replicon and use **Chromosome -> Show Tracks**, then pick the GFF file; the track then appears under
"External Annotation Tracks". (The website uses Tools -> Genome Browser and a Tracks button instead;
SRI's release notes document only the web route, so the desktop menu above is what we found by trying
it.) The feature reads **GFF version 2**, not GFF3, and **ignores the sequence-name column**, drawing
every feature on whichever replicon is displayed. So
`out/rt_integration_tracks/` holds one small GFF2 file per scaffold (11 files), with the site name shown
above each feature, the details below it, and efficiency in the score column (which sets the colour).
Open a scaffold in the browser, then load that scaffold's file. The 11 files were checked: 21 features
in all, 9 columns each, every coordinate inside its scaffold. Loading scaffold_8 in the desktop app
worked. Sites are 23 bp, so you must zoom in to a few kb to see them. Per SRI's docs a track is a display
overlay; the docs do not say it is stored in the PGDB, so it may need reloading each session. Storing
the sites as real objects in the PGDB has no documented route.

## Growth and essentiality observations (added 9 Dec, file `-v5`)

`scripts/growth_essentiality.py` reads the experimental data the Maranas group ships with the model
(`iRhto_memote/data/`) and writes `out/rt_gene_essentiality.tsv` plus
`registry/gene_edits_essentiality.tsv`:

| Data | Count | Source |
|---|---|---|
| Gene essentiality, one note per gene | 1,079 (260 essential, 819 not) | Coradetti et al. 2018, PMID 29521624, T-DNA insertion screen in IFO0880 |
| Growth on sole carbon sources | 13, all positive | compiled by Dinh et al. 2019, PMID 31720216 |
| Growth on sole nitrogen sources | 6 (5 positive, L-lysine negative) | the same |

Every note says plainly that these are **experimental observations, not model predictions**. The model's
own predictions (Dinh Table 3, 84.5% accuracy) are deliberately left out: adding them would need FBA
runs and they could be misread as evidence.

Gene IDs: the model's `rtNNNN` carry the JGI protein ID, so they map straight to `PID_N`. Release 2 is
used with release 1 as a fallback for 4 genes dropped since; the releases agree on the protein ID for
all 1,082 genes they share, so the fallback is safe. All 1,079 genes mapped.

Checked against expected biology: core glycolysis (TPI1, PGI1, CDC19), lipid synthesis (ACC1, FAS2),
sterol synthesis (ERG7) and glycosylation (ALG7, ALG13, SMP3, RER2, GNA1) come out essential, while
catabolic and storage genes (ICL1, MLS1, POX1, ATH1, DGA1, NTH1) do not. Amino-acid biosynthesis genes
(ADE2, LEU9, PRO1) are non-essential, which is what a rich-medium screen gives; the notes say so, so
nobody reads it as those genes being dispensable in minimal medium.

## How it was tested

The Lisp ran here (SBCL 2.6) against a mock database built from the actual build package (all 8,490
genes, names, synonyms and comments):
- All 8,904 edits found exactly one gene.
- A second run changed nothing (safe to re-run).
- ACC1 and IMA1 came out as intended.

**Not tested: the real Pathway Tools.** The calls are the documented GFP functions, with saving done the
way SRI's own PythonCyc does it. Slot behaviour in the real PGDB is checked by the dry run below.

## Running it on the server (you)

0. **Close the desktop Pathway Tools** if it is open: two processes must not write to the same database.

1. **Copy the file to the server** (from the Mac, in `cabbi_biocyc/`):
   ```bash
   scp out/ifo0880_gene_edits_2026-12-09.lisp YOUR-NETID@cabbi-biocyc.igb.illinois.edu:~/
   ```

2. **Back up the database** (on the server):
   ```bash
   tar -czf ~/ifo0880cyc-before-edits-2026-12-09.tgz -C /opt/pathway-data/ptools-local/pgdbs/user ifo0880cyc/29.5
   ```

3. **Start Pathway Tools without the GUI**:
   ```bash
   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
   pathway-tools -lisp
   ```

4. At the Lisp prompt, type these one at a time:
   ```lisp
   (load "~/ifo0880_gene_edits_2026-12-09.lisp")
   (cabbi-edits)
   (cabbi-show "PID_8639")
   ```
   **Stop and send me the output** if `gene IDs not found (0) or ambiguous (>1)` is not 0, or if
   anything says Error. The dry run changes nothing. If something goes wrong, `:continue 0` or `:exit`
   leaves without saving.

   Expected: SYNONYM-ADDED 8632, COMMENT-ADDED 193 and NAME-CHANGED 79, and the ACC1 gene shown
   with its current name `ACC1,HFA1`.

5. Apply, check and save:
   ```lisp
   (cabbi-edits :apply t)
   (cabbi-show "PID_8639")
   (with-organism (:org-id 'IFO0880) (save-kb))
   :exit
   ```

6. **Check in the desktop app:** search **ACC1**. You should see its name, HFA1 and mRNA_271 among the
   synonyms, and two new paragraphs with Cao 2022 and Jagtap 2021 citations. Also search **mRNA_1896**:
   it should find HXK3_rt.

7. **Ask IT for a web-server restart** so the site shows the edits. If they restart for the rebuild after
   step 5, one restart covers both.

**Rollback** (before the restart, or followed by another restart):
```bash
rm -rf /opt/pathway-data/ptools-local/pgdbs/user/ifo0880cyc/29.5
tar -xzf ~/ifo0880cyc-before-edits-2026-12-09.tgz -C /opt/pathway-data/ptools-local/pgdbs/user
```

## Next time (any new dataset)

Add a section to `build()` in `scripts/gene_edits.py` for the new paper, or add rows to the TSV by hand.
Then run `lisp` and steps 1 to 7. The same table should also feed the next full rebuild, so edits are
never lost again. That means adding a reader for the table to `build_pathologic_input.py` (to do).
