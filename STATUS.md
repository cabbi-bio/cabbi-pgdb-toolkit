# CABBI BioCyc — status and next actions

*Updated 9 Dec 2026. Supersedes `ClaudeScienceBioCyc2026-12-09-artifacts/CABBI-BioCyc-status-2026-11-24.md`
(8 Dec version), which still holds the background, the 12 built-in Rt corrections and the
trial-build instructions.* Working folder from now on: `cabbi_biocyc/`.

## Meeting, 10 Dec 2026

Agenda and notes are kept **outside this repository**, alongside it as `MEETING-2026-12-10.md`.
They cover the four review queues (63 Rt name conflicts, 10 real transporter decisions, 151 Io pair
rows, 275 consequential Li 2026 rows), the condition-convention ratification, the engineered-strain
blocker, and the steps needed for researchers to do this work themselves with Claude.

The queues themselves are in `out/` and are part of this repository.

## 0. Researcher answers (from an earlier meeting; relayed by Jessie 9 Dec)

**Priority: Rt first.** Then the SD108 database.

| Question | Answer | What it means for the work |
|---|---|---|
| TAL paper (Cao 2022): notes on target genes? | **Yes** | Cited notes on the Table S1a/S1b target genes in the wild-type `IFO0880` database. This doesn't settle whether separate engineered-strain databases are wanted (8 Dec side-chat idea). The generator stays parked until someone asks for it. |
| Maranas iRhto models | **Both versions**, carbon- and nitrogen-limited, **in one database** (confirmed 9 Dec) | Gene annotations are loaded once (take gene data from iRhtoC) and cite both. The two versions appear on the organism page as condition-labelled models. |
| Links beyond SGD? | **Yes:** UniProt, KEGG, Rhea "if we can get them" | Checked 9 Dec: **UniProt.** The UniProt entries for the JGI/NCBI gene models (e.g. A0A2T0AH04) were deleted ("not part of a reference proteome"). The live R. toruloides reference proteome is UP000199069 (7,496 proteins, accessions A0A0K3…). **It is also IFO0880**: a separate UC Berkeley assembly, GCA_001255795.1, with its own gene models. **Final package built 9 Dec with 6,522 UniProt links; see FINAL-BUILD-IFO0880.md.** So links must go to the paired protein in that proteome, found by sequence matching as for Yarrowia, and be labelled as such. The same pairing fixes the 204 unmatched Li 2026 Rt IDs. **Rhea.** It is reaction-level: MetaCyc reactions already carry Rhea links, so predicted reactions get them automatically. Gene-level Rhea links come through the UniProt pairing. **KEGG.** Not yet checked (KEGG's API didn't answer from here). JGI's KEGG file gives EC numbers and pathway names, not KEGG gene IDs. |
| Gene names that disagree | **Overwrite with the newest published name** | Newest published name becomes the main name. We'll keep the old name as a synonym so searches for it still work, and cite the DOI. |
| SD108 database for Io | **Yes** | Build from NCBI GCA_000764455.1, which has no functions of its own. Functions come from (1) the 850 iIsor850 model genes and (2) transfer from JGI Isori2 across the 3,886 confident sequence-matched pairs (`out/io_sd108_isori2_rbh.tsv`). Starts after Rt. |

## 1. What changed on 9 Dec

| Task (from the 8 Dec list) | Result |
|---|---|
| 4. Integration-site coordinates | **Settled.** All 30 sequences of NCBI GCA_000988875.2 are base-for-base identical to the 30 JGI `Rhoto_IFO0880_4` scaffolds (same strand). Zhao-lab coordinates need only the accession→`scaffold_N` lookup in `out/rt_ncbi_jgi_scaffolds.tsv`. Next: load the sites themselves. |
| 5. Rt gene IDs in other datasets | **Settled, differently than expected.** NCBI's locus tags for this assembly are `AAT19DRAFT_N`, and N = JGI protein ID for all 8,490 genes (32 apparent misses are identical-sequence paralogues). The `RTO4_` IDs are not at NCBI; but the Jagtap/Rao repo (`raogroupuiuc/rt88_growth`) keys its RNA-seq on JGI `mRNA_N`, which maps 1:1 to all 8,490 JGI proteins (`out/rt_jgi_mrna_to_protein.tsv`). So the Jagtap data joins directly. |
| 8. Yarrowia strain (Li et al. 2026) | **Different strain.** The paper used **W29** and reports proteins as UniProt accessions (CLIB122 reference proteome UP000001300 + iYali4 `YALI0` IDs). Our PGDB is JGI **NRRL Y-64008** (= NCBI GCA_029531965.1; `LXG23DRAFT_N` = JGI ID). **Paired by sequence:** 2,297 of the 2,314 quantified Yl proteins have a confident reciprocal best hit; 2,295 land on a `YARLIY64008` gene frame. `out/yl_li2026_to_yarliy64008cyc.tsv`. |
| Li 2026, Rt side | Its Rt "Gene ID" column is the JGI protein ID for 2,275 of 2,479 proteins; the other 204 need a look. |
| 3. SD108↔Isori2 pairing | **Done (first pass).** SD108 proteome from NCBI GCA_000764455.1 (7,107 proteins; model genes are its `JL09_g####` locus tags). Of the 850 iIsor850 model genes: **699 confident pairs** (698 with an `ISORI2BASE` frame), 65 low-coverage (partial SD108 gene models), 72 paralogue cases, 14 with no Isori2 counterpart. Median identity 100%. `out/io_iisor850_to_isori2cyc.tsv` (per model gene, with a suggested action) and `out/io_sd108_isori2_rbh.tsv` (whole proteome). |
| 6. Condition registry + media renames | **Done (proposed).** `registry/conditions.tsv`, 20 conditions: the 6 GEM media, Jagtap ×5, Li 2026 Rt ×3 and Yl ×3, and 3 relayed examples (Mishra, Shen, Dubinkina) still to check against the papers. `scripts/conditions.py check` validates the IDs; the six `.fba` files are renamed into `media/`. |

### Convention changes to raise at the meeting
- Added a **`medium-<base>`** modifier (ypd, ynb, m9, yp). Without it, e.g. Jagtap's YP+glucose and the
  GEM's YPD+glucose and Li's YNB+glucose would all be `rt-ifo0880_batch_cs-glucose_lim-none_tea-oxygen`.
  So the 8 Dec Jagtap example becomes `rt-ifo0880_batch_cs-acetate_lim-none_tea-oxygen_medium-yp`.
- Added **`cs-none`** (base medium with no carbon, used by the carbon-source screens) and **`nsrc-none`**
  (no nitrogen source, for the nitrogen screen base).
- IDs run to ~70 characters. Fine as file names; check they display acceptably as Omics Viewer column headers.

## 1a. FINAL BUILD `IFO0880`: DONE and saved on the server (9 Dec)

At `pgdbs/user/ifo0880cyc/29.5/`, built from `out/ifo0880_final_pathologic_input_2026-12-09.tar.gz`.
8,490 genes, 30 replicons, 316 pathways, 1,714 enzymatic and 9 transport reactions, 861 enzymes,
134 transporters, 1,613 compounds, 0 complexes, 0 tRNAs. ATH1 and ATP1 checked, UniProt links present.
Cellular Overview generated. The Pathway Hole Filler fails with a Pathway Tools 29.5 error (`"US-ASCII"`
external-format); SRI support email drafted. 85 TIP transporter proposals are left unreviewed.
Old live database: `~/ifo0880cyc-live-2026-12-09` plus a tarball. Registry metadata renamed to `*.stale-2026-12-09`.
Details and rollback: `FINAL-BUILD-IFO0880.md`. **LIVE on the public site** (IT restart 9 Dec; public-site checks passed).

## The organism chooser: a seven-day cache header, and SD108 has no synonyms

**The server is correct and so is the chooser code.** The list comes from an AJAX call to
`/get-organisms-json`, which returns **7** organisms with SD108 among them:

```
ECOLI           Escherichia coli K-12 substr. MG1655 reference genome
GCF_029532465   Lipomyces tetrasporus NRRL Y-64009
ISORI2          Pichia kudriavzevii
SD108           Pichia kudriavzevii SD108
IFO0880         Rhodotorula toruloides
YARLIY64008     Yarrowia lipolytica
ZYGROU1         Zygosaccharomyces rouxii
```

Driving the live site from a browser with no cache, `loadAllOrganisms()` returns all 7 and the
chooser's own filter function passes them all through at the "All" setting.

**Why a hard reload does not fix it.** The server sends this with the list:

```
CACHE-CONTROL: max-age=604800, public
```

604,800 seconds is **seven days**. The list is fetched by AJAX, not as one of the page's own
subresources, so Cmd-Shift-R re-fetches the page and leaves that cached response untouched. A
browser that saw the list before SD108 existed keeps the old one for a week.

What does clear it:

- a private or incognito window -- the quickest confirmation
- opening `https://cabbi-biocyc.igb.illinois.edu/get-organisms-json` directly and hard-reloading
  **that URL**, which evicts just that entry
- clearing the site's cached data

**Confirmed 10 Dec.** Safari showed the full list of seven; Chrome showed six until the cached entry
was cleared by the steps above, then showed seven. So whether someone sees SD108 depends entirely on
whether their browser happened to cache the list before it went live.

**This affects other people, not just one browser.** Anyone who visited the site in the week before
SD108 went live has the same stale list and will not see it. Researchers need telling -- text to
send is below.

### Text to send the researchers

> The *Issatchenkia orientalis* SD108 database is live at
> https://cabbi-biocyc.igb.illinois.edu/SD108/organism-summary
>
> If you open the organism chooser and do not see it listed, your browser is holding a week-old
> copy of the organism list. Opening the site in a private or incognito window will show it. To fix
> it in your normal window, visit
> https://cabbi-biocyc.igb.illinois.edu/get-organisms-json
> and reload that page with Cmd-Shift-R (Ctrl-Shift-R on Windows), then go back to the database.
>
> Note that it is listed as **Pichia kudriavzevii SD108** -- the same organism as *Issatchenkia
> orientalis*, under the other accepted name. Searching "Issatchenkia" in the chooser will not find
> it yet.

**Separately, SD108 carries no synonyms.** It is the only one of the seven whose entry has no
`synonyms` key at all; every other database has one. The chooser searches synonyms, so typing
"Issatchenkia orientalis" -- the name used throughout this project and in the papers -- finds the
old uncurated `ISORI2` and not the curated database. Both belong in the menu; the fix is to give
SD108 its synonyms, on the same organism frame the omics-link note needs, so one Lisp batch covers
both. `out/probe_organism_frame.lisp` reports what that frame holds now.

**The same header is on every gene tab, which reaches much further.** Checked 10 Dec on
`PID_8639` (ACC1):

```
/gene?orgid=IFO0880&id=PID_8639          CACHE-CONTROL: no-cache,no-store,must-revalidate
/gene-tab?id=PID_8639&...&tab=REFS       CACHE-CONTROL: max-age=604800, public
/get-organisms-json                      CACHE-CONTROL: max-age=604800, public
```

A gene page's shell is never cached, but the tabs it loads by AJAX -- Summary, References,
Reactions, the rest -- are cached for seven days. That is the worst combination to diagnose,
because the page looks current while its contents are a week old. **Anyone who opened a gene page
in the week before an edit batch was applied sees the pre-edit version of it**, which for the
researchers means every note added in batches v1 to v5.

Unlike the organism list, a hard reload *does* clear a gene tab, because the shell is `no-cache` so
the tab is re-fetched. Confirmed on the References tab of ACC1, which showed empty and then showed
all three citations after Cmd-Shift-R.

For a demo or a meeting: open the pages in a private window, or hard-reload each one first.

This is a server setting rather than anything in the databases. Worth asking SRI whether the
seven-day lifetime on `/gene-tab` and `/get-organisms-json` is configurable -- a site whose data
changes gets no benefit from it, and it has now cost us time twice in one day.

## Open: SD108's synonyms are saved but the chooser does not use them

**Where it stands 10 Dec.** `out/sd108_synonyms.lisp` was applied and saved, the web server was
stopped and started, and reading the frame back confirms **SD108's organism frame now carries the
synonyms**. But `/get-organisms-json`, which is what the chooser searches, still reports
`SD108 synonyms: NONE` -- re-checked with a cache-busting query string and no-cache headers, so
this is the server's own answer, not a cached one. Searching "Issatchenkia" still returns only
`ISORI2`.

**So the organism frame's `synonyms` slot is not what feeds the chooser.** The batch wrote to a
real slot; it is just not the one that matters here.

**Best current theory: the chooser takes them from the taxonomy.** ISORI2's list -- *Saccharomyces
sp. p1*, *Saccharomyces krusei*, *Issatchenkia orientalis*, *Candida krusei*, *Candida
glycerinogenes*, *Candida acidothermophilum* -- is exactly NCBI's synonym set for the species, not
anything a person would type. If so, the fix is the organism's taxon assignment rather than a
synonyms slot, and SD108 is probably attached to a strain-level or incomplete taxon that carries no
synonyms of its own.

**Next step:** compare the two frames' taxonomy slots side by side, which the read-back probe
already prints. Nothing else is blocked by this. The database is live, listed in the chooser as
*Pichia kudriavzevii SD108*, and findable by that name or the direct link; only the search by the
organism's other name is affected.

## Mooney 2026 (rtRBA) assessed -- and pkRBA found for SD108 (17 Dec)

Followed up the note in the datasets spreadsheet pointing at "Eric's recent paper".

**The paper.** Mooney EJ, Suthers PF, Schroeder WL, Dinh HV, Li X, Shen Y, Xiao T, Call CM, Baron H,
Subramanian AM, Weilandt DR, Keber FC, Wuhr M, Rabinowitz JD, Maranas CD. "Metabolic flux and
resource balance in the oleaginous yeast *Rhodotorula toruloides*." Metab Eng 2026;94:169-181.
doi:10.1016/j.ymben.2025.11.012. PMID 41338332. **Not in PubMed Central** -- Elsevier, text-mining
licence only, so assume paywalled.

**We do not need the paper.** The model and every supplementary file are public at
`github.com/maranasgroup/rtRBA` under an **MIT licence**.

What it is: *rt*RBA, a genome-scale **resource balance analysis** model -- reaction stoichiometry
plus the enzyme needed to catalyse each reaction -- parameterised with new isotope-tracing flux
measurements and proteomics, and compared head-to-head with *S. cerevisiae*. Headline finding worth
repeating to the researchers: *R. toruloides* grows at nearly the same rate as *S. cerevisiae* while
consuming **one-fifth as much glucose**, routing it through the pentose phosphate pathway and TCA
cycle rather than glycolysis. Better predicted yields, lower predicted productivity.

### What is loadable, and what it is actually worth

| Item | Where | Verdict |
|---|---|---|
| Gene annotation, 1,114 rows | `suppMat/SCvsRT.xlsx`, sheet `rt-genes` | **Joins perfectly but adds little.** Its `protein_id` column (`RT09499`) maps to our `PID_9499` keys: **1,097 of 1,097 rows hit, 0 misses.** But this is the same iRhto gene table we already consumed through Dinh 2019. Only **3 genes** still showing a `jgi.p\|...` placeholder gain a real name: PID_15038 GRX1, PID_9681 COQ4, PID_12341 LOT6. |
| Alternative gene names | same sheet | **~99 genes** carry a different *S. cerevisiae* ortholog name from the one we used (PID_13002 ours PYK1 / theirs CDC19; PID_12154 ours GPD2 / theirs GPD1; PID_8790 ours GRX3 / theirs "GRX3,GRX4"). These are **not corrections** -- they are the same genes under another naming convention, and belong in the database as **synonyms**. Cheap, and it makes searches find things. |
| **KOG functional category** | same sheet, `KOG` column | **969 genes in our build get a real category, and we hold no KOG data anywhere.** Genuinely new. (1,093 cells are filled, but 124 of those say "Unassigned".) |
| **Measured metabolic flux** | `suppMat/MFA_fluxes.csv`, `SuppTable2` sheet "MFA-derived fluxes" | **The most interesting item.** 2,309 model reactions with measured flux normalised to glucose uptake, for both yeasts. Nothing else we hold carries measured flux. The Omics Viewer's upload dialog accepts **"Reaction identifiers and/or ECs"** in column 1, so this could be painted straight onto the metabolic map. The bridge is EC numbers, which the companion `sc-rxns` sheet carries alongside the shared reaction IDs. |
| in-vivo kapp values | `SuppTable2`, sheet "$k_{app}$ Values" | 282 enzyme turnover numbers. Niche, but novel. |
| Proteomics | `SCvsRT.xlsx`, `comparing-proteins` | **Probably nothing new for us.** The abundance table is the *S. cerevisiae*-vs-*R. toruloides* comparison, keyed on *S. cerevisiae* systematic names (593 rows), not a plain Rt table. The author list overlaps heavily with Li et al. 2026, whose Rt proteomics we already loaded. Worth one question to Patrick rather than more digging. |

### The surprise: pkRBA, for SD108

`github.com/maranasgroup/pkRBA` -- "Resource Balance Analysis model for *Pichia kudriavzevii*
SD108" -- was **pushed on 8 December 2026, nine days ago**. That is our SD108.

It carries `build_model/input/non-decomp/iPickudri866.json`, described in its README as "the updated
genome-scale metabolic model". This is almost certainly the update column G of the datasets
spreadsheet recorded the Maranas group as working on.

Checked against the iIsor850 we built SD108Cyc from:

- keyed on **`JL09_g####` locus tags**, exactly like our database -- no mapping needed
- 868 genes against our 852; 843 named against our 829
- 7 genes currently unnamed in our build are given a name by the model -- but **only 2 of them can
  take it as their page name** (JL09_g420 ALD4, JL09_g3719 PPA2). The other 5 are members of
  paralogue families the model does not separate: it puts `ATO2,ADY2` on four genes at once
  (g191, g192, g1692, g3775), `ORT1` on two, `ADE3` on two. Our database already holds each of
  those names on one gene, so the newcomers take the name as a **synonym** -- searchable, without
  two gene pages claiming to be the same gene. See "What was actually built" below.
- 16 of its gene IDs are not in our build at all, and they are mitochondrial (`iomATP6`, `iomATP8`,
  `iomATP9`) or non-gene placeholders (`SPONT`). Our build is from GCA_000764455.1, which carries no
  mitochondrial genome. Not a defect in either.
- a formatting trap: some gene IDs drop the prefix (`g1433` for `JL09_g1433`). Normalise before
  joining or 42 genes look missing when they are not.

### Suggested order of work

Items 1 to 3 are now built and waiting to run; item 4 is not started.

1. **pkRBA names into SD108** -- built.
2. **KOG categories into IFO0880** -- built.
3. **Orthologue names as synonyms** in IFO0880, plus the 3 real names -- built.
4. **Flux onto the metabolic map** -- the biggest and the only one needing design work, because it
   paints reactions rather than genes, which we have never done. Not started.

### What was actually built (17 Dec) -- two batches, neither run yet

`scripts/mooney_kog.py` generates both. Both obey the two naming rules IFO0880Cyc and SD108Cyc
were already cleaned to: a comma name is two names stuck together unless it ends in a bare number
(ADE5,7), and a name may appear on only one gene page.

**`out/sd108_pkrba_names_2026-12-17.lisp` -- 10 edits** (registry: `registry/sd108_pkrba_names.tsv`)

| | |
|---|---|
| 2 names | JL09_g420 -> ALD4, JL09_g3719 -> PPA2 |
| 8 synonyms | ATO2 and ADY2 on g191, g192 and g3775; ADE3 on g946; ORT1 on g2166 |

No citation on these: pkRBA has no publication we can find.

**`out/ifo0880_mooney_kog_2026-12-17.lisp` -- 1,044 edits**
(registry: `registry/gene_edits_ifo0880_mooney.tsv`)

| | |
|---|---|
| 3 names | PID_15038 -> GRX1, PID_9681 -> COQ4, PID_12341 -> LOT6. All three still read `jgi.p\|Rhoto_IFO0880_4\|N` today. The paper names them outright: the update exists "to include three genes omitted from iRhto1108C (LOT6, GRX1 and COQ4)". |
| 72 synonyms | alternative orthologue names (CDC19 beside our PYK1), the plain form of the 70 model-internal `_rt` names (PFK4 beside PFK4_rt), and both halves of the 2 comma names still live (GAL2,HXT7 and SOR2,SOR1) |
| 969 comments | one KOG functional category per gene, in words rather than a letter |

A KOG comment reads:

> Functional category (KOG): Amino acid transport and metabolism. Assigned in the JGI Mycocosm
> annotation of IFO0880 and carried in the gene table of the rtRBA resource-balance model
> (Mooney et al. 2026, supplementary file SCvsRT.xlsx), which is where this was read from.

The letters are turned into words using NCBI's own published table, saved at
`ref/mooney2026/cog_functional_categories.tab`, not from memory.

This batch is deliberately **separate from the main IFO0880 gene-edit batch**, which is already
applied. Nothing here requires re-running that one.

**Checks that passed:** every gene ID resolves in the build package (0 missing), no duplicate
rows, no two genes handed the same new name, ASCII only, balanced parentheses and closed strings
in both Lisp files, and the edit-form count matches the registry exactly. Each edit tests the
current value before changing it, so re-running either batch is harmless.

**To run them** (server, desktop Pathway Tools closed; nothing is on disk until `save-kb` returns):

```
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
pathway-tools -lisp
(load "/home/a-m/YOUR-NETID/sd108_pkrba_names_2026-12-17.lisp")
(cabbi-edits)                 ; dry run
(cabbi-edits :apply t)
(with-organism (:org-id 'SD108) (save-kb))
```

then the same for `ifo0880_mooney_kog_2026-12-17.lisp`, saving with `'IFO0880`. Restart the web
server afterwards so the running copy picks the changes up.

**Two things this turned up that are worth a decision:**

- The KOG categories reach only 969 genes because that is all the rtRBA gene table covers.
  **A JGI Mycocosm download of the IFO0880 annotation would cover all 8,490.** Same data, same
  source, seven times the coverage. It needs a JGI account, like the Pickud1 download already in
  `ref/dubinkina2024/`.
- The Rt model is now **iRhto1120**, not the iRhto1108 we cite. Worth correcting the next time
  the organism record is edited.

## Item E applied: the dose modifier, and the acid file is published (17 Dec)

Jessie asked to treat the item E dose question as agreed and publish what was waiting on it.

**Adopted:** `conc-<compound>-<value><unit>`, e.g. `conc-3hp-40gl`. Documented in the convention
docstring in `scripts/conditions.py`.

**One judgement call to flag.** Item E proposed `conc-3hp-40`, without a unit. I used `40gl`
instead, because `scripts/conditions.py` already carried `stress-3hp-20gl` as its worked example of
a dose-bearing modifier, and because "40" does not say 40 of what. Say the word and the script
renames them.

**What the acid conditions actually were** (Dubinkina 2024 Materials and Methods, read from
PMC10783018): YNB broth with amino acids and 2% glucose; *"the pH of the YNB broth containing 3-HP
and citramalate was adjusted to pH 3 using HCl"*; 1 h at 30 C. So they carry `ph-3.0`, which the
provisional columns did not record at all.

| was | is now |
|---|---|
| `PROVISIONAL_1h_40_3HP` | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-40gl_ph-3.0` |
| `PROVISIONAL_1h_80_3HP` | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-3hp-80gl_ph-3.0` |
| `PROVISIONAL_1h_40_citraM` | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-40gl_ph-3.0` |
| `PROVISIONAL_1h_80_citraM` | `io-sd108_batch_cs-glucose_lim-none_tea-oxygen_conc-citramalate-80gl_ph-3.0` |

`omics/io_dubinkina2024_rnaseq_tpm_acids_PROVISIONAL.tsv` is now
`omics/io_dubinkina2024_rnaseq_tpm_acids.tsv`, 4,220 genes, values unchanged. The four conditions
are registered: 45 conditions, 0 invalid.

**Still to run on the server.** The SD108 organism comment on the live site still ends with the
sentence about provisional column headings, which is now false.
`out/sd108_omics_note_fix_2026-12-17.lisp` removes just that sentence and leaves the rest of the
comment alone. Dry run by default; set `*apply*` to t, reload, `save-kb`, restart the web server.

**Open, not done: `medium-ynb` is missing from every Dubinkina condition.** All six of them are
YNB broth and ought to say so, the way the Shen conditions do. I left them alone because renaming
them changes the headers of two files that are already published, so it is a migration rather than
a fix in passing. It is cheap whenever we want it -- the script regenerates the files and
`conditions.py check` validates the registry.

## Numbered column keys published (17 Dec)

`scripts/omics_keys.py` writes a per-file column key into `omics/README.md` between generated
markers. For each of the 16 omics files it gives the number to type into the upload dialog, what
the viewer will call that column (Step n / Cn), the condition identifier, and the registry's plain
label for it. 115 columns keyed; the only unlabelled ones are the 26 statistics columns of
`rt_jagtap2021_rnaseq_limma_stats.tsv`, which is not a viewer file and is marked as such.

Regenerate after adding or rebuilding any omics file:

    python3 scripts/omics_keys.py

Also corrected the loading instructions in `omics/README.md`, which told the reader to tell the
viewer that the first row is a header. There is no such setting -- see the verification note above.

## Verified: the Omics Viewer discards our condition names (17 Dec)

Tested on the live server by loading `omics/io_shen2024_proteomics_relative.tsv` into SD108.

**Pathway Tools has no concept of a header row.** It read our first line as data for a gene called
`gene`, failed to match it, and warned: *"1 names or ids could not be matched to objects in the
database: gene"*. Columns are chosen by **number** in the upload dialog ("the first column is
numbered 0"), not by name.

How the conditions are then labelled:

| View | Label |
|---|---|
| Cellular Overview animation slider | Step 1 ... Step 6 |
| Omics DataTable | Step 1 ... Step 6 |
| Omics Dashboard | C1 ... C6 |

Searched the whole loaded page for the string `io-sd108`: not present anywhere.

Partial exception: Omics Dashboard -> Data Column Selection -> **Edit Data Column Labels or
Colors** gives one text box per column. A full identifier does render there, but wraps to three
lines, still truncates, and is not saved -- it must be retyped on every load.

**Click path to the viewer** (it is under **Metabolism**, not Analysis):
organism summary -> **Metabolism -> Cellular Overview** (or the grey **Metabolic Map** button; both
go to `/overviewsWeb/celOv.shtml?orgid=SD108`) -> right-hand **OPERATIONS** panel -> *Overlay
Experimental Data (Omics Viewer)* -> **Upload Single Omics Data from File**. Numbers rather than
colours: **OPERATIONS -> Invoke Omics DataTable -> For all Omics data**. Clear it with
**OPERATIONS -> Remove Omics Data**.

Per-file settings verified:

| File | Columns | Type | Scale |
|---|---|---|---|
| `io_shen2024_proteomics_relative.tsv` | `1`-`16` | Relative | 1-centered |
| `io_dubinkina2024_rnaseq_log2fc_vs_ph5.5.tsv` | `1 2 3 4` | Relative | **0**-centered |
| `io_dubinkina2024_rnaseq_tpm_means.tsv` | `1 2 3 4 5` | Absolute | -- |
| `io_shen2024_proteomics_abs_batch.tsv` | `5` (mean; 1-4 are replicates) | Absolute | -- |

Consequence for item E in the meeting notes (now rewritten): the naming scheme governs the files
and the registry, not the application. Length is not a cost, since nothing displays it;
distinguishability is, since the software gives no reminder. Added a third decision to item E --
publish a plain numbered key (`1 = batch control, 2 = C-limited D=0.12, ...`) with every omics
file, so a reader looking at "Step 4" can find out what it was.

## Item H is complete, both halves

**Done and verified live 10 Dec.** Every database that has omics files now carries an
"Experimental data files" note on its organism summary page, describing the repository and linking
to it, with the right file count for that organism:

| Database | Note says | Repository has |
|---|---|---|
| `SD108` | 5 Omics Viewer files | 5 |
| `IFO0880` | 8 Omics Viewer files | 8 |
| `YARLIY64008` | 3 Omics Viewer files | 3 |

16 in total, matching `omics/` exactly. The note names the papers each file comes from, points at
the README for what each one holds and how to load it, and flags that one file's column headings
are provisional pending the growth-condition naming decision.

So both directions work now: the repository lists and links the files, and each database points
back at the repository.

## Action: confirm the PGDBs are in IGB CNRG's backups

**What to ask for.** One directory on `cabbi-biocyc.igb.illinois.edu`:

```
/opt/pathway-data/ptools-local/pgdbs/
```

**Measured 10 Dec: 1.5 GB in total** -- `user/` is 1.5 GB and `registry/` is 8 KB. It holds nothing
else; the bundled MetaCyc and EcoCyc databases live elsewhere, so there is nothing to exclude.

`user/` holds the databases themselves -- one directory per database (`ifo0880cyc/`, `sd108cyc/`),
each with a version subdirectory containing `kb/`, `input/`, `reports/` and a `default-version`
file. `registry/` holds the registry metadata and the source files each build was made from.

The irreplaceable file is the knowledge base itself, e.g.
`pgdbs/user/sd108cyc/29.5/kb/sd108base.ocelot`. Every curated name, synonym, note and link lives
there.

**Why it matters, in one line for the ticket:** most of this is reproducible from the public
repository, but edits made through the Pathway Tools interface are not. The "Experimental data
files" note now on three organism summary pages exists only in those `.ocelot` files; there is no
script to replay it.

**Worth asking them:** whether a backup taken while the service is running could catch a database
mid-write. Pathway Tools writes the knowledge base when `save-kb` is called, which is occasional
rather than continuous, so the window is small -- but they will know whether their snapshots
handle it.

This also underpins the recommendation to grant researchers write access, which assumes the
databases are recoverable.

## 1a-quater. Omics Viewer files for SD108 -- Shen 2024 (9 Dec)

Two files in `omics/`, built by `scripts/shen_omics.py` from the paper's Illinois Data Bank deposit
(doi:10.13012/B2IDB-7981190_V1, CC BY): absolute protein abundance in batch growth (4,746 proteins,
four replicates) and relative abundance across all 16 growth conditions (1,871 proteins).

**No gene mapping was needed.** The authors published their own UniProt-to-`JL09_g####` assignment
in Table S10c. Where it overlaps our reciprocal-best-hit pairing the two agree on 1,046 proteins and
disagree on 25; the authors' own assignment is used throughout.

All 16 conditions are registered: batch, plus carbon-, nitrogen- and phosphorus-limited chemostats
at dilution rates 0.12, 0.18, 0.23, 0.34 and 0.45 per hour. Table S1 of the deposit confirms the
rates corrected earlier.

**Not yet test-loaded**, same as the Dubinkina files.

Still unused from the deposit: `TableS7_FluxIo.csv` (reaction-level flux, 328 KB) and
`TableS15_FunctionAssignment.txt`. Flux is per reaction rather than per gene, so it would load
differently.

## 1a-ter. Omics Viewer files for SD108 -- Dubinkina 2024 (9 Dec)

Three files in `omics/`, built by `scripts/dubinkina_omics.py` from Table S2 of the paper:
mean TPM per condition, log2 fold-change against the pH 5.5 control, and the two organic acids
in a separate provisionally-named file.

4,220 of 5,140 genes carry through. The gene-ID mapping (JGI Mycocosm Pickud1 -> `JL09_g####`)
was done by reciprocal best hits and then checked against an independent route through the
`C5L36_` locus tags in the JGI headers: **the two routes agree on all 4,213 genes where both
give an answer.**

**Not yet test-loaded.** Whether the Omics Viewer resolves mixed-case `JL09_g1` against SD108Cyc's
upcased frame IDs is a server-side check, the same one the IFO0880 files needed.

The four acid conditions still have no registry identifiers, because the growth-condition
convention has no concentration modifier and 40 g/L and 80 g/L would collide.

## 1a-bis. Omics Viewer files for IFO0880 (9 Dec)

`omics/`: 8 files from `scripts/make_omics_files.py`.
- **Jagtap 2021 RNA-seq**, 8,072 genes: log2FC vs glucose and vs YP, log2 CPM means and samples,
  plus full limma stats.
- **Li 2026 Rt proteomics**, 2,383 genes: log2FC N/P vs replete, plus absolute means and samples.

Keyed on `PID_N`, with condition-ID headers.
- **Li 2026 Yl proteomics**, 2,295 genes for YARLIY64008Cyc, keyed on frame IDs `G2OZE-N` (W29 data on the Y-64008 database, through confident RBH pairs). Verified against the authors' numbers, and the biology
checks out (glyoxylate shunt on acetate; flat XKS1 on xylose). `omics/README.md` explains loading.
**Not yet tested in the actual Omics Viewer.** Hosting (linking them from the site) is still to decide.

## 1a-ter. Scripted gene edits, first batch ready (9 Dec)

`GENE-EDITS-IFO0880.md` has the full procedure. `scripts/gene_edits.py` turns
`registry/gene_edits_ifo0880.tsv` into a Lisp file, which is run once in `pathway-tools -lisp` on the
server. The first batch has 8,904 edits:
- cited notes on 16 Cao 2022 TAL targets and 177 Jagtap 2021 key genes;
- 79 name changes;
- old-database synonyms restored;
- `mRNA_N` synonyms for all genes.

63 name conflicts are in `review/ifo0880_gene_names_review.tsv` for researchers. The Lisp is tested
against a mock database in SBCL. **Applied and saved on the server 9 Dec** (ACC1 verified in `pathway-tools -lisp`; gene frame IDs are `PID_N`). Backup: `~/ifo0880cyc-before-edits-2026-12-09.tgz`. Gene page verified: |CITS: [PMID]| renders as numbered references [1], [2]. The References tab is EMPTY (no Publication records for the PMIDs). The probe ran; the fix is `out/ifo0880_gene_edits_2026-12-09-v2.lisp`, which creates PUB-35701887 and PUB-34491401 (mock-tested; **not yet run on the server**).

## 1c. NEW PGDB `SD108` (Io): package ready (9 Dec)

`out/sd108_pathologic_input_2026-12-09.tar.gz` (md5 ecd93d994c8f4ca03219574ea92e845c), from
`scripts/build_sd108_input.py`. Genome GCA_000764455.1; 7,107 genes over 2,324 scaffolds.
Annotation: iIsor850 model (850 names), P. kudriavzevii UP000249293 RBH (2,763 functions),
S. cerevisiae UP000002311 RBH (932 names, 1,494 SGD links). 3,378 genes stay hypothetical.
Validator clean; 7,044/7,107 translate exactly (63 partial genes at contig edges differ by one
terminal residue). **Key finding: ISORI2 has no names or links at all, so the planned
ISORI2-to-SD108 annotation transfer is dead; SD108's own UniProt proteome is withdrawn.**
**BUILT AND VERIFIED on the server 9 Dec** (batch mode, PGDB at version 29.5): 7,107 genes,
2,324 replicons, 333 pathways, 2,724 enzymatic reactions, 1,783 named genes, organism resolved as
Pichia kudriavzevii. Cellular Overview generated and saved. **LIVE on the public site** (service restarted 10 Dec 08:16; verified same day). It is published at
`/SD108/` -- https://cabbi-biocyc.igb.illinois.edu/SD108/organism-summary -- and the name fixes are
confirmed in the served copy, checked in both directions: `JL09_G20` shows as **ARO10** with `PDC6`
among its synonyms, and `JL09_G72` shows the bare locus tag **`JL09_g72`** with `ERG5` demoted to a
synonym, which is what the contested-name rule was supposed to do.

**Usability hazard found 10 Dec -- worth raising with the researchers.** The organism selector lists
SD108 under **P** for *Pichia kudriavzevii*, not under *Issatchenkia* or SD108, and it sits directly
below a second entry named plain **`Pichia kudriavzevii`** -- the old uncurated JGI build ISORI2BASE,
which has no gene names, synonyms or links at all. The two differ only by the strain suffix. Searching
a `JL09_` locus tag in the wrong one returns no results, which reads as an empty or broken database
rather than as the wrong database. This already caught us once. Renaming or retiring ISORI2BASE would
remove the trap. Gene frame IDs are UPPERCASED (`JL09_G50`).
Name fixes ready and mock-tested: `out/sd108_name_fixes_2026-12-09.lisp` (259 edits) resolves the
46 comma-joined and 70 contested names the IFO0880 way, leaving 1,697 named genes and no duplicates.
**Applied and saved on the server 9 Dec 2026.** Confirmed 10 Dec: the live `sd108cyc` differs from the
pre-edit copy `sd108cyc-prenames-2026-12-09` in the knowledge-base files only (`kb/sd108base.ocelot`
and its rotation backup), which is what an edit batch followed by `save-kb` changes and nothing else.
The run reported NAME-CHANGED 127, SYNONYM-ADDED 51, SYNONYM-ALREADY 81, 0 not found -- matching this
batch's 127 name and 132 synonym edits exactly. A read-only dry run on 10 Dec closed it out:
**NAME-ALREADY 127, SYNONYM-ALREADY 132, 0 not found or ambiguous** -- every edit already in place. `sd108cyc-prenames-2026-12-09` is therefore the
rollback copy: keep it until SD108 is verified live, and move it out of `pgdbs/user/` before any
web-server restart so it is not published alongside the real databases.
Instructions and results: `BUILD-SD108.md`. **Was not built via the GUI.** Builds via PathoLogic **batch
mode** (`-patho`), not the GUI: with 2,324 replicons the wizard dialogs run off the bottom of the
screen. Package carries `organism-params.dat` so no dialogs are needed. Package renamed
`out/sd108_pathologic_batch_2026-12-09.tar.gz` (md5 0d1c2a736323fd12319fd486f2df4aec).

## 1b. Trial build `RTIFO0880`: PASSED (9 Dec)

Built on the server. Trial Parse was clean apart from EC warnings. All five checks pass:
30 replicons (18 listed + 12 small "undisplayed"), `scaffold_4` present with 253 genes,
**8,490 genes**, 20,683,845 bp, **316 pathways** (live DB: 1), 1,745 enzymatic and 62 transport reactions,
860 enzymes. `ATH1` = SGD:YPR026W, EC 3.2.1.28, 939 aa, matching JGI, so the exon structure was read correctly.
The summary line also carries the iRhto1108 ID (`rt0008`) and the Dinh 2019 DOI.

The build ran **without BLAST** (not installed on the server), so the Pathway Hole Filler was skipped.

**Fixes for the final package**, from the Trial Parse warnings:
- drop `1.1.1.n12` (2 genes)
- resolve ambiguous transferred ECs: 1.11.1.15 (8 genes), 2.1.1.43 (7), 5.4.2.1 (2)
- replace deleted 1.5.3.11 (FMS1)
- optionally update the unambiguous pre-2018 ECs (PathoLogic converts these itself)
- add UniProt links (6,522 genes)

**Before the final build:** get BLAST+ installed on the server (ask IT), so the hole filler runs.

## Server access (as of 10 Dec 2026)

The data manager has sudo on `cabbi-biocyc.igb.illinois.edu`, but **only some of it works**. These two
are confirmed working and are enough to bring a newly built or edited PGDB live:

```bash
sudo systemctl stop pathway-tools
sudo systemctl start pathway-tools
```

Much else under sudo does not. `journalctl -u pathway-tools` was refused, so the service's own startup
log is not readable this way. **Assume a sudo command fails until it is tried**, including file
operations under `/opt/pathway-data/` -- anything that needs to move or delete a PGDB directory there
may need IT after all.

The service is a normal systemd unit, `pathway-tools.service`, enabled, running as user `pathway+`
under `xvfb-run` (it needs a virtual X display), started as:

```
/opt/pathway-tools/pathway-tools -www -www-publish all
```

`-www-publish all` publishes **every** PGDB in `ptools-local/pgdbs/user/`, which is why leftover trial
or backup copies must be moved out of that folder before a restart, not merely ignored.

No restart is needed to *edit* a live PGDB -- a Lisp batch plus `save-kb` writes to disk -- but the
running web server keeps serving its in-memory copy until it is restarted.

## 2. Still needs you

1. ~~Trial build of `RTIFO0880`~~ done; move the trial DB out of `pgdbs/user/` before any web-server restart.
   Original instructions: in the Pathway Tools app (steps in the 8 Dec doc §3; package
   `out/rtifo0880_pathologic_input.tar.gz`, unchanged). I can't reach the server from here.
   Paste back the Trial Parse messages and the after-build checks (30 replicons, 8,490 genes,
   `ATH1` = 939 aa starting `MPASRRSRLLLAAAASIPLA`). Remove the trial DB before any web-server restart.
2. **Meeting confirmations:** TAL/engineered-strain scope; the condition convention incl. the
   additions above; DOIs/details for Shen 2024, Dubinkina 2024, Mishra.

## 3. Next work I can do without the server

**UniProt pairing for Rt: done 9 Dec** (`out/rt_jgi_uniprot_rbh.tsv`). UniProt's R. toruloides reference proteome UP000199069
has 7,496 proteins: 865 carry Rhea links and **none carries a KEGG link**. **6,522 of our 8,490 genes** pair confidently
(median identity 100%), and 788 of those gain gene-level Rhea links. KEGG has no gene-level route for
this species from UniProt; KEGG only via pathway names/EC (already in PathoLogic's output).
Li 2026 Rt proteomics (`out/rt_li2026_to_jgi.tsv`): 2,212 IDs agree with the pairing, 155 more are
rescued by it, 1 disagrees, 70 are paper-ID-only, 303 unresolved (most are the 254 unquantified rows).

Rt first, in this order:
- ~~**Final Rt package (`IFO0880`)**~~ done 9 Dec: built with UniProt links and **LIVE on the server** (8,490 genes, 316 pathways). See FINAL-BUILD-IFO0880.md.
- ~~**Rt gene notes**~~ done 9 Dec: Cao 2022 TAL targets + Jagtap Key Genes, cited, newest-name rule; applied in edit batch v1. 63 name conflicts await researcher review (`review/ifo0880_gene_names_review.tsv`).
- ~~**Both Maranas versions**~~ ready 9 Dec in edit file v3 (organism note and 6 gene notes; see GENE-EDITS-IFO0880.md). Model differences beyond biomass = the 2023 update missing from iRhtoN (tell the Maranas group).
- ~~**Omics Viewer files**~~ built 9 Dec: `scripts/make_omics_files.py` -> 11 files in `omics/` (8 Rt, 3 Yl), verified against the papers' own numbers. **Test-loaded in the Omics Viewer 9 Dec 2026 -- confirmed working.** Distribution decided: linked from the public GitHub repository.
- ~~**Integration-site loader**~~ done 9 Dec: `scripts/integration_sites.py` -> `out/rt_integration_sites.{tsv,gff3}` (1,937 sites, 21 characterized) + 34 gene notes in edit file v4. Data came from Illinois Data Bank IDB-4854964, not the GitHub repo (which holds only code).
- ~~**Growth-observation and essentiality loader**~~ done 9 Dec: `scripts/growth_essentiality.py` -> `out/rt_gene_essentiality.tsv` + 1,080 notes in edit file v5 (1,079 gene essentiality + 1 organism growth note). All experimental observations, clearly labelled; model predictions deliberately not loaded. **Batch v5 applied to IFO0880Cyc 9 Dec 2026.**
- ~~**TIP transporter review table**~~ done 9 Dec: `review/ifo0880_transport_review.tsv` (85 proposals).
  The proposals were **never in the database** -- only 9 transport reactions exist there. They survive only in PathoLogic's own report, `<pgdb>/29.5/reports/transport-summary_2026-12-09.txt`, now copied to `out/`. `scripts/transport_review.py` parses it; `out/ifo0880_probe_transporters.lisp` (read-only) separately dumped the 9 real reactions to `out/ifo0880_transport_dump.tsv`.
  **85 proposals reduce to 10 real decisions.** 75 are mechanically rejectable: 67 use `periplasm` or `chloroplast stroma` (neither exists in yeast), 8 have no equation, 6 no substrate, 3 a substrate misparsed out of a protein name. The 10 left are 8 hexose transporters, ATG22 (L-isoleucine) and OAC1 (oxaloacetate).
  **Two need domain judgement the flags cannot give:** ATG22 is a vacuolar amino-acid effluxer in yeast, so `extracellular space -> cytosol` is probably the wrong membrane; and OAC1 imports oxaloacetate *into* mitochondria, so the proposed direction may be reversed.
- ~~**Review queue**~~ done 9 Dec: `scripts/review_queue.py` -> two TSVs, same shape as the transporter table (evidence, then empty DECISION / NOTES).
  - `review/io_iisor850_pair_review.tsv` **151 rows**, all of them real decisions: 14 model genes with no SD108 counterpart, 72 non-reciprocal matches where a paralogue may have been picked, 65 reciprocal hits whose alignment covers too little.
  - `review/rt_li2026_id_review.tsv` **529 rows**, of which **275 change anything**: 70 paper-only IDs and 95 unresolved accessions that carry measurements, plus 109 rescued by our pairing that deserve a spot check. The remaining 254 carry no measurements, so leaving them unresolved costs nothing. Rows are sorted by consequence, not by uncertainty.
  - **Applied to the omics files 9 Dec**: `make_omics_files.py` now prefers a full-length identical sequence match over the paper's Gene ID. It fires on 12 Li Rt rows and changes one: A0A0K3CCU2's measurements moved from TNA1 to STL4_rt. The other 11 are `9176|9177`-style double IDs where the outcome was already right.
  - **The one outright disagreement is settled**: Li's A0A0K3CCU2 is JGI **11924** (STL4_rt), a 100% identity reciprocal best hit over the full length of both proteins; the paper's ID 12221 is TNA1, a different gene that pairs cleanly with A0A0K3C9C4. No researcher needed.
- ~~Reload the ~38 old-database curation items~~ **complete (checked 9 Dec).**
  - **Names and SGD links:** every curated name and SGD link is in the rebuild, or is a synonym from edit batch v1. The 16 old records with no protein ID all match rebuilt genes by position.
  - **Old SGD values not reloaded:** the 17 that differ are typos the rebuild fixed (e.g. PR026W, YDR483W for VMA3).
  - **History notes not reloaded:** the old 'Please Edit This' placeholder history notes were deliberately left out.
- **Engineered-strain generator** -- scope answered 9 Dec: (1) a **separate PGDB per strain**, decided at an earlier meeting; (2) **every engineered CABBI strain**, not just Cao's TAL producers; (3) **full detail** (plasmids, promoters, copy number, integration site); (4) **maintained by the data manager**.
  **Blocker: the genotypes do not exist in the repo.** `ref/cao2022_tal/` has target genes, protein IDs, primers and N20 sgRNA sequences, but not which strain carries which edits. Someone must supply a strain list before any strain database can be generated.
  Given (4), the generator must make adding a strain **one manifest row**, not hand curation.
  **Manifest designed 9 Dec: see STRAINS.md** -- `registry/strains.tsv` + `registry/strain_edits.tsv`, validated by `scripts/strains.py` (cross-checks gene IDs against the build and integration sites against the Xu 2025 data). Seeded with 18 edits from Cao 2022: 6 confirmed knockouts, 10 inferred overexpressions, 2 cassettes. **0 strains buildable** until someone says which strain carries which edit.

## 4. Files

```
cabbi_biocyc/
  STATUS.md                     this file
  README.md                     toolkit README (from 8 Dec)
  scripts/                      8 Dec toolkit + new:
    map_ncbi_to_jgi.py          NCBI scaffolds/proteins -> JGI scaffolds/protein IDs, by sequence
    rbh_pair.py                 reciprocal-best-hit pairing of two proteomes (needs DIAMOND: brew install diamond)
    conditions.py               validate registry; rename media .fba files to condition IDs
  registry/conditions.tsv       condition registry (source of truth)
  media/                        six .fba nutrient blocks, renamed to condition IDs
  out/                          all tables (8 Dec + new mappings above)
  ref/                          downloaded references: NCBI Rt/Io/Yl assemblies+proteomes,
                                rt88_growth data, Li 2026 supplement + Yl UniProt sequences
```
