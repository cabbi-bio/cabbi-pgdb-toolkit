# Engineered-strain manifest

Scope settled with the researchers on 9 Dec 2026: **a separate PGDB per engineered strain**, for
**every engineered CABBI strain**, at **full detail**, maintained in-house by Jessie.

That is a lot of databases for one person, so the whole design turns on one rule: **adding a strain
is a row in a spreadsheet, never hand curation in Pathway Tools.** These two files are the only
thing anyone edits; a generator reads them and builds the databases. When the wild-type database is
rebuilt, the strain databases are regenerated, not re-curated.

## The two files

| File | One row per | Edited by |
|---|---|---|
| `registry/strains.tsv` | engineered strain | hand |
| `registry/strain_edits.tsv` | genetic edit, pointing at a strain | hand |

`scripts/strains.py` validates both and reports what is still blank. It is not a build step; it
just stops bad data reaching the generator.

### strains.tsv

`strain_id` (`<org>-<parent>_<label>`, matching the condition-ID style), `pgdb_id` (the Pathway Tools
organism ID to create), `display_name`, `species`, `parent_strain` (the wild-type PGDB), `product`,
`method`, `publication_pmid`, `status`, `source`, `notes`.

`status` is one of `published`, `in-house`, `proposed`, `placeholder`. A **placeholder** is never
built.

### strain_edits.tsv

`strain_id`, `edit_order`, `edit_type`, `target_gene_id` (a `PID_N` in the parent database),
`target_gene_name`, `inserted_gene_name`, `inserted_source_organism`, `inserted_sequence_id`,
`promoter`, `terminator`, `copy_number`, `integration_site`, `method`, `guide_sequence`,
`selection_marker`, `evidence`, `status`, `notes`.

`edit_type` is one of `knockout`, `knockdown`, `overexpression`, `promoter_swap`,
`heterologous_insertion`, `cassette`, `marker_removal`.

`status` is `confirmed` (the source states it), `inferred` (we worked it out and it needs checking)
or `unknown`.

## What the validator checks

- Strain IDs are unique and well formed; every edit points at a real strain
- `edit_type` and both `status` vocabularies
- **`target_gene_id` is a real gene** in `build/ifo0880/*.pf`
- **`integration_site` is a real site** from `out/rt_integration_sites.tsv` (the Xu 2025 data)
- Which fields each edit type still needs, listed per row

Unfinished is not an error. Only genuinely wrong data gives a non-zero exit.

## Current state: nothing is buildable yet

Seeded from Cao et al. 2022 (PMID 35701887), Tables S1a and S1b: **18 edits, 0 usable strains.**

- **6 knockouts** — LRO1, DGA1, CIT2, MLS1, NTE1, YIA6 — `confirmed`, each with its N20 sgRNA
  sequence from Table S1b
- **10 overexpressions** — ACL1, ACS1, ALD5, ACC1, ME1, PDH-E1, PDH-E3, PEX10, PDC1, AMPD1 —
  `inferred`. **Table S1a gives cloning primers only and never states the edit type.** Confirm with
  the Zhao lab before trusting any of these.
- **2 cassettes** — ZPK (the heterologous gene; source organism not stated) and the gRNA cassette

**The blocker:** the paper's supplementary tables list engineering targets but never say which
strain carries which edit. Every edit above sits on one placeholder strain,
`rt-ifo0880_tal_cao2022_UNASSIGNED`, which exists only to hold them. Until someone splits that into
real strains, no database can be generated — and no amount of code fixes that, because the
information was never published.

Also missing throughout: promoters, copy numbers, integration sites, terminators and markers. The
validator lists them per row.

## Alternatives: what separate databases buy, and what else would do (17 Dec 2026)

Jessie asked what the alternatives are, what separate databases actually get us, what is missing to
create them, and whether anything is *just as good*. Short answer: the choice matters less than it
looks, because **nothing is currently blocked on it** — the blocker is missing genotype
information, and that blocks every option equally.

### What a separate PGDB per strain actually buys

1. **A browsable strain.** Its own entry in the organism chooser, its own metabolic map, gene
   pages, pathway predictions. This is the only option that gives a researcher something to look
   at and click through for an engineered strain.
2. **Side-by-side comparison.** Pathway Tools compares PGDBs directly — reactions, pathways,
   compounds, proteins, orthologs, transporters, transcription units — so "what changed between
   wild type and our TAL strain" becomes a built-in report rather than a manual exercise.
3. **Flux balance analysis per strain.** A MetaFlux model belongs to a PGDB, so predicting
   production under a medium wants a PGDB for the strain that produces.
4. **Somewhere to put the strain's own omics data.** Engineered strains get their own experiments,
   and an Omics Viewer file loads into one database.

### What it costs

- **A full PathoLogic build each.** Not a copy of the parent with edits applied — a build.
  SD108 took hours (2,324 replicons); IFO0880 has 30 and was faster, but neither is quick.
- **An annotated genome per strain, which we do not have.** No CABBI engineered strain has been
  sequenced and annotated for this purpose. Each build would run on a genome we *construct* —
  parent plus the edits — so the database would be exactly as right as the manifest, and no righter.
- **Disk.** `/opt/pathway-data/ptools-local/pgdbs/` is 1.5 GB for seven organisms today.
- **Rebuild coupling.** The wild type is not finished changing. IFO0880 carries 10,089 curated
  edits; every one would have to be replayed into each strain database on every rebuild. Scripted,
  but it is real work and a real source of drift.

### What is missing to create them

Not software. Information, listed in full under *Current state* above:

1. **Which strain carries which edit.** Cao 2022 lists 18 engineering targets and never says.
   Everything sits on one placeholder strain. No amount of code fixes this; it was never published.
2. **10 of the 18 edit types are inferred** from cloning primers and need the Zhao lab to confirm.
3. **Promoters, copy numbers, integration sites, terminators, markers** — largely blank.
4. **The generator is not written.** This is the only item we control, and it is the cheapest of
   the four.

### The alternatives, and how far each goes

| Option | Gives you | Does not give you |
|---|---|---|
| **A separate PGDB per strain** (current scope) | browsable network, comparison, FBA, per-strain omics | costs a build each; needs a constructed genome |
| **Knockout data in the wild-type PGDB** | Pathway Tools has a documented gene-essentiality schema: growth phenotype under a given knockout, tied to growth conditions, several observations allowed per knockout. Covers the 6 confirmed knockouts properly, with no new database. | nothing for heterologous insertions, which is most of what CABBI does |
| **Pan-genome PGDB** | one database showing core and strain-unique genes across strains | **not a substitute.** It is built *from* existing strain PGDBs, so it needs them first, and it is designed for natural ortholog variation rather than deliberate edits |
| **The registry alone** (what exists today) | a structured, validated, diffable record of every strain and edit; costs nothing; already working. The Cao target-gene notes are already cited on the wild-type IFO0880 gene pages. | no map, no FBA, nothing to browse |
| **SmartTables per strain** | a named gene group inside the wild-type database, shareable, quick | a list, not a network |

### Is anything *just as good*?

It depends on what the strains are for, and the three purposes pull apart:

- **To record what was built** — the registry is already better than a PGDB would be. It is
  validated, diffable, and reviewable by someone who does not use Pathway Tools.
- **To predict production** — what you need is a MetaFlux model, which is a reaction patch on top
  of the wild-type network. A separate browsable database is not the point.
- **To let a researcher explore an engineered strain's metabolism** — only a separate PGDB does
  this, and nothing else comes close.

**Suggested shape, if the group wants one:** keep the registry as the complete record for every
strain, and build a PGDB only for strains someone will actually browse or model. That is zero
strains today. It keeps the agreed scope available without committing one person to maintaining a
database per strain before a single strain has been identified.

**What to ask the group:** not "one database per strain or not", but *which strains will anyone
open?* The answer sizes the work, and it can be revisited per strain instead of once for all of them.

## Next steps

1. Get the real strain list and genotypes (ask the Zhao lab; the paper does not have them).
   A draft of that request is at `../ASK-ZHAO-LAB-strains.md`, outside the repository.

   To be clear about what is being asked for, because it differs from every other database here:
   **there is no genome to download for an engineered strain, and there never will be.** IFO 0880
   and SD108 are wild strains, sequenced and deposited, so a file exists. An engineered strain is
   one a lab made by editing a wild one; it exists as yeast in a freezer, and nobody sequenced it
   afterwards. Its database is built from the parent's genome plus a written list of the changes.
   That list is the thing we do not have.
2. Split the placeholder into one row per strain and reassign the edits
3. Confirm the 10 `inferred` edit types
4. Then write the generator
