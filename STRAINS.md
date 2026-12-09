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

## Next steps

1. Get the real strain list and genotypes (ask the Zhao lab; the paper does not have them)
2. Split the placeholder into one row per strain and reassign the edits
3. Confirm the 10 `inferred` edit types
4. Then write the generator
