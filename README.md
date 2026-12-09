# cabbi-biocyc importer toolkit

Offline tooling for getting CABBI data into the Pathway Tools PGDBs. Nothing
here needs a Pathway Tools licence or a running server: it works from a MySQL
backup of the Ocelot frame store plus the published model files.

Drop this beside the existing `rhto-biocyc/` directory.

## Scripts

| Script | What it does | Needs |
|---|---|---|
| `scripts/ptools_dump_to_sqlite.py` | Loads a Pathway Tools MySQL dump (the Ocelot frame store) into SQLite so the PGDBs can be queried offline | stdlib |
| `scripts/pgdb_gene_table.py` | Exports every gene record's current state — frame id, common name, synonyms, whether it has cross-references | stdlib |
| `scripts/check_model_uniprot.py` | Checks which UniProt accessions in an SBML model still resolve, before relying on them to pair genes | stdlib + network |

```bash
python3 scripts/ptools_dump_to_sqlite.py daily_pathwaytools_<date>.sql -o pgdb.sqlite
python3 scripts/pgdb_gene_table.py pgdb.sqlite --kb ISORI2BASE -o out/genes_ISORI2BASE.tsv
python3 scripts/check_model_uniprot.py iIsor850.xml -o out/uniprot_status.tsv
```

`pgdb.sqlite` is derived and regenerable in about two seconds, so it is not
kept as an artifact.

## What the backup contains

From `daily_pathwaytools_2026-11-13_17h00m_Friday.sql` (75,518 frames, 4 KBs):

| KB | Organism | Gene frames | Common name | Synonyms | Any DBLINKS |
|---|---|---:|---:|---:|---:|
| `ISORI2BASE` | *P. kudriavzevii* (= *I. orientalis*) | 4,894 | 4,894 | 0 | 0 |
| `YARLIY64008BASE` | *Y. lipolytica* | 6,571 | 6,571 | 0 | 0 |
| `ZYGROU1BASE` | *Z. rouxii* | 4,993 | 4,993 | 0 | 0 |
| `GCF_029532465BASE` | *L. tetrasporus* | 8,094 | 0 | 7,861 | 370 |

**Not in the backup:** `IFO0880Cyc` (*R. toruloides*). It is the Registry-style
install and lives outside `ptools-local/pgdbs/user/`.

**Also not in the backup:** `liptet1cyc`, the older file-based *L. tetrasporus*
build. Its content is only in an Allegro Lisp FASL (`.ocelot`), which needs
Pathway Tools to read.

## Three findings that change the plan

**1. The three JGI-built databases have no gene-level curation at all.** For
Isori2, Yarrowia and Zygosaccharomyces, `COMMON-NAME` is the raw JGI identifier
(`jgi.p|Isori2|203785`), there are zero synonyms and zero cross-references on
any gene or protein frame. The only DBLINKS anywhere in those KBs are on
compounds and chromosomes — inherited MetaCyc reference data, not curation.

So the "compare against what's there and fix the errors" workflow has no input
for these three. They are a pure load, not a diff. The only database where a
2023 annotation load happened is Rt, which is the one missing from the backup.

**2. The two *Lipomyces* builds are shaped differently and need reconciling.**
`GCF_029532465BASE` is keyed on locus tags (`POJ06DRAFT_100016`) with no
common name, 7,861 synonyms and 370 genes carrying cross-references. It is also
far richer metabolically (818 enzymatic reactions, against Isori2's none in the
top classes). Someone has to decide which *Lipomyces* build is authoritative
before any curation goes in.

**3. The Io model's UniProt accessions have largely rotted.** Of 850 gene
products in `iIsor850.xml`, 844 distinct accessions, **only 266 still resolve —
269 of 850 genes, 31.6%**. All live entries are *P. kudriavzevii*. The remainder
are deleted TrEMBL entries.

This kills UniProt-based pairing as the cheap route from the SD108 model to
`Isori2Cyc`: two thirds of the genes have no usable accession. Pairing has to be
done on protein sequence instead. See `out/uniprot_status.tsv` for the per-gene
breakdown.

## Outputs in `out/`

- `genes_*.tsv` — current gene-record state for each of the four PGDBs
- `uniprot_status.tsv` — per-gene UniProt resolution status for `iIsor850`
