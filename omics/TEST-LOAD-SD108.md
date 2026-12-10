# Test-loading the SD108 files into SD108Cyc

Five files were built for SD108 — two datasets — and none has been loaded. This is the check that
they work. Navigation in the Omics Viewer is the same path used for the IFO0880 files; what follows
is the SD108-specific part: what to load, how to load it, and what to look at.

## Before starting

**SD108Cyc has to be visible in the web server.** That is the restart still outstanding. Until it
is done there is nothing to load the files into.

## The thing being tested

**Do the gene identifiers resolve?**

All five files are keyed on mixed-case `JL09_g1`. PathoLogic upper-cases gene frame IDs when it
builds, so the database holds `JL09_G1` and keeps the mixed-case spelling as a synonym. The
expectation is that the viewer matches the synonym. That has not been tested.

**It fails quietly.** If the identifiers do not match, the viewer loads the file without complaint
and paints nothing. A blank or near-blank map is the symptom, not an error message. Treat an empty
map as a matching failure, not a biological result.

**If it fails,** regenerate with upper-case identifiers:

```
python3 scripts/dubinkina_omics.py build --upper
```

```
python3 scripts/shen_omics.py build --upper
```

Re-run either without the flag to go back. Test one file first before regenerating both sets.

## Load in this order

| Order | File | Load as | Why |
|---|---|---|---|
| 1 | `io_shen2024_proteomics_relative.tsv` | **ratios, NOT log ratios** | 16 conditions, centred on 1 |
| 2 | `io_dubinkina2024_rnaseq_log2fc_vs_ph5.5.tsv` | **log ratios** | centred on 0 |
| 3 | `io_shen2024_proteomics_abs_batch.tsv` | absolute | mass fractions |
| 4 | `io_dubinkina2024_rnaseq_tpm_means.tsv` | absolute | TPM |
| — | `io_dubinkina2024_rnaseq_tpm_acids_PROVISIONAL.tsv` | **do not load** | column names are placeholders |

**The ratio-versus-log-ratio distinction matters and is easy to get wrong.** Shen's relative values
are linear ratios against batch growth: every batch value is exactly 1, nothing is negative, and
the median is 1. Dubinkina's are log2 ratios against the pH 5.5 control: centred on 0, negatives
throughout. Load either one under the other's setting and the map will be confidently wrong rather
than blank — a ratio of 1 means "no change", but read as a log value it means a doubling.

The last file is held back deliberately. Its column headings are placeholders, because the naming
scheme cannot yet record a dose. Loading it would put provisional labels in front of people as
though they were settled.

## Spot-checks

**Shen, relative** (1,871 genes × 16 conditions). `JL09_g810` has the widest spread in the file:
about **7.0** in the carbon-limited chemostat at 0.12/h, **1** in batch, and about **0.14–0.22**
under nitrogen and phosphorus limitation at 0.45/h. If that gene swings from strongly up to
strongly down across the conditions, the file is being read correctly.

**Shen, absolute** (4,746 genes). Values are mass fractions, so they are small. The most abundant
protein, `JL09_g4378`, is about **0.0176**. As a whole-file check, every mean in the file sums to
**1.027** — close to 1, as mass fractions should be.

**Dubinkina, log fold change** at pH 1.5 against the pH 5.5 control:

| Gene | Expected | Control TPM |
|---|---|---|
| `JL09_g3094` | about **−6.7**, the strongest drop | 2326 |
| `JL09_g1505` | about **+4.1**, the strongest rise | 0.61 |

Worth a look while there: the condition identifiers run to about 70 characters, and whether they
read acceptably as column headings is one of the open questions for the researchers.

## If it works

Record it in `STATUS.md` — sections 1a-ter and 1a-quater list these as built but not test-loaded.
The remaining blocker for Dubinkina's acid conditions is the naming decision, not the files.
