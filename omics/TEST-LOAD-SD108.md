# Test-loading the Dubinkina files into SD108Cyc

Three files were built from Dubinkina 2024 and have never been loaded. This is the check that they
work. Navigation in the Omics Viewer is the same path used for the IFO0880 files; what follows is
the SD108-specific part — what to load, in what order, and what to look at.

## Before starting

**SD108Cyc has to be visible in the web server.** That is the restart still outstanding. Until it
is done, there is nothing to load the files into.

## What is being tested

One thing, really: **do the gene identifiers resolve?**

The files are keyed on mixed-case `JL09_g1`. PathoLogic upper-cases gene frame IDs when it builds,
so the database holds `JL09_G1`, keeping the mixed-case spelling as a synonym. The expectation is
that the viewer matches on the synonym. That expectation has not been tested.

**This can fail quietly.** If the identifiers do not match, the viewer loads the file without
complaint and paints nothing, or paints almost nothing. A blank or near-blank map is the symptom —
not an error message. So check the match count if the viewer reports one, and treat an empty map as
a matching failure rather than a biological result.

**If it fails,** regenerate with upper-case identifiers and load again:

```
python3 scripts/dubinkina_omics.py build --upper
```

That is the whole fix. Re-run without the flag to go back.

## Load in this order

| Order | File | Load as |
|---|---|---|
| 1 | `io_dubinkina2024_rnaseq_log2fc_vs_ph5.5.tsv` | relative / log ratios |
| 2 | `io_dubinkina2024_rnaseq_tpm_means.tsv` | absolute |
| — | `io_dubinkina2024_rnaseq_tpm_acids_PROVISIONAL.tsv` | **do not load yet** |

Start with the log fold-change file: centred on zero, so a working map shows a spread of colour
both ways, which makes a failure obvious at a glance.

The third file is held back deliberately. Its column headings are placeholders, because the naming
scheme cannot yet record a dose — two acid concentrations would produce the same name. Loading it
would put provisional labels in front of people as though they were settled.

## Spot-checks

Each file has 4,220 genes and the columns are the five pH conditions.

In the log fold-change file, at pH 1.5 against the pH 5.5 control:

| Gene | Expected | Control TPM |
|---|---|---|
| `JL09_g3094` | about **−6.7**, the strongest drop | 2326 |
| `JL09_g1505` | about **+4.1**, the strongest rise | 0.61 |

If the viewer shows those two genes moving hard in opposite directions, the file is being read
correctly and matched to the right genes.

Worth a look while there: the identifiers run to about 70 characters, and whether they are readable
as column headings is one of the open questions for the researchers.

## If it works

Say so in `STATUS.md` — section 1a-ter currently records these as built but not test-loaded. The
remaining blocker for the acid conditions is the naming decision, not the files.
