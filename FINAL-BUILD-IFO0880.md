# Final build: replacing the live IFO0880 database

*Written 9 Dec 2026. Package: `out/ifo0880_final_pathologic_input_2026-12-09.tar.gz`
(md5 `b23f2a51245e1961affe90a2545e414a`).*

This replaces the live *R. toruloides* database (`IFO0880`, built 2023, 1 pathway, `scaffold_4`
missing) with a fresh build from the package. The organism ID stays `IFO0880`, so the public
URLs keep working.

## What's in the package (vs the trial that passed on 9 Dec)

Same genes, coordinates, exons, names and SGD links as the `RTIFO0880` trial, plus:
- **UniProt links on 6,522 genes.** Each goes to the matching protein in UniProt's IFO0880 reference
  proteome (UP000199069, a separate UC Berkeley assembly of the same strain). Each gene's comment
  gives the percent identity.
- **EC fixes from the Trial Parse warnings** (87 changes; list in `out/ifo0880_ec_changes.tsv`):
  pre-2018 numbers updated (e.g. ATP synthase 3.6.3.14 → 7.1.2.2). Ambiguous ones resolved:
  phosphoglycerate mutase → 5.4.2.11, peroxiredoxins → 1.11.1.24, FMS1 → 1.5.3.17. Dropped:
  `1.1.1.n12` (2 genes) and the histone methyltransferase EC 2.1.1.43 (7 genes; it has no single successor).
- Organism ID `IFO0880`.

Checked offline: 8,490 unique IDs, format clean, proteins identical to the trial's.

## Steps (all on the server)

**Close Pathway Tools first.** Every step below is reversible until step 6.

1. **Copy up and unpack** (on your Mac, then on the server):
   ```
   scp ~/CODE/BIOCYC/cabbi_biocyc/out/ifo0880_final_pathologic_input_2026-12-09.tar.gz jesspb@biocyc.igb.illinois.edu:~
   ```
   ```
   cd ~ && tar xzf ifo0880_final_pathologic_input_2026-12-09.tar.gz
   ```
   This creates `~/ifo0880/`.

2. **Back up the live database** as a tarball in your home folder:
   ```
   tar czf ~/ifo0880cyc-live-backup-2026-12-09.tar.gz -C /opt/pathway-data/ptools-local/pgdbs/registry ifo0880cyc
   ```

3. **Move the live database aside**, so a new one can take its ID:
   ```
   mv /opt/pathway-data/ptools-local/pgdbs/registry/ifo0880cyc ~/ifo0880cyc-live-2026-12-09
   ```
   The public site keeps serving the old copy from memory until the web server is restarted.

4. **Make BLAST visible** and start Pathway Tools from the same terminal:
   ```
   which blastp
   ```
   It should print `~/software/ncbi-blast-2.17.0+/bin/blastp`.

5. **Create the organism in PathoLogic**, as for the trial:
   - Organism ID **`IFO0880`**, version **29.5**
   - taxonomic class **5286**, Create taxon **no**
   - Genome Source `JGI Rhoto_IFO0880_4`
   - codon tables 1 / 4
   - Replicon Editor: **No**

   Then copy in the package files, but not `organism-params.dat`:
   ```
   cp ~/ifo0880/genetic-elements.dat ~/ifo0880/*.pf ~/ifo0880/*.fsa /opt/pathway-data/ptools-local/pgdbs/user/ifo0880cyc/29.5/input/
   ```
   If PathoLogic refuses the ID because it still remembers the old database, stop and send a screenshot.

6. **Trial Parse, then Automated Build.** The BLAST error should not appear this time.
   Accept the defaults for the hole filler. Save the DB when it finishes.

7. **Re-run the five checks**: 30 replicons, 8,490 genes, pathways ≥ 316 (likely more with the hole
   filler), ATH1 with YPR026W, EC 3.2.1.28, 939 aa. **New check:** ATH1 also shows
   **UNIPROT:A0A0K3C670**.

8. **Ask IT to restart the web server.** Then check that
   `https://cabbi-biocyc.igb.illinois.edu/` shows the new IFO0880 (more than 1 pathway).

## Rolling back

If anything goes wrong before step 8, close Pathway Tools and move the new database out:
```
mv /opt/pathway-data/ptools-local/pgdbs/user/ifo0880cyc ~/ifo0880cyc-failed
```
Then put the old one back:
```
mv ~/ifo0880cyc-live-2026-12-09 /opt/pathway-data/ptools-local/pgdbs/registry/ifo0880cyc
```
Then restore the registry metadata, which was renamed on 9 Dec (see below):
```
cd /opt/pathway-data/ptools-local/pgdbs/registry && mv PGDB-METADATA.ocelot.stale-2026-12-09 PGDB-METADATA.ocelot && mv PGDB-METADATA.ocelot~.stale-2026-12-09 PGDB-METADATA.ocelot~
```
The tarball from step 2 is a second copy.

## What happened on 9 Dec (first attempt)

Creating `IFO0880` triggered "An organism with ID IFO0880 already exists in …/registry/", because
`registry/PGDB-METADATA.ocelot` still listed the old database. "Overwrite" then made the new
database's folders in `user/`, but tried to save its KB to the old `registry/` path, and hung.
The fix: kill Pathway Tools, rename both registry metadata files to `*.stale-2026-12-09`, move the
half-made `user/ifo0880cyc` to `~/ifo0880cyc-halfmade-2026-12-09`, and redo step 5.
Nothing from the live database was lost.

## Final build notes (9 Dec)

- Core build done and saved: 8,490 genes, 30 replicons, 316 pathways, 1,714 enzymatic and 9
  transport reactions (trial had 62; the difference is likely the trial's auto-converted old EC
  numbers matching several ATP-synthase/complex variants each. ATP1 correctly has 7.1.2.2).
  ATH1 passes all checks, including UniProt:A0A0K3C670.
- **Pathway Hole Filler fails** (both in the Automated Build and from Refine → Fully-Automatic) right after
  "Sequence retrieval completed": `"US-ASCII" does not name an external-format`
  (NO-EXTERNAL-FORMAT-ERROR). It is not the locale (en_US.UTF-8 set) and not BLAST (2.17.0 on PATH).
  This looks like a Pathway Tools 29.5 bug. Reported to (or to report to) ptools-support@ai.sri.com.
  Re-run the hole filler once SRI patches it.
- **Transport Inference Parser:** 85 proposals left unreviewed. Many use `periplasm` (no such compartment
  in yeast) or misparsed substrates ("N", "Er"); CTP1 is mitochondrial, not plasma membrane. They need a
  researcher review table before anything is accepted.

## After the swap (Claude's next work)

- Reload the ~38 curation items that only existed in the old database (from `out/rt_db_vs_model.tsv`).
- Cited notes on the TAL target genes (Cao 2022) and Jagtap Key Genes.
- Both Maranas models (iRhtoC / iRhtoN) shown on the organism page, labelled by condition.
- Delete the trial `RTIFO0880` copy once you no longer need it for comparison.
