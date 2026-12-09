# New PGDB: *Issatchenkia orientalis* SD108

Built 9 Dec 2026 by `scripts/build_sd108_input.py`. This is a **new** database, so nothing existing is
at risk; the old `ISORI2` PGDB is untouched.

- Package: `out/sd108_pathologic_batch_2026-12-09.tar.gz` (5.0 MB, md5 `0d1c2a736323fd12319fd486f2df4aec`)
- Contents: 2,324 `.pf` + 2,324 `.fsa` files, `genetic-elements.dat` and `organism-params.dat`,
  33 MB unpacked, all inside a folder named `sd108`.

**This builds from the command line, not the PathoLogic GUI.** With 2,324 replicons the wizard is
unusable — its dialogs run off the bottom of the screen — and PathoLogic has a batch mode that does
the same job without it. `organism-params.dat` carries the answers the wizard would have asked for,
so there are no dialogs at all. Scaffold file names use `_1` rather than `.1`
(`JQFK01000001_1.pf`), because some tooling splits a file name at its first dot.

## Where the annotation came from, and why

The genome is NCBI **GCA_000764455.1** (ASM76445v1), the only SD108 assembly: a 2014 draft in 2,482
scaffolds, 2,324 of which carry genes. Two awkward facts shaped this build:

- **NCBI's own annotation is empty of function.** All 7,107 genes are labelled "hypothetical protein"
  and nothing else.
- **The existing ISORI2 database has nothing to transfer.** All 4,894 of its genes are named
  `jgi.p|Isori2|NNNNN` with no database links. The earlier plan to carry ISORI2 annotations across
  cannot work, and the reciprocal-best-hit pairing done for that purpose is not used here.
- **SD108's UniProt proteome (UP000029867) has been withdrawn** from UniProtKB and returns no entries,
  which also explains the deleted accessions seen earlier.

So function comes from three sources, and every gene's comment says which one it used:

| Source | What it gives | Genes |
|---|---|---|
| **iIsor850** metabolic model (Suthers et al., `github.com/maranasgroup/iIsor_memote`), keyed directly on SD108 locus tags | names, reaction names, EC | 850 named, 847 with function |
| **UniProt UP000249293**, the *P. kudriavzevii* reference proteome (a **different strain**), reciprocal best hit | protein names, EC | 2,763 functions, 22 names |
| **UniProt UP000002311**, *S. cerevisiae* S288C, reciprocal best hit | budding-yeast gene names, SGD links, EC | 932 names, 1,494 SGD links |

Totals: **7,107 genes**, 3,729 with a real function (3,378 stay "hypothetical protein"), 1,119 with at
least one EC number (1,304 EC lines), 1,494 SGD links, 1,804 named beyond their locus tag.

Only confident pairs are used for names and links: at least 40% identity and at least 60% coverage of
both proteins. Each gene comment states the identity and says plainly that anything from an orthologue
is inferred from sequence similarity, not measured in SD108.

EC numbers get the same 2018-onward renumbering fixes as IFO0880 (`EC_UPDATES`, shared with
`build_pathologic_input.py`); 82 changes are listed in `out/sd108_ec_changes.tsv`.

## Checks that passed

- `scripts/validate_pf.py build/sd108`: 7,107 records, 7,107 unique IDs, **no problems**.
- `scripts/check_sd108_translation.py`: **7,044 of 7,107 genes translate exactly** to NCBI's protein
  sequences from our coordinates. The other 63 are genes marked `partial` that run off a contig edge;
  each differs from NCBI by one residue at the end. That is expected in a fragmented draft assembly.
- 422 partial genes needed a reading-frame offset (the GFF `phase`) applied to their first coding
  segment. Without it they translated in the wrong frame; with it they match.

## Building it on the server (you)

**Expect hours, not minutes.** IFO0880 had 30 replicons; this one has **2,324**.

1. **Copy the package over** from your Mac, with the secure-copy command for
   `out/sd108_pathologic_batch_2026-12-09.tar.gz` into your home directory on
   `cabbi-biocyc.igb.illinois.edu`.

2. **Unpack it** (it brings its own `sd108` folder):
   ```bash
   tar -xzf ~/sd108_pathologic_batch_2026-12-09.tar.gz -C ~/
   ```
   ```bash
   ls ~/sd108 | wc -l
   ```
   That should print **4650**.

3. **Run the build inside `screen`,** so it survives logging out. (This host has `screen` at
   `/usr/bin/screen`; there is no tmux.) `nohup ... &` is not enough on its own: systemd's
   `KillUserProcesses` ends stray user processes at logout on many hosts, and if the session had X
   forwarding the build inherits a `DISPLAY` that dies with it, which can abort Lisp hours in.
   `screen` avoids both, and lets you reattach to watch.

   ```bash
   screen -S sd108
   ```
   Then, inside screen — note `unset DISPLAY`, so nothing in the build can reach for X:
   ```bash
   cd ~ && unset DISPLAY && export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 && pathway-tools -no-web-cel-overview -no-cel-overview -no-patch-download -disable-metadata-saving -patho ~/sd108 -complex-inference 2>&1 | tee ~/sd108_build.log
   ```
   Detach with **Ctrl-A** then **D**; the build keeps running and you can log out. Reattach any time
   with `screen -r sd108`. Because of the `tee`, you can also just grep the log from an ordinary
   login without reattaching.
   Why each flag is there:
   - `-patho ~/sd108` — build from that folder, reading `organism-params.dat` and
     `genetic-elements.dat` out of it.
   - `-no-web-cel-overview -no-cel-overview` — skip the cellular overview. It is the slowest step
     and the likeliest to fail on a genome this fragmented; generate it afterwards instead.
   - `-no-patch-download` — do not phone home for patches.
   - `-disable-metadata-saving` — the batch convention.
   - `-complex-inference` — the Protein Complex Inference we ran by hand for IFO0880.
   - **No `-hole-filler`**: that is the step that dies with the `US-ASCII` error on this server.
   - **No `-tip`**: the Transport Inference Parser left 85 unreviewed proposals on IFO0880, so leave
     it until the base build is in.

   These flag names come from the `mpwt` package's source, which drives PathoLogic in batch for
   large collections of genomes.

4. **Watch it:**
   ```bash
   tail -f ~/sd108_build.log
   ```
   ```bash
   grep -inE 'fatal error|aborted|Restart actions|^Error' ~/sd108_build.log ~/sd108/pathologic.log
   ```
   If that grep prints anything, stop and send it to me. PathoLogic writes its own
   `~/sd108/pathologic.log` as it goes.

5. **When it finishes,** confirm the database exists and finished cleanly:
   ```bash
   ls -d /opt/pathway-data/ptools-local/pgdbs/user/sd108cyc/*/
   ```
   ```bash
   tail -5 ~/sd108/pathologic.log
   ```
   See "Setting the version" below for which folder to expect.

## Setting the version to 29.5

The GUI asks for a PGDB version; batch mode does not, and defaults to `1.0`. **Checked on the server
9 Dec, from IFO0880's own `organism.dat`:**

- **There is no version attribute.** That file's generated header lists every attribute PathoLogic
  accepts — `ID`, `STORAGE`, `NAME`, `ABBREV-NAME`, `SUBSPECIES`, `STRAIN`, `PRIVATE?`,
  `DOWNLOAD-TIMESTAMP`, `ALT-SERVER` — and says "Attributes other than these will be ignored." So
  the version cannot be set up front, and adding a `VERSION` line would be silently ignored.
- **The version is just the directory name, plus a `default-version` file.** IFO0880's directory
  holds exactly `29.5` and `default-version`. So renaming after the build is the supported route.

So: build at `1.0`, then rename. Do it **immediately after the build, before step 6**, with Pathway
Tools not running:

```bash
cat /opt/pathway-data/ptools-local/pgdbs/user/ifo0880cyc/default-version
```

That shows the format to mirror (expect `29.5`). Then:

```bash
cd /opt/pathway-data/ptools-local/pgdbs/user/sd108cyc && mv 1.0 29.5 && echo 29.5 > default-version && ls -a && cat default-version
```

Restart Pathway Tools afterwards. SRI's copy-a-PGDB page says a PGDB directory tree can simply be
moved into place and that "When Pathway Tools starts up, it will automatically detect the presence
of the new PGDB", so re-detection after a rename is the normal path. Confirm the database still
opens before going on to the overview.

One caveat worth a check rather than an assumption: the header's attribute list does **not** include
`NCBI-TAXON-ID`, yet our `organism-params.dat` sets it (taxon **4909**), and the `mpwt` package
relies on that key for thousands of builds. `organism-params.dat` is the input file and `organism.dat`
the generated record, so the two key sets are not identical. After the build, confirm the taxonomy
took: the organism should come up as *Pichia kudriavzevii* / *Issatchenkia orientalis*, not as an
unclassified organism. If the taxonomy is missing, the fix is a Lisp edit, not a rebuild.

6. **Generate the overview** from the Lisp console, which works even though the GUI does not:
   ```bash
   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 && pathway-tools -lisp
   ```
   then
   ```lisp
   (select-organism :org-id 'SD108)
   (update-overview)
   (save-kb)
   ```

7. **Checks to send me:** the gene count (should be **7,107**), the pathway count, and the gene page
   for **FAS1** (locus tag `JL09_g50`), which should show its name from the model.

## Built on the server, 9 Dec 2026

Batch build finished 16:03:54, 32,445 frames saved, PGDB renamed to `29.5` (147 MB). Verified in Lisp:

| | SD108 | IFO0880, for scale |
|---|---|---|
| Genes | **7,107**, exactly as built | 8,490 |
| Replicons | **2,324**, all scaffolds | 30 |
| Pathways | **333** | 316 |
| Enzymatic reactions | 2,724 | 1,714 |
| Proteins | 7,141 | — |
| Compounds | 1,746 | 1,613 |

Organism resolved as **Pichia kudriavzevii**, so taxon 4909 was accepted from
`organism-params.dat` even though that key is absent from `organism.dat`'s documented list.
Named genes: **1,783**, matching the package exactly — no names were lost in the build.
One benign save warning, `Ignoring frame stub "PWY-6510"` (1 frame of 32,445).

Cellular Overview generated 9 Dec after the build, with
`(copy-and-update-overview :org-id 'SD108 :batch-mode? t)` followed by `save-kb`. Two things learned
the hard way: `update-overview` is not the batch entry point, `copy-and-update-overview` is; and it
needs an X display **even in batch mode**, so it cannot run in the `screen` session where `DISPLAY`
was unset for the build. Run it from an X-forwarded login (or under `Xvfb :99`), and keep that
session open, since `screen` cannot protect a job whose X tunnel dies with the connection.

**Gene frame IDs are UPPERCASED.** The `.pf` ID `JL09_g50` becomes frame `JL09_G50`, with the
mixed-case tag kept as a synonym. Any future edit script must upcase before `coercible-to-frame-p`;
this never came up for IFO0880 because its `PID_8639` IDs had no lowercase letters.

## Gene names still to clean up

`out/sd108_name_review.tsv` lists two problems the build exposed, neither blocking:

- **69 names are shared by 151 genes** (ADH6 on three genes, AMD2 on five). Mostly paralogues that
  the iIsor850 model, or a *S. cerevisiae* orthologue, names identically. Two genes with the same
  name are ambiguous on a gene page.
- **46 comma-joined names** carried straight out of the model (`ACC1,HFA1`, `ACO1,ACO2`,
  `ADH6,ADH7`). These are the same artefact fixed for IFO0880, where the rule was to keep genuine
  comma names like `ADE5,7` whole and split the rest.

Fixing these is a `gene_edits.py`-style batch against the live PGDB, not a rebuild.

## Running the gene-name fixes

`out/sd108_name_fixes_2026-12-09.lisp` (259 edits) applies the IFO0880 naming rules to SD108.
Generated by `scripts/sd108_name_fixes.py`; `registry/sd108_name_fixes.tsv` is the reviewable
version, one row per gene with the reason.

What it does: splits the 46 comma-joined names, keeping genuine ones (`ADE5,7`, `ARG5,6`,
`DUR1,2`) whole; and for each of the 70 contested names leaves it on the best-supported gene
— a name from the iIsor850 model outranks one from an orthologue, and between orthologues the
higher identity wins — reverting the other 86 genes to their locus tag with the contested name
kept as a synonym. Afterwards **1,697 genes are named and no two share a name**, and nothing
has become unfindable: ADH6 stays on `JL09_g1841`, while `JL09_g3346` is named for its locus
tag and carries both `ADH6` and `ADH7` as synonyms.

Tested offline against a 7,107-gene mock of the live PGDB (SBCL): the dry run matches the
apply, a second run reports everything already done with 0 genes unfound, and the end state has
0 duplicate names. The mock caught two defects worth knowing about, both fixed: the index now
includes `common-name`, because a demoted gene's locus tag moves out of synonyms and would
otherwise be unreachable next time; and the batch emits one net rename per gene rather than
each intermediate step, which previously renamed five genes twice in a single run.

1. Copy `out/sd108_name_fixes_2026-12-09.lisp` to your home directory on the server.

2. Back up the PGDB first — it is only 147 MB:
   ```bash
   cp -a /opt/pathway-data/ptools-local/pgdbs/user/sd108cyc /opt/pathway-data/ptools-local/pgdbs/user/sd108cyc-prenames-2026-12-09
   ```

3. Start Lisp. No X needed for this, unlike the overview:
   ```bash
   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 && pathway-tools -lisp
   ```

4. In Lisp, one line at a time:
   ```lisp
   (load "/home/a-m/YOUR-NETID/sd108_name_fixes_2026-12-09.lisp")
   ```
   ```lisp
   (cabbi-edits)
   ```
   Expect `NAME-CHANGED: 127`, `SYNONYM-ADDED: 51`, `SYNONYM-ALREADY: 81`, and **0 not found**.
   If the not-found count is anything but 0, stop and send it over. Then:
   ```lisp
   (cabbi-show "JL09_g1841")
   ```
   ```lisp
   (cabbi-edits :apply t)
   ```
   ```lisp
   (with-organism (:org-id 'SD108) (save-kb))
   ```
   ```lisp
   :exit
   ```

5. Then ask IT for the web-server restart, which brings the whole database live at once.

To roll back, stop Pathway Tools and swap the backup from step 2 back into place.

## Known limits, worth telling the researchers

- **Half the genes have no function.** 3,378 of 7,107 remain "hypothetical protein". That is a limit of
  what has been published for this organism, not of the build.
- **Names from *S. cerevisiae* orthologues are inferred,** not measured in SD108. The gene comments say
  so, with the identity for each.
- **The assembly is fragmented** (2,324 scaffolds with genes, contig N50 17 kb), so genes at contig
  edges may be partial. 422 are.
- **A better annotation route exists if the researchers want it:** running an annotation pipeline
  (InterProScan or eggNOG-mapper) over the 7,107 proteins would add function to many of the 3,378
  unknowns. That is a separate job and needs compute.
