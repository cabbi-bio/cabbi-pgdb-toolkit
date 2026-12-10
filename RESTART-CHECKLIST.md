# Bringing SD108 live: what to do before and during the web-server restart

The SD108 database is built and saved on the server, but the public site does not show it. The web
server reads its list of databases when it starts, so a database created after the last restart is
invisible until the next one.

Two things should happen *before* that restart, in this order. Doing them first means one restart
brings everything live instead of needing a second.

**`IFO0880Cyc` is live on this same web server right now.** A restart takes it down briefly, and a
botched restart takes it down for longer. That is the main risk here, not SD108.

---

## Step 1 — Clear the trial databases out of the way

A restart publishes **everything** sitting in the PGDB folder. Two leftovers from the 9 Dec work
should not go live: a trial build and a half-made database. Either would appear on the public site
next to the real ones, with no sign that it is not meant to be there.

List what is actually there before moving anything:

```bash
ls -d /opt/pathway-data/ptools-local/pgdbs/user/*/
```

Expect `ifo0880cyc` and `sd108cyc` to stay. Anything matching `*trial*` or `*halfmade*` should be
moved out of that folder — move it somewhere outside `pgdbs/`, do not delete it yet, in case a
check later needs it.

If the listing shows only the two real databases, this step is already done.

---

## Step 2 — Apply the SD108 name fixes

`out/sd108_name_fixes_2026-12-09.lisp` holds 259 edits across 127 genes: 127 name changes and 132
synonyms. Of those, **86 reset a gene's name back to its locus tag** — these are the contested
cases where two different names had been matched to one gene, and dropping the name is deliberate
rather than a loss. The batch was mock-tested and has not been applied.

Copy the file to the server, then back up the database before changing it:

```bash
tar -czf ~/sd108cyc-before-name-fixes.tgz -C /opt/pathway-data/ptools-local/pgdbs/user sd108cyc/29.5
```

Start Pathway Tools without the interface:

```bash
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 && pathway-tools -lisp
```

At the Lisp prompt, one line at a time. The first call is a **dry run and changes nothing**:

```lisp
(load "~/sd108_name_fixes_2026-12-09.lisp")
(cabbi-edits)
(cabbi-show "JL09_g20")
```

**Stop here if** the output reports any genes not found or ambiguous, or says Error. `:exit` leaves
without saving anything. Gene lookup goes through an index over frame name, accession and synonyms,
so the mixed-case `JL09_g20` in the file resolves against the upper-case `JL09_G20` in the
database — if lookups are failing, something else is wrong.

If the dry run looks right, apply and save:

```lisp
(cabbi-edits :apply t)
(cabbi-show "JL09_g20")
(with-organism (:org-id 'SD108) (save-kb))
:exit
```

**Nothing is written to disk until `save-kb` returns.** If the session ends before that, the edits
are gone and nothing is damaged.

Afterwards the database should hold about **1,697 named genes**, down from 1,783, with no
duplicates — fewer, because the contested names were dropped rather than guessed at.

---

## Step 3 — Restart the web server

**How this server runs its web process is not recorded here.** IT did the 9 Dec restart and left no
note of the command. Find out how it is actually started before stopping anything:

```bash
systemctl list-units --type=service | grep -i -E 'ptools|pathway'
```

If nothing matches, it is running some other way — look for the process itself:

```bash
ps -ef | grep -i -E 'pathway-tools|ptools' | grep -v grep
```

Restart it by whatever mechanism that reveals. Do not kill the process outright if a service
manager owns it; that is how a short restart turns into a long outage.

---

## Step 4 — Check both databases

Look for SD108 on the public site. **It is listed as *Pichia kudriavzevii*, not *Issatchenkia
orientalis*** — PathoLogic resolved the organism that way during the build. Searching the list for
"Issatchenkia" will find nothing, which looks like failure and is not.

What it should show:

| | Expected |
|---|---|
| Genes | 7,107 |
| Pathways | 333 |
| Replicons | 2,324 |
| Enzymatic reactions | 2,724 |
| Named genes | about 1,697 after step 2 |

Spot-check one gene page: `JL09_G20` should be named **ARO10**, carrying **PDC6** as a synonym.

Two things that are expected and not faults:

- Around 3,378 genes read "hypothetical protein". NCBI's SD108 annotation is empty, so every name
  we have came from sequence matching against *S. cerevisiae*.
- No experimental data is attached, so pathway pages paint no measurements. The Dubinkina and Shen
  files are a separate job.

Anything that lists or navigates by replicon will be slow, because there are 2,324 of them. That
already made the desktop interface unusable during the build.

**Then check `IFO0880Cyc` still works** — it was live before the restart and should still be. That
is the one thing worth confirming before walking away.

---

## If it goes wrong

The name fixes can be undone from the backup made in step 2, followed by another restart:

```bash
tar -xzf ~/sd108cyc-before-name-fixes.tgz -C /opt/pathway-data/ptools-local/pgdbs/user
```

If SD108 does not appear at all but IFO0880 still works, the restart succeeded and the problem is
with the database rather than the server — check it is in `pgdbs/user/` and that its `default-version`
file points at `29.5`.
