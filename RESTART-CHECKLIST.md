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

**Sudo is partial on this server.** Stopping and starting the service works; much else does not, so a
`sudo mv` under `/opt/pathway-data/` may be refused. If it is, the moves need IT — the restart itself
does not.

A restart publishes **everything** sitting in the PGDB folder. Two leftovers from the 9 Dec work
should not go live: a trial build and a half-made database. Either would appear on the public site
next to the real ones, with no sign that it is not meant to be there.

List what is actually there before moving anything:

```bash
ls -d /opt/pathway-data/ptools-local/pgdbs/user/*/
```

Expect `ifo0880cyc` and `sd108cyc` to stay. `sd108cyc-prenames-2026-12-09` is the pre-name-fix
backup — move it out too, but keep it until SD108 is verified live on the site, because it is the
only route back. Anything matching `*trial*` or `*halfmade*` should also be
moved out of that folder — move it somewhere outside `pgdbs/`, do not delete it yet, in case a
check later needs it.

If the listing shows only the two real databases, this step is already done.

---

## Step 2 — Confirm the name fixes are in (they are)

**This was already done on 9 Dec and needs no action.** It is here so the check is on record.

`out/sd108_name_fixes_2026-12-09.lisp` holds 259 edits across 127 genes: 127 name changes and 132
synonyms. Of those, 86 reset a gene's name back to its locus tag — the contested cases where two
different names had been matched to one gene, so dropping the name is deliberate rather than a loss.
That is why the named-gene count falls, from 1,783 to about 1,697.

Two independent things confirm it ran and saved:

- The run reported **NAME-CHANGED 127, SYNONYM-ADDED 51, SYNONYM-ALREADY 81, 0 not found**, and
  51 + 81 = 132. Those are this batch's exact counts.
- The live database differs from the pre-edit copy `sd108cyc-prenames-2026-12-09` **only** in
  `29.5/kb/sd108base.ocelot` and its rotation backup. Every other file in the two trees is
  identical, which is the fingerprint of a Lisp batch followed by `save-kb`.

To re-check at any time, the dry run is read-only and changes nothing:

```lisp
(load "~/sd108_name_fixes_2026-12-09.lisp")
(cabbi-edits)
:exit
```

Run on 10 Dec, it reported **NAME-ALREADY 127, SYNONYM-ALREADY 132, 0 not found or ambiguous** —
every edit already in place, nothing to do. If it ever reports NAME-CHANGED 127 instead, the save
did not take and the batch needs applying; see the rollback section for the backup.

Worth noting from that run: all 127 genes were found by their **mixed-case** locus tags against
upper-case frame IDs, so those spellings are retrievable in the knowledge base. That is a good
sign for loading the omics files, which are keyed the same way, though not proof — the Omics
Viewer does its own lookup, and whether it consults synonyms is what the test load settles.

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

The name fixes can be undone by restoring the pre-edit copy over the live database, followed by
another restart. Stop Pathway Tools first, and work from wherever the copy was archived to:

```bash
sudo cp -a /opt/pathway-data/pgdb-archive/sd108cyc-prenames-2026-12-09/29.5/kb/sd108base.ocelot /opt/pathway-data/ptools-local/pgdbs/user/sd108cyc/29.5/kb/sd108base.ocelot
```

If SD108 does not appear at all but IFO0880 still works, the restart succeeded and the problem is
with the database rather than the server — check it is in `pgdbs/user/` and that its `default-version`
file points at `29.5`.
