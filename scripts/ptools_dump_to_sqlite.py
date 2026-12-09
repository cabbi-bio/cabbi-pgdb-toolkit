#!/usr/bin/env python3
"""Load a Pathway Tools MySQL (Ocelot) dump into SQLite so it can be queried.

Pathway Tools stores MySQL-backed PGDBs as a generic frame store. The dump is a
mysqldump of that store. This script streams the dump and loads the tables we
care about into SQLite, so the PGDB can be queried offline with no MySQL server
and no Pathway Tools licence.

Only reads. Never writes back to the dump.

Deliberately skips the account tables (`users`, `editors`, `profiles`,
`preferences`): they hold web-account rows and are not PGDB content.

Usage:
    python3 ptools_dump_to_sqlite.py dump.sql -o pgdb.sqlite
"""

import argparse
import os
import re
import sqlite3
import sys

# PGDB content tables. `frames.definition` is an Ocelot binary blob; the
# *_slot_values tables are the readable denormalised index of it.
WANTED = {
    "kbs":                 ["kbid", "kbname", "kbdata", "lock_session", "lock_time", "lock_user"],
    "frames":              ["kb", "frame", "type", "definition", "numparents", "tid"],
    "char_slot_values":    ["kb", "instance", "slotname", "slotvalue", "sequence"],
    "large_slot_values":   ["kb", "instance", "slotname", "slotvalue", "sequence"],
    "numeric_slot_values": ["kb", "instance", "slotname", "slotvalue", "sequence"],
    "instance_types":      None,   # columns discovered from the CREATE TABLE
    "class_supers":        None,
    "indexed_slots":       None,
    "deleted_frames":      None,
}
SKIP = {"users", "editors", "editor_orgids", "profiles", "preferences",
        "logtable", "txntable", "settings", "tips"}

UNESCAPE = {"0": "\0", "b": "\b", "n": "\n", "r": "\r", "t": "\t",
            "Z": "\x1a", "\\": "\\", "'": "'", '"': '"', "%": "\\%", "_": "\\_"}


def parse_tuples(body):
    """Yield one list of Python values per (...) tuple in a mysqldump VALUES body.

    Handles MySQL string escapes and NULL. Written as an explicit scanner
    because the blobs in `frames.definition` contain arbitrary bytes, commas
    and parentheses, so splitting on punctuation does not work.
    """
    i, n = 0, len(body)
    while i < n:
        while i < n and body[i] != "(":
            i += 1
        if i >= n:
            return
        i += 1
        row, field, in_str = [], [], False
        while i < n:
            c = body[i]
            if in_str:
                if c == "\\" and i + 1 < n:
                    field.append(UNESCAPE.get(body[i + 1], body[i + 1]))
                    i += 2
                    continue
                if c == "'":
                    # doubled '' inside a string is a literal quote
                    if i + 1 < n and body[i + 1] == "'":
                        field.append("'")
                        i += 2
                        continue
                    in_str = False
                    i += 1
                    continue
                field.append(c)
                i += 1
                continue
            if c == "'":
                in_str = True
                i += 1
                continue
            if c == ",":
                row.append("".join(field))
                field = []
                i += 1
                continue
            if c == ")":
                row.append("".join(field))
                i += 1
                yield row
                break
            field.append(c)
            i += 1


def norm(values, ncols):
    out = []
    for v in values:
        s = v.strip()
        out.append(None if s == "NULL" else v)
    # mysqldump always emits every column, but guard anyway
    if len(out) < ncols:
        out += [None] * (ncols - len(out))
    return out[:ncols]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("-o", "--out", default="pgdb.sqlite")
    args = ap.parse_args()

    if os.path.exists(args.out):
        os.remove(args.out)
    con = sqlite3.connect(args.out)
    con.execute("PRAGMA journal_mode=OFF")
    con.execute("PRAGMA synchronous=OFF")

    # Pass 1: column names from the CREATE TABLE statements.
    cols = {}
    cur_tbl = None
    # latin-1 round-trips every byte, which the Ocelot blobs require.
    with open(args.dump, encoding="latin-1") as fh:
        for line in fh:
            m = re.match(r"CREATE TABLE (?:IF NOT EXISTS )?`([a-z_]+)`", line)
            if m:
                cur_tbl = m.group(1)
                cols[cur_tbl] = []
                continue
            if cur_tbl:
                m = re.match(r"\s+`([A-Za-z0-9_]+)`\s", line)
                if m:
                    cols[cur_tbl].append(m.group(1))
                elif line.startswith(")"):
                    cur_tbl = None

    targets = {t: cols.get(t, []) for t in WANTED if cols.get(t)}
    for t, c in targets.items():
        con.execute("CREATE TABLE %s (%s)" % (t, ",".join('"%s"' % x for x in c)))

    counts = {t: 0 for t in targets}
    with open(args.dump, encoding="latin-1") as fh:
        for line in fh:
            if not line.startswith("INSERT INTO `"):
                continue
            tbl = line[13:line.index("`", 13)]
            if tbl in SKIP or tbl not in targets:
                continue
            body = line[line.index(" VALUES ") + 8:]
            ncols = len(targets[tbl])
            sql = "INSERT INTO %s VALUES (%s)" % (tbl, ",".join("?" * ncols))
            batch = [norm(r, ncols) for r in parse_tuples(body)]
            con.executemany(sql, batch)
            counts[tbl] += len(batch)

    con.execute("CREATE INDEX ix_csv ON char_slot_values (kb, instance, slotname)")
    con.execute("CREATE INDEX ix_lsv ON large_slot_values (kb, instance, slotname)")
    con.execute("CREATE INDEX ix_fr  ON frames (kb, frame)")
    con.commit()

    print("wrote %s" % args.out)
    for t in sorted(counts):
        print("  %-22s %8d rows" % (t, counts[t]))
    con.close()


if __name__ == "__main__":
    main()
