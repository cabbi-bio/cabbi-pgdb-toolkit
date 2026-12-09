#!/usr/bin/env python3
"""Export the current state of every gene record in a PGDB, as a TSV.

Reads the SQLite database produced by ptools_dump_to_sqlite.py. This is the
"what is in the database today" side of any gene-annotation comparison: the
frame id, its common name, its synonyms and its cross-references.

Cross-references (DBLINKS) are not an indexed slot in the Ocelot store, so they
live only inside the binary frame blob. We report whether a frame has any, and
leave decoding to the caller -- for the CABBI yeasts the answer is "none", so
nothing is lost.

Usage:
    python3 pgdb_gene_table.py pgdb.sqlite --kb ISORI2BASE -o out/isori2_genes.tsv
"""
import argparse, sqlite3, sys

GENE_TYPES = ("Unclassified-Genes", "ORFs", "Truncated-Genes", "Genes",
              "Pseudo-Genes", "Phantom-Genes")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sqlite")
    ap.add_argument("--kb", required=True, help="kbname, e.g. ISORI2BASE")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    con = sqlite3.connect(args.sqlite)
    con.row_factory = sqlite3.Row
    row = con.execute("select kbid from kbs where kbname=?", (args.kb,)).fetchone()
    if not row:
        sys.exit("No such KB. Available: %s" %
                 ", ".join(r[0] for r in con.execute("select kbname from kbs")))
    kb = row[0]

    marks = ",".join("?" * len(GENE_TYPES))
    genes = [r[0] for r in con.execute(
        "select distinct instance from instance_types where kb=? and type in (%s)" % marks,
        (kb,) + GENE_TYPES)]

    names, syns = {}, {}
    for t, store in (("COMMON-NAME", names), ("SYNONYMS", syns)):
        for r in con.execute(
                "select instance, slotvalue from char_slot_values "
                "where kb=? and slotname=? order by instance, sequence", (kb, t)):
            store.setdefault(r[0], []).append(r[1])

    has_db = {r[0] for r in con.execute(
        "select frame from frames where kb=? and definition like '%DBLINKS%'", (kb,))}

    n_named = n_syn = n_links = 0
    with open(args.out, "w") as fh:
        fh.write("frame_id\tcommon_name\tsynonyms\thas_dblinks\n")
        for g in sorted(genes):
            cn = (names.get(g) or [""])[0]
            sy = "|".join(syns.get(g, []))
            hd = "yes" if g in has_db else "no"
            n_named += bool(cn); n_syn += bool(sy); n_links += (hd == "yes")
            fh.write("%s\t%s\t%s\t%s\n" % (g, cn, sy, hd))

    print("%s -> %s" % (args.kb, args.out))
    print("  gene frames       : %d" % len(genes))
    print("  with common name  : %d" % n_named)
    print("  with synonyms     : %d" % n_syn)
    print("  with any DBLINKS  : %d" % n_links)


if __name__ == "__main__":
    main()
