#!/usr/bin/env python3
"""Validate the engineered-strain manifest and report what is still missing.

Two hand-maintained registry files, the same pattern as registry/conditions.tsv:

  registry/strains.tsv       one row per engineered strain
  registry/strain_edits.tsv  one row per genetic edit, pointing at a strain

Scope settled with the researchers on 2026-12-09: a separate PGDB per strain, every engineered CABBI
strain, full detail, maintained in-house. That load is only bearable if adding a strain is one row
here and a few edit rows, never hand curation in Pathway Tools -- so this file is the input and the
generator (still to be written) is the only thing that touches a database.

Run from cabbi_biocyc/:  python3 scripts/strains.py
Exit status is non-zero if anything is actually wrong, as opposed to merely unfinished.
"""
import csv, glob, os, re, sys

STRAINS, EDITS = "registry/strains.tsv", "registry/strain_edits.tsv"

EDIT_TYPES = {
    "knockout",               # gene disrupted or deleted
    "knockdown",              # expression reduced, gene still present
    "overexpression",         # native gene, extra copies or stronger promoter
    "promoter_swap",          # native gene, promoter replaced
    "heterologous_insertion", # gene from another organism added
    "cassette",               # a construct that is not itself a gene edit (gRNA, marker)
    "marker_removal",
}
STRAIN_STATUS = {"published", "in-house", "proposed", "placeholder"}
EDIT_STATUS = {"confirmed", "inferred", "unknown"}
# Fields a buildable strain edit should carry, by edit type. "Full detail" per the scope decision.
WANTED = {
    "knockout": ["target_gene_id", "method"],
    "knockdown": ["target_gene_id", "method"],
    "overexpression": ["target_gene_id", "promoter", "copy_number", "integration_site"],
    "promoter_swap": ["target_gene_id", "promoter"],
    "heterologous_insertion": ["inserted_gene_name", "inserted_source_organism",
                               "inserted_sequence_id", "promoter", "terminator",
                               "copy_number", "integration_site", "selection_marker"],
    "cassette": ["promoter"],
    "marker_removal": ["selection_marker"],
}


def pgdb_gene_ids():
    ids = set()
    for f in glob.glob("build/ifo0880/*.pf"):
        ids |= {l.split("\t")[1].strip() for l in open(f) if l.startswith("ID\t")}
    return ids


def site_names():
    p = "out/rt_integration_sites.tsv"
    if not os.path.exists(p):
        return set()
    return {r["site_name"] for r in csv.DictReader(open(p), delimiter="\t") if r.get("site_name")}


def main():
    for p in (STRAINS, EDITS):
        if not os.path.exists(p):
            sys.exit("%s not found." % p)
    strains = list(csv.DictReader(open(STRAINS), delimiter="\t"))
    edits = list(csv.DictReader(open(EDITS), delimiter="\t"))
    genes, sites = pgdb_gene_ids(), site_names()
    errors, todo = [], []

    ids = set()
    for s in strains:
        sid = s["strain_id"]
        if sid in ids:
            errors.append("duplicate strain_id %s" % sid)
        ids.add(sid)
        if not re.fullmatch(r"[a-z0-9]+-[a-z0-9]+_[A-Za-z0-9_-]+", sid):
            errors.append("strain_id %r does not match <org>-<parent>_<label>" % sid)
        if s["status"] not in STRAIN_STATUS:
            errors.append("%s: status %r not one of %s" % (sid, s["status"], sorted(STRAIN_STATUS)))
        if s["status"] != "placeholder" and not s["pgdb_id"]:
            errors.append("%s: no pgdb_id, so nothing can be generated" % sid)

    for i, e in enumerate(edits, 2):
        sid, et = e["strain_id"], e["edit_type"]
        where = "%s line %d" % (EDITS, i)
        if sid not in ids:
            errors.append("%s: strain_id %r is not in %s" % (where, sid, STRAINS))
        if et not in EDIT_TYPES:
            errors.append("%s: edit_type %r not one of %s" % (where, et, sorted(EDIT_TYPES)))
            continue
        if e["status"] not in EDIT_STATUS:
            errors.append("%s: status %r not one of %s" % (where, e["status"], sorted(EDIT_STATUS)))
        gid = e["target_gene_id"].strip()
        if gid and genes and gid not in genes:
            errors.append("%s: target_gene_id %r is not a gene in the IFO0880 build" % (where, gid))
        site = e["integration_site"].strip()
        if site and sites and site not in sites:
            errors.append("%s: integration_site %r is not in out/rt_integration_sites.tsv"
                          % (where, site))
        missing = [f for f in WANTED.get(et, []) if not e.get(f, "").strip()]
        if missing:
            todo.append((sid, e["edit_order"], et,
                         e["target_gene_name"] or e["inserted_gene_name"], missing))

    print("%s  %d strains (%d placeholder)"
          % (STRAINS, len(strains), sum(1 for s in strains if s["status"] == "placeholder")))
    print("%s  %d edits" % (EDITS, len(edits)))
    for st in sorted(EDIT_STATUS):
        n = sum(1 for e in edits if e["status"] == st)
        if n:
            print("    status %-10s %d" % (st, n))

    if todo:
        print("\nIncomplete edits (%d) -- fields still to fill in:" % len(todo))
        for sid, order, et, name, missing in todo[:40]:
            print("  %-4s %-22s %-14s %s" % (order, name or "-", et, ", ".join(missing)))
        if len(todo) > 40:
            print("  ... and %d more" % (len(todo) - 40))

    buildable = [s for s in strains if s["status"] != "placeholder"]
    print("\nStrains ready to generate a PGDB: %d" % len(buildable))
    if not buildable:
        print("  None yet. Every strain is a placeholder: the genotypes are not recorded anywhere,")
        print("  so the first real step is saying which strain carries which of the edits above.")

    if errors:
        print("\nERRORS (%d):" % len(errors))
        for e in errors:
            print("  " + e)
        sys.exit(1)
    print("\nNo errors. (Unfinished is not an error; see the incomplete list above.)")


if __name__ == "__main__":
    main()
