#!/usr/bin/env python3
"""Compare a PGDB's gene records against the model they were loaded from.

Inputs:
  --frames  the tab-delimited export from Pathway Tools
            (File Export -> Selected Frames to File, with all genes selected)
  --gff     the JGI GFF3 the PGDB was built from (PGDB input/ directory)
  --model   the COBRA JSON model (iRhtoC.json)

The PGDB stores no JGI protein id on genes that have been given a real common
name, so genes are joined to the genome on (scaffold, left-end, right-end) and
from there to the model by protein id. The join is self-checking: genes still
named `jgi.p|...|NNNN` carry the protein id in the name, so any disagreement
between that and the coordinate join is reported as an error rather than hidden.

Usage:
    python3 compare_db_to_model.py --frames frames-all-genes.txt --gff x.gff3 \
        --model iRhtoC.json -o out/rt_db_vs_model.tsv
"""
import argparse, csv, json, re, sys, collections

PSEUDO = {"SPONT", "UNKNOWN", "TRUE"}
MULTI = "$"


def read_frames(path):
    rows, header = [], None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(";;"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))
            rows.append(dict(zip(header, parts)))
    return rows


def sgd_from_dblinks(val):
    """DBLINKS look like: (SGD "YGL047W" NIL |krhodges| 3952423159 NIL NIL)

    Fields after the accession are optional and positional, so each is matched
    explicitly rather than skipped with a wildcard -- a lazy catch-all silently
    returns an empty curator for every row.
    """
    out = []
    for m in re.finditer(r'\(\s*([A-Za-z0-9_-]+)\s+"([^"]*)"((?:[^()])*)\)', val):
        db, acc, rest = m.group(1), m.group(2), m.group(3)
        cm = re.search(r'\|([^|]+)\|', rest)
        tm = re.search(r'\b(\d{9,})\b', rest)
        out.append((db.upper(), acc, cm.group(1) if cm else "", tm.group(1) if tm else ""))
    return out


def parse_gff(path):
    by_coord, by_pid = {}, {}
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict((k, v) for k, _, v in
                         (a.partition("=") for a in f[8].split(";")) if k)
            pid = attrs.get("proteinId")
            if pid:
                by_coord[(f[0], f[3], f[4])] = pid
                by_pid[pid] = (f[0], f[3], f[4])
    return by_coord, by_pid


def parse_model(path):
    out = {}
    for g in json.load(open(path)).get("genes", []):
        if g.get("id") in PSEUDO:
            continue
        notes, ann = g.get("notes") or {}, g.get("annotation") or {}
        raw = notes.get("protein_id")
        if not raw:
            continue
        m = re.fullmatch(r"[Rr][Tt]0*(\d+)", str(raw))
        pid = m.group(1) if m else str(raw)
        out[pid] = (g.get("id"), g.get("name") or "", ann.get("sc_id") or "")
    return out


def main():
    ap = argparse.ArgumentParser()
    for a in ("frames", "gff", "model"):
        ap.add_argument("--" + a, required=True)
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    frames = read_frames(args.frames)
    by_coord, by_pid = parse_gff(args.gff)
    model = parse_model(args.model)

    stats = collections.Counter()
    curators = collections.Counter()
    rows, join_errors = [], []

    for r in frames:
        frame = r.get("FRAME", "")
        cn = r.get("COMMON-NAME", "")
        syn = [s for s in r.get("SYNONYMS", "").split(MULTI) if s]
        comp = (r.get("COMPONENT-OF") or "").strip("|")
        scaffold = comp.rsplit("-", 1)[0] if comp else ""
        left, right = r.get("LEFT-END-POSITION", ""), r.get("RIGHT-END-POSITION", "")
        dbl = sgd_from_dblinks(r.get("DBLINKS", ""))
        sgd = next(((a, c, t) for d, a, c, t in dbl if d == "SGD"), None)
        allcur = [(d, c, t) for d, a, c, t in dbl]

        pid = by_coord.get((scaffold, left, right))
        # self-check against the protein id embedded in an uncurated name
        m = re.search(r"\|(\d+)\s*$", cn)
        if m:
            stats["db_name_is_raw_jgi_id"] += 1
            if pid and pid != m.group(1):
                join_errors.append((frame, cn, pid))
            pid = pid or m.group(1)
        else:
            stats["db_name_is_curated"] += 1

        mg = model.get(pid) if pid else None
        if pid:
            stats["joined_to_genome"] += 1
        if mg:
            stats["in_model"] += 1

        status = ""
        if sgd:
            stats["db_has_sgd_link"] += 1
            curators[sgd[1]] += 1
        if mg and mg[2]:
            if not sgd:
                status = "sgd_missing_in_db"
            elif sgd[0] in {x.strip() for x in mg[2].split(",") if x.strip()}:
                status = "sgd_agrees" if "," not in mg[2] else "sgd_agrees_one_of_several"
            else:
                status = "sgd_MISMATCH"
            stats[status] += 1
        elif sgd:
            status = "sgd_in_db_not_in_model"
            stats[status] += 1

        name_status = ""
        if mg and mg[1]:
            name_status = "name_agrees" if cn == mg[1] else (
                "name_missing_in_db" if re.search(r"\|\d+\s*$", cn) else "name_DIFFERS")
            stats[name_status] += 1

        rows.append([frame, cn, "|".join(syn), scaffold, left, right, pid or "",
                     mg[0] if mg else "", mg[1] if mg else "", mg[2] if mg else "",
                     sgd[0] if sgd else "", sgd[1] if sgd else "", sgd[2] if sgd else "",
                     r.get("CREATOR", "").strip("|"), r.get("HISTORY", ""),
                     status, name_status])

    with open(args.out, "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["frame", "db_common_name", "db_synonyms", "scaffold", "left", "right",
                    "protein_id", "model_gene", "model_name", "model_sc_id",
                    "db_sgd", "db_sgd_curator", "db_sgd_utime", "creator", "history",
                    "sgd_status", "name_status"])
        w.writerows(rows)

    print("gene frames exported      : %d" % len(frames))
    for k in ("joined_to_genome", "db_name_is_raw_jgi_id", "db_name_is_curated",
              "in_model", "db_has_sgd_link"):
        print("  %-26s %d" % (k, stats[k]))
    print("\nSGD cross-reference vs model sc_id:")
    for k in ("sgd_agrees", "sgd_agrees_one_of_several", "sgd_MISMATCH",
              "sgd_missing_in_db", "sgd_in_db_not_in_model"):
        print("  %-26s %d" % (k, stats[k]))
    print("\nCommon name vs model name:")
    for k in ("name_agrees", "name_DIFFERS", "name_missing_in_db"):
        print("  %-26s %d" % (k, stats[k]))
    print("\nSGD links by curator: %s" % dict(curators))
    if join_errors:
        print("\nJOIN DISAGREEMENTS (coordinate vs embedded id): %d" % len(join_errors))
        for e in join_errors[:5]:
            print("   ", e)
    else:
        print("\nJoin self-check: no disagreements")
    print("\nwrote %s" % args.out)


if __name__ == "__main__":
    main()
