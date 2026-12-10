#!/usr/bin/env python3
"""Turn PathoLogic's transport-inference report into a researcher review table.

Input   out/transport-summary_<date>.txt   written by PathoLogic at the end of the Transport
                                           Inference Parser step, copied off the server from
                                           <pgdb>/29.5/reports/
Output  out/ifo0880_transport_review.tsv   one row per proposal, problems flagged, two empty
                                           columns for the researcher

The 85 proposals were never accepted into the database -- only 9 transport reactions exist there --
so this report is the only record of them.

Report format, three lines per proposal:

    Unreviewed PID_15845-MONOMER    Fe3+                     UNKNOWN
               fe3+ transport
               Fe3+[periplasm] = Fe3+[cytosol]

with a one-line variant for proteins whose substrate the parser could not guess:

    Unreviewed PID_9102-MONOMER  (no substrate identified)

The parser guesses transport reactions from protein names, so its mistakes are systematic: it
defaults to bacterial compartments yeast does not have, and it reads fragments of protein names as
compound names. Those are flagged here so a researcher reads a short list of real decisions.

Nothing here writes to the database. Accepted rows become edits later, through the usual
registry -> gene_edits.py -> Lisp route.
"""
import csv, glob, os, re, sys

OUT = "review/ifo0880_transport_review.tsv"
# Compartments that do not exist in a yeast cell. PathoLogic's parser defaults to gram-negative
# bacteria (periplasm) and in places to plants (chloroplast).
BAD_COMPARTMENT = re.compile(r"periplasm|chloroplast|thylakoid|outer membrane", re.I)
# A substrate of one or two letters is a fragment of a protein name, not a compound:
# "Er" out of an ER-targeting description, "N" out of "N-terminal".
SUSPECT_SUBSTRATE = re.compile(r"^[A-Za-z]{1,2}$")
ORGANELLE = re.compile(r"mitochond|peroxisom|vacuol|golgi|endoplasmic|\ber\b", re.I)
SURFACE = re.compile(r"periplasm|extracellular|\bout\b|plasma.?membrane", re.I)


def find_report():
    hits = sorted(glob.glob("out/transport-summary*.txt"))
    if not hits:
        sys.exit("No out/transport-summary*.txt found. Copy it off the server from "
                 "/opt/pathway-data/ptools-local/pgdbs/user/ifo0880cyc/29.5/reports/")
    return hits[-1]


def parse(path):
    """-> list of {protein, substrate, kind, description, equation}"""
    recs, cur = [], None
    for raw in open(path, encoding="utf-8", errors="replace"):
        line = raw.rstrip("\n")
        if line.startswith("Unreviewed"):
            if cur:
                recs.append(cur)
            rest = line[len("Unreviewed"):].strip()
            if rest.endswith("(no substrate identified)"):
                cur = {"protein": rest.split()[0], "substrate": "", "kind": "",
                       "description": "", "equation": ""}
            else:
                parts = rest.split()
                cur = {"protein": parts[0], "kind": parts[-1],
                       "substrate": " ".join(parts[1:-1]), "description": "", "equation": ""}
        elif cur is not None and line.strip():
            text = line.strip()
            # the equation line carries compartments or an arrow; the other line is the description
            if ("[" in text and "]" in text) or "->" in text or "<-->" in text or " = " in text:
                cur["equation"] = text
            elif not cur["description"]:
                cur["description"] = text
    if cur:
        recs.append(cur)
    return recs


def gene_info():
    """PID_N -> (name, function) from the build package, so the table reads in gene names."""
    info = {}
    for f in glob.glob("build/ifo0880/*.pf"):
        cur = None
        for l in open(f):
            k, _, v = l.rstrip("\n").partition("\t")
            if k == "ID":
                cur = v
                info[cur] = ["", ""]
            elif cur and k == "NAME":
                info[cur][0] = v
            elif cur and k == "FUNCTION" and not info[cur][1]:
                info[cur][1] = v
    return {k: tuple(v) for k, v in info.items()}


def compartments(eq):
    return re.findall(r"\[([^\]]+)\]", eq or "")


def flags_for(r):
    cmps = compartments(r["equation"])
    f = []
    bad = sorted({c for c in cmps if BAD_COMPARTMENT.search(c)})
    if bad:
        f.append("compartment-not-in-yeast(%s)" % ",".join(bad))
    if r["substrate"] and SUSPECT_SUBSTRATE.match(r["substrate"]):
        f.append("substrate-looks-misparsed(%s)" % r["substrate"])
    if not r["substrate"]:
        f.append("no-substrate-identified")
    if not r["equation"]:
        f.append("no-equation")
    text = r["description"] + " " + r["substrate"]
    if ORGANELLE.search(text) and any(SURFACE.search(c) for c in cmps):
        f.append("organelle-protein-on-cell-surface")
    return f


def suggestion(f):
    if any(x.startswith(("compartment-not-in-yeast", "substrate-looks-misparsed")) for x in f):
        return "reject"
    if "no-substrate-identified" in f or "no-equation" in f:
        return "reject"
    if "organelle-protein-on-cell-surface" in f:
        return "fix compartment"
    return "check"


def main():
    path = find_report()
    recs = parse(path)
    info = gene_info()
    rows = []
    for r in recs:
        f = flags_for(r)
        gid = r["protein"].replace("-MONOMER", "")
        name, func = info.get(gid, ("", ""))
        rows.append({
            "gene_id": gid,
            "gene_name": "" if name.startswith("jgi.p|") else name,
            "gene_function": func,
            "protein_frame": r["protein"],
            "substrate": r["substrate"],
            "transport_type": r["kind"],
            "proposed_reaction": r["description"],
            "proposed_equation": r["equation"],
            "problems": "; ".join(f),
            "suggestion": suggestion(f),
            "DECISION (keep / reject / fix)": "",
            "RESEARCHER NOTES": "",
        })
    rows.sort(key=lambda r: (r["suggestion"] != "check", r["substrate"] or "zzz"))
    with open(OUT, "w", newline="") as o:
        w = csv.DictWriter(o, list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    print("%s  (from %s)" % (OUT, os.path.basename(path)))
    print("  %d proposals" % len(rows))
    for s in ("check", "fix compartment", "reject"):
        print("    suggestion %-16s %d" % (s, sum(1 for r in rows if r["suggestion"] == s)))
    seen = {}
    for r in rows:
        for p in r["problems"].split("; "):
            if p:
                k = p.split("(")[0]
                seen[k] = seen.get(k, 0) + 1
    for p, n in sorted(seen.items(), key=lambda x: -x[1]):
        print("    problem    %-34s %d" % (p, n))
    print("\nNo proposal is accepted or rejected here; the table only sorts and flags them.")


if __name__ == "__main__":
    main()
