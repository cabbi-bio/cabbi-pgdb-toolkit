#!/usr/bin/env python3
"""Turn a memote media definition into a MetaFlux `nutrients:` block.

A growth condition reaches Pathway Tools in two places: as a growth-medium
record in the PGDB, and as the `nutrients:` section of a MetaFlux .fba file.
This builds the second from the media CSVs that ship with the model repo.

Follows the syntax of SRI's own examples in
  <ptools>/aic-export/pgdbs/biocyc/ecocyc/<ver>/data/fba/fba-examples/
namely `FRAME[CCO-COMPARTMENT]  :upper-bound N  ## common name`, with
unresolved entries emitted as `##`-commented TODO lines so the file stays
loadable and the gaps stay visible.

Compound frames come from the model's own MetaCyc annotations. Reactions are
NOT emitted: those need PGDB frame ids that only exist after the model payload
is loaded.

Usage:
    python3 media_to_fba.py --model iRhtoC.json --media-dir data/media -o out/fba
"""
import argparse, csv, json, os, re

# Model compartment suffix -> Pathway Tools Cellular Component Ontology frame.
CCO = {"e": "CCO-EXTRACELLULAR", "c": "CCO-CYTOSOL", "m": "CCO-MIT-LUM",
       "x": "CCO-PEROXISOME", "v": "CCO-VACUOLE", "n": "CCO-NUCLEUS",
       "r": "CCO-ENDO-RET-LUM", "g": "CCO-GOLGI-LUM", "l": "CCO-LIPID-PARTICLE"}


def metacyc_id(met):
    ann = met.get("annotation") or {}
    val = ann.get("biocyc")
    if not val:
        return None
    if isinstance(val, list):
        val = val[0] if val else None
    if not val:
        return None
    val = str(val)
    return val.split(":", 1)[1] if ":" in val else val


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--media-dir", required=True)
    ap.add_argument("-o", "--outdir", required=True)
    ap.add_argument("--pgdb", default="ifo0880")
    args = ap.parse_args()

    model = json.load(open(args.model))
    mets = {m["id"]: m for m in model["metabolites"]}
    # exchange reaction -> the single metabolite it exchanges
    ex_met = {}
    for rxn in model["reactions"]:
        if rxn["id"].startswith("EX_"):
            mids = list(rxn.get("metabolites", {}))
            if len(mids) == 1:
                ex_met[rxn["id"]] = mids[0]

    os.makedirs(args.outdir, exist_ok=True)
    summary = []
    for path in sorted(os.listdir(args.media_dir)):
        if not path.endswith(".csv"):
            continue
        medium = os.path.splitext(path)[0]
        rows = []
        with open(os.path.join(args.media_dir, path)) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("exchange"):
                    rows.append(r)

        lines, n_ok, unresolved = [], 0, []
        for r in rows:
            ex = r["exchange"].strip()
            bound = (r.get("uptake") or "").strip()
            mid = ex_met.get(ex)
            met = mets.get(mid) if mid else None
            frame = metacyc_id(met) if met else None
            name = (met or {}).get("name", "")
            comp = CCO.get((met or {}).get("compartment", ""), "CCO-EXTRACELLULAR")
            if frame:
                n_ok += 1
                ub = "" if bound in ("", "1000") else " :upper-bound %s" % bound
                lines.append("%-52s%s  ## %s" % ("%s[%s]" % (frame, comp), ub, name))
            else:
                unresolved.append(ex)
                lines.append("## %-49s  ## TODO no MetaCyc id: %s" % (ex, name or mid or "?"))

        out = os.path.join(args.outdir, "%s-gem-medium-%s.nutrients.fba" % (args.pgdb, medium.replace("_", "-")))
        with open(out, "w") as fh:
            fh.write("# nutrients block for medium '%s'\n" % medium)
            fh.write("# generated from %s; %d of %d components resolved to MetaCyc\n" %
                     (path, n_ok, len(rows)))
            fh.write("# unresolved entries are commented out and need a compound frame\n\n")
            fh.write("pgdb: %s\n\nnutrients:\n" % args.pgdb)
            fh.write("\n".join(lines) + "\n")
        summary.append((medium, len(rows), n_ok, unresolved))

    print("%-18s %9s %9s  %s" % ("medium", "entries", "resolved", "unresolved"))
    for m, tot, ok, un in summary:
        print("%-18s %9d %9d  %s" % (m, tot, ok, ",".join(un) if un else "-"))
    print("\nwrote %d files to %s" % (len(summary), args.outdir))


if __name__ == "__main__":
    main()
