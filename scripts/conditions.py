#!/usr/bin/env python3
"""Validate the condition registry and (re)name media .fba files after it.

Convention (proposed 8 Dec 2026, to confirm at the researcher meeting):
  <org>-<strain>_<mode>_cs-<carbon>_lim-<limit>_tea-<acceptor>[_<modifier>...]
  - lowercase ASCII; '_' between fields, '-' within a field; no spaces
  - org: rt | io | yl | sc ...   strain: ifo0880 | sd108 | w29 ...
  - mode: batch | fedbatch | chemo-d0.10 (dilution rate h^-1, 2 decimals)
  - carbon: glucose, xylose, acetate, soyoil, none ...; mixtures joined '+'
  - limit: none | c | n | p | s     acceptor: oxygen | none
  - modifiers: key-value, sorted alphabetically by key
      medium-<base recipe>  (ypd, ynb, m9, yp ...)  -- added 9 Dec, see notes
      conc-<compound>-<value><unit>  (conc-3hp-40gl)  -- added 17 Dec, meeting item E
          records a dose. Without it two concentrations of the same compound collide on one
          identifier. The unit suffix is required: "40" does not say 40 of what.
      nsrc-none, ph-1.5, stress-3hp-20gl, temp-30, time-48h, treat-antimycin

usage:
  conditions.py check  registry/conditions.tsv
  conditions.py media  registry/conditions.tsv OLD_FBA_DIR OUT_DIR
      copies each '<old>.nutrients.fba' named in a row's notes ("was <old>")
      to OUT_DIR/<condition_id>.nutrients.fba with a header naming the condition.
"""
import csv, os, re, sys

ID_RX = re.compile(
    r"^(?P<org>[a-z]{2})-(?P<strain>[a-z0-9]+)"
    r"_(?P<mode>batch|fedbatch|chemo-d\d\.\d\d)"
    r"_cs-(?P<carbon>[a-z0-9]+(?:\+[a-z0-9]+)*)"
    r"_lim-(?P<limit>none|c|n|p|s)"
    r"_tea-(?P<tea>oxygen|none)"
    r"(?P<mods>(?:_[a-z0-9]+-[a-z0-9.+-]+)*)$")


def parse(cid):
    m = ID_RX.match(cid)
    if not m:
        return None, "does not match the convention"
    mods = [x for x in m.group("mods").split("_") if x]
    keys = [x.split("-", 1)[0] for x in mods]
    if keys != sorted(keys):
        return None, f"modifiers not in alphabetical order: {keys}"
    if len(set(keys)) != len(keys):
        return None, f"repeated modifier: {keys}"
    d = m.groupdict(); d["mods"] = mods
    return d, ""


def load(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def check(path):
    rows, bad, seen = load(path), 0, set()
    for r in rows:
        cid = r["condition_id"]
        d, err = parse(cid)
        if cid in seen:
            err = "duplicate id"
        seen.add(cid)
        if err:
            bad += 1
            print(f"FAIL {cid}: {err}")
        if len(cid) > 80:
            print(f"warn {cid}: {len(cid)} chars; long for an Omics Viewer column header")
    print(f"{len(rows)} conditions, {bad} invalid")
    return bad == 0


def media(path, old_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    for r in load(path):
        m = re.search(r"was ([^\s;]+)", r["notes"])
        if not m:
            continue
        old = os.path.join(old_dir, m.group(1) + ".nutrients.fba")
        if not os.path.exists(old):
            print(f"missing {old}"); continue
        body = open(old).read()
        new = os.path.join(out_dir, r["condition_id"] + ".nutrients.fba")
        with open(new, "w") as o:
            o.write(f"# condition: {r['condition_id']}\n# label: {r['label']}\n"
                    f"# formerly: {m.group(1)}.nutrients.fba\n")
            o.write(body)
        print(f"{m.group(1)} -> {os.path.basename(new)}")


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "check":
        sys.exit(0 if check(sys.argv[2]) else 1)
    elif len(sys.argv) == 5 and sys.argv[1] == "media":
        media(*sys.argv[2:])
    else:
        sys.exit(__doc__)
