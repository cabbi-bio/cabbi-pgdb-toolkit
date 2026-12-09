#!/usr/bin/env python3
"""Translate every CODING-SEGMENT in the SD108 package and compare with NCBI's proteins."""
import collections, glob, os, re, sys
D = sys.argv[1] if len(sys.argv) > 1 else "build/sd108"
FNA = "ref/ncbi_io/sd108_genome/ncbi_dataset/data/GCA_000764455.1/GCA_000764455.1_ASM76445v1_genomic.fna"
FAA = "ref/ncbi_io/ncbi_dataset/data/GCA_000764455.1/protein.faa"
T = dict(zip([a+b+c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
             "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
COMP = str.maketrans("ACGTN", "TGCAN")

def rd(p, up=False):
    s, n, b = {}, None, []
    for l in open(p):
        if l.startswith(">"):
            if n: s[n] = "".join(b)
            n, b = l[1:].split()[0], []
        else: b.append(l.strip().upper() if up else l.strip())
    if n: s[n] = "".join(b)
    return s

gen, prot = rd(FNA, up=True), rd(FAA)
tag2p = {}
for l in open(FAA):
    if l.startswith(">"):
        m = re.search(r"(JL09_g\d+)", l)
        if m: tag2p[m.group(1)] = l[1:].split()[0]
stems = {k.replace(".", "_"): k for k in gen}
res, bad = collections.Counter(), []
for f in glob.glob(D + "/*.pf"):
    # .pf file names are dot-free stems (JQFK01000412_1); the genome keys on the accession
    scaf, rec = stems[os.path.basename(f)[:-3]], []
    def chk(rec):
        d = collections.defaultdict(list)
        for k, v in rec: d[k].append(v)
        if not d: return
        tag = d["ID"][0]
        if tag not in tag2p: res["no_ncbi_protein"] += 1; return
        seq = ""
        for s in d.get("CODING-SEGMENT", []):
            a, b = [int(x) for x in s.split("-")]
            seq += gen[scaf][a-1:b] if a <= b else gen[scaf][b-1:a].translate(COMP)[::-1]
        aa = "".join(T.get(seq[i:i+3], "X") for i in range(0, len(seq)-2, 3)).rstrip("*")
        ref = prot[tag2p[tag]]
        if aa == ref: res["identical"] += 1
        elif "X" in aa and len(aa) == len(ref) and all(
                x == y for x, y in zip(aa, ref) if x != "X"):
            res["differ_only_at_assembly_gaps"] += 1
        elif aa[1:] == ref[1:]: res["differ_first_residue"] += 1
        else:
            res["DIFFER"] += 1
            if len(bad) < 5: bad.append((tag, len(aa), len(ref), aa[:35], ref[:35]))
    for l in open(f):
        l = l.rstrip("\n")
        if l == "//": chk(rec); rec = []
        elif l and not l.startswith(";"):
            k, _, v = l.partition("\t"); rec.append((k, v))
print(dict(res))
for b in bad: print(b)
