import glob, gzip, os, collections
import sys
D = sys.argv[1] if len(sys.argv) > 1 else "build/rtifo0880"
B = "TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG"
B2 = "TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG"
B3 = "TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {B[i] + B2[i] + B3[i]: AA[i] for i in range(64)}
RC = str.maketrans("ACGTN", "TGCAN")
def tr(dna):
    return "".join(CODON.get(dna[i:i+3], "X") for i in range(0, len(dna) - 2, 3))
seq = {}
for f in glob.glob(D + "/*.fsa"):
    seq[os.path.basename(f)[:-4]] = "".join(l.strip() for l in open(f) if not l.startswith(">")).upper()
ref, cur = {}, None
with gzip.open("ref/rt_proteins.aa.fa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split("|")[2]; ref[cur] = []
        else:
            ref[cur].append(line.strip())
ref = {k: "".join(v).rstrip("*") for k, v in ref.items()}
res = collections.Counter(); bad = []
for f in sorted(glob.glob(D + "/*.pf")):
    sc = os.path.basename(f)[:-3]
    pid, segs = None, []
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith("ID\t"):
            pid = line.split("\t")[1].replace("PID_", ""); segs = []
        elif line.startswith("CODING-SEGMENT\t"):
            a, b = map(int, line.split("\t")[1].split("-")); segs.append((a, b))
        elif line == "//":
            dna = ""
            for a, b in segs:
                dna += seq[sc][a-1:b] if a <= b else seq[sc][b-1:a][::-1].translate(RC)
            p = tr(dna).rstrip("*")
            r = ref.get(pid, "")
            if p == r: res["identical"] += 1
            elif p[1:] == r[1:]: res["identical except first residue"] += 1
            else:
                res["different"] += 1
                if len(bad) < 5: bad.append((pid, len(p), len(r), p[:20], r[:20]))
print(dict(res))
for b in bad: print("  ", b)
