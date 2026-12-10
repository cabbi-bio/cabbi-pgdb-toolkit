import glob, os, re, collections
import sys
D = sys.argv[1] if len(sys.argv) > 1 else "build/rtifo0880"
# Reference GFF the package is checked against. Pass it as the second argument, or set
# CABBI_REF_GFF. The default is where it sits in a Pathway Tools install on the server.
G = (sys.argv[2] if len(sys.argv) > 2 else os.environ.get(
    "CABBI_REF_GFF",
    "ptools-local/pgdbs/registry/ifo0880cyc/29.5/input/Rhoto_IFO0880_4_GeneCatalog_20170509.gff3"))
ALLOWED = {"ID","NAME","SYNONYM","STARTBASE","ENDBASE","PRODUCT-TYPE","FUNCTION",
           "FUNCTION-COMMENT","EC","DBLINK","GENE-COMMENT","CODING-SEGMENT"}
EC = re.compile(r"^\d+\.\d+\.\d+\.n?\d+$")
slen = {}
for f in glob.glob(D + "/*.fsa"):
    name = os.path.basename(f)[:-4]
    slen[name] = sum(len(l.strip()) for l in open(f) if not l.startswith(">"))
ids, problems, recs = collections.Counter(), collections.Counter(), 0
for f in sorted(glob.glob(D + "/*.pf")):
    sc = os.path.basename(f)[:-3]
    rec = []
    for line in open(f):
        line = line.rstrip("\n")
        if line == "//":
            recs += 1
            d = collections.defaultdict(list)
            for k, v in rec: d[k].append(v)
            for k in d:
                if k not in ALLOWED: problems["unknown attribute " + k] += 1
            for need in ("ID", "NAME", "STARTBASE", "ENDBASE", "PRODUCT-TYPE"):
                if not d.get(need): problems["missing " + need] += 1
            ids[d["ID"][0]] += 1
            s, e = int(d["STARTBASE"][0]), int(d["ENDBASE"][0])
            if not (1 <= min(s, e) and max(s, e) <= slen[sc]): problems["coord outside scaffold"] += 1
            for ec in d.get("EC", []):
                if not EC.match(ec): problems["bad EC " + ec] += 1
            for x in d.get("DBLINK", []):
                if not re.match(r"^(SGD:Y[A-P][LR]\d{3}[WC](-[A-Z])?|UNIPROT:([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}))$", x): problems["bad DBLINK " + x] += 1
            rec = []
        elif line and not line.startswith(";"):
            k, _, v = line.partition("\t")
            rec.append((k, v))
dups = [i for i, n in ids.items() if n > 1]
print("records: %d   unique IDs: %d   duplicate IDs: %d" % (recs, len(ids), len(dups)))
print("problems:", dict(problems) if problems else "none")
# introns: CDS features per gene in the GFF3
cds = collections.defaultdict(int)
mrna_to_pid = {}
with open(G, encoding="latin-1") as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        a = dict((k, v) for k, _, v in (x.partition("=") for x in f[8].split(";")) if k)
        if f[2] == "CDS":
            cds[a.get("proteinId") or a.get("Parent")] += 1
types = collections.Counter()
with open(G, encoding="latin-1") as fh:
    for line in fh:
        if not line.startswith("#") and "\t" in line: types[line.split("\t")[2]] += 1
print("GFF3 feature types:", dict(types))
n = len(cds)
multi = sum(1 for v in cds.values() if v > 1)
print("genes with CDS rows: %d   multi-exon: %d (%.0f%%)   max exons: %d" % (n, multi, 100.0*multi/max(1,n), max(cds.values()) if cds else 0))
