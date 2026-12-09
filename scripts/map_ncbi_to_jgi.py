#!/usr/bin/env python3
"""Map NCBI sequence accessions to JGI scaffold names by exact sequence identity,
and NCBI RTO4_ locus tags / proteins to JGI protein IDs.

usage: map_ncbi_to_jgi.py NCBI.fna JGI_scaffolds.fa[.gz] NCBI.gff NCBI_protein.faa \
                          JGI_proteins.aa.fa[.gz] OUTDIR
Writes OUTDIR/rt_ncbi_jgi_scaffolds.tsv and OUTDIR/rt_rto4_jgi_proteins.tsv
"""
import gzip, hashlib, os, re, sys, collections


def fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:], []
            else:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def md5(s):
    return hashlib.md5(s.upper().encode()).hexdigest()


def revcomp(s):
    return s.upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def main(ncbi_fna, jgi_fa, gff, ncbi_faa, jgi_faa, outdir):
    os.makedirs(outdir, exist_ok=True)
    # --- scaffolds ---
    jgi = {}
    for h, s in fasta(jgi_fa):
        jgi[md5(s)] = (h.split()[0], len(s), "+")
        jgi.setdefault(md5(revcomp(s)), (h.split()[0], len(s), "-"))
    rows, ok = [], 0
    acc2scaf = {}
    for h, s in fasta(ncbi_fna):
        acc = h.split()[0]
        hit = jgi.get(md5(s))
        if hit:
            ok += 1
            acc2scaf[acc] = hit[0]
        rows.append((acc, len(s), hit[0] if hit else "", hit[2] if hit else "",
                     "identical" if hit else "NO_EXACT_MATCH", h.split(" ", 1)[1] if " " in h else ""))
    with open(os.path.join(outdir, "rt_ncbi_jgi_scaffolds.tsv"), "w") as o:
        o.write("ncbi_accession\tlength\tjgi_scaffold\tstrand\tmatch\tncbi_title\n")
        for r in rows:
            o.write("\t".join(map(str, r)) + "\n")
    print(f"scaffolds: {ok}/{len(rows)} NCBI sequences identical to a JGI scaffold")

    # --- proteins: RTO4 locus tag -> NCBI protein -> JGI protein by sequence ---
    jgi_prot = collections.defaultdict(list)
    for h, s in fasta(jgi_faa):
        pid = h.split("|")[2]
        jgi_prot[s.rstrip("*")].append(pid)
    ncbi_prot = {h.split()[0]: s.rstrip("*") for h, s in fasta(ncbi_faa)}
    cds = {}  # protein_id -> (locus_tag, seqid, start, end, note)
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        pid = a.get("protein_id")
        if pid and pid not in cds:
            cds[pid] = (a.get("locus_tag", ""), f[0], int(f[3]), a.get("product", ""))
    n = same = seqmatch = 0
    with open(os.path.join(outdir, "rt_rto4_jgi_proteins.tsv"), "w") as o:
        o.write("locus_tag\tncbi_protein\tjgi_scaffold\tjgi_protein_id_by_sequence\t"
                "rto4_number\tnumber_equals_jgi_id\tproduct\n")
        for pid, (lt, seqid, start, prod) in sorted(cds.items(), key=lambda x: x[1][0]):
            n += 1
            hits = jgi_prot.get(ncbi_prot.get(pid, ""), [])
            if hits:
                seqmatch += 1
            num = re.sub(r"^RTO4_0*", "", lt)
            eq = num in hits
            same += eq
            o.write("\t".join([lt, pid, acc2scaf.get(seqid, ""), ",".join(hits), num,
                               "yes" if eq else "no", prod]) + "\n")
    print(f"proteins: {n} NCBI CDS proteins; {seqmatch} identical to a JGI protein; "
          f"{same} have RTO4 number == JGI protein ID")


if __name__ == "__main__":
    main(*sys.argv[1:7])
