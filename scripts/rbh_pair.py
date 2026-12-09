#!/usr/bin/env python3
"""Pair two proteomes by reciprocal best hit (DIAMOND blastp).

Used where a dataset's strain differs from the PGDB's genome strain, e.g.
  Io: SD108 model genes (JL09_g####)  <->  Isori2 JGI proteins (PGDB ISORI2BASE)
  Yl: Li 2026 W29 UniProt accessions  <->  YarliY64008 JGI proteins (PGDB YARLIY64008)

usage:
  rbh_pair.py --a A.faa --a-id REGEX --b B.faa --b-id REGEX -o pairs.tsv [--threads 8]

--a-id/--b-id: a regex with one group, applied to the FASTA header line (without '>'),
that extracts the ID you want in the output (e.g. 'JL09_g\\d+' needs a group: '(JL09_g\\d+)').

Output columns: a_id, b_id, class, pident, a_cov, b_cov, evalue, bitscore
  class = RBH            reciprocal best hit
          best_only      a's best hit is b, but b's best hit is another a (paralogue / split gene)
          no_hit         nothing passed the e-value cut-off
Calls RBH 'confident' when pident>=40 and both coverages>=0.6 (column 'confident').
"""
import argparse, gzip, os, re, subprocess, sys, tempfile


def read_fasta(path, rx):
    op = gzip.open if path.endswith(".gz") else open
    recs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    recs[name] = "".join(buf).rstrip("*")
                m = re.search(rx, line[1:])
                if not m:
                    sys.exit(f"ID regex {rx!r} does not match header: {line}")
                name, buf = m.group(1), []
                if name in recs:
                    name = None  # duplicate id (e.g. isoforms): keep the first
            elif name:
                buf.append(line)
    if name:
        recs[name] = "".join(buf).rstrip("*")
    return recs


def write_fasta(recs, path):
    with open(path, "w") as o:
        for k, s in recs.items():
            o.write(f">{k}\n{s}\n")


def best_hits(q, db, tmp, threads, evalue):
    out = os.path.join(tmp, os.path.basename(q) + ".m8")
    subprocess.run(["diamond", "makedb", "--in", db, "-d", db, "--quiet"], check=True)
    subprocess.run(["diamond", "blastp", "-q", q, "-d", db, "-o", out, "--quiet",
                    "--more-sensitive", "--max-target-seqs", "5", "--evalue", str(evalue),
                    "--threads", str(threads), "--outfmt", "6", "qseqid", "sseqid",
                    "pident", "qlen", "slen", "qstart", "qend", "sstart", "send",
                    "evalue", "bitscore"], check=True)
    best = {}
    for line in open(out):
        f = line.rstrip().split("\t")
        q_, s_ = f[0], f[1]
        bs = float(f[10])
        if q_ not in best or bs > best[q_][1]:
            qcov = (int(f[6]) - int(f[5]) + 1) / int(f[3])
            scov = (int(f[8]) - int(f[7]) + 1) / int(f[4])
            best[q_] = (s_, bs, float(f[2]), qcov, scov, f[9])
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True); ap.add_argument("--a-id", required=True)
    ap.add_argument("--b", required=True); ap.add_argument("--b-id", required=True)
    ap.add_argument("-o", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--evalue", type=float, default=1e-5)
    a = ap.parse_args()
    A, B = read_fasta(a.a, a.a_id), read_fasta(a.b, a.b_id)
    with tempfile.TemporaryDirectory() as tmp:
        fa, fb = os.path.join(tmp, "A.faa"), os.path.join(tmp, "B.faa")
        write_fasta(A, fa); write_fasta(B, fb)
        ab = best_hits(fa, fb, tmp, a.threads, a.evalue)
        ba = best_hits(fb, fa, tmp, a.threads, a.evalue)
    counts = {"RBH": 0, "RBH_confident": 0, "best_only": 0, "no_hit": 0}
    with open(a.o, "w") as o:
        o.write("a_id\tb_id\tclass\tconfident\tpident\ta_cov\tb_cov\tevalue\tbitscore\n")
        for q in A:
            if q not in ab:
                counts["no_hit"] += 1
                o.write(f"{q}\t\tno_hit\tno\t\t\t\t\t\n"); continue
            s, bs, pid, qc, sc, ev = ab[q]
            cls = "RBH" if ba.get(s, (None,))[0] == q else "best_only"
            conf = cls == "RBH" and pid >= 40 and qc >= 0.6 and sc >= 0.6
            counts[cls] += 1; counts["RBH_confident"] += conf
            o.write(f"{q}\t{s}\t{cls}\t{'yes' if conf else 'no'}\t{pid:.1f}\t{qc:.2f}\t{sc:.2f}\t{ev}\t{bs}\n")
    print(f"A={len(A)} B={len(B)} ", " ".join(f"{k}={v}" for k, v in counts.items()))


if __name__ == "__main__":
    main()
