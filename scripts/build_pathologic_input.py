#!/usr/bin/env python3
"""Build a full-genome PathoLogic input directory for the IFO0880 rebuild.

The existing rhto-biocyc/scripts/01_pathologic_input.py emits a record only for
the model's 1,108 genes. Rebuilding from that would produce a PGDB with 1,108
genes instead of 8,490 -- a loss of 87% of the gene records. This script takes
the genome as the base and uses the model only as an annotation overlay, so
every gene survives the rebuild and the annotated ones gain EC numbers.

Three sources, in priority order:
  1. GFF3      -- the gene set and coordinates (authoritative; every gene)
  2. model     -- common name, S. cerevisiae orthologue, reaction names, EC
  3. PGDB dump -- curation that exists only in the database (names and SGD
                  links a curator added that the model does not have)

Multifunction triage: a gene's FUNCTION is taken from the first reaction in its
GPR, which is wrong for shared subunits and electron carriers -- CYC7 comes out
labelled a lactate dehydrogenase. Genes in more than --multifunction-cutoff
reactions get a neutral FUNCTION and keep their full EC list, so MetaCyc
matching is driven by EC rather than by a misleading name.

Output (one genetic element per scaffold, so no scaffold can be silently
dropped the way scaffold_4 was in the 2023 build):

    organism-params.dat
    genetic-elements.dat
    <scaffold>.pf    one record per gene on that scaffold
    <scaffold>.fsa   that scaffold's sequence

Usage:
    python3 build_pathologic_input.py --gff X.gff3 --fasta genome.fa.gz \
        --model iRhtoC.json --db-export rt_db_vs_model.tsv -o build/pathologic/ifo0880
"""
import argparse, csv, gzip, io, json, os, re, sys, collections

ORG_TAXON, ORG_STRAIN = 5286, "IFO0880"
PSEUDO = {"SPONT", "UNKNOWN", "TRUE"}
NEUTRAL_FUNCTION = "putative enzyme"
UNANNOTATED = "hypothetical protein"
# Corrections verified against UniProt/SGD ordered locus names this session.
# Only entries the model cannot supply need listing; where the model has the
# value it is already correct.
DB_FIXES = {"YOL0086C": "YOL086C"}
SGD_PAT = re.compile(r'^Y[A-P][LR]\d{3}[WC](-[A-Z])?$')
EC_PAT = re.compile(r'^\d+\.\d+\.\d+\.\d+$')
# EC numbers in iRhtoC that the Enzyme Commission has since transferred or deleted
# (flagged by the 9 Dec 2026 RTIFO0880 Trial Parse). None = drop the EC.
EC_UPDATES = {
    "3.6.3.14": "7.1.2.2", "1.6.5.3": "7.1.1.2", "1.10.2.2": "7.1.1.8",
    "3.6.3.6": "7.1.2.1", "4.4.1.8": "4.4.1.13", "1.5.1.12": "1.2.1.88",
    "1.14.13.175": "1.14.14.117", "1.2.1.2": "1.17.1.9", "3.1.3.81": "3.6.1.75",
    "3.3.1.1": "3.13.2.1", "1.3.3.1": "1.3.98.1", "4.99.1.1": "4.98.1.1",
    "1.14.13.72": "1.14.18.9", "2.1.1.358": "2.1.1.359",
    # transferred to several numbers: chosen by the gene's function in yeast
    "5.4.2.1": "5.4.2.11",    # phosphoglycerate mutase, 2,3-BPG-dependent (fungal GPM1)
    "1.11.1.15": "1.11.1.24", # peroxiredoxin -> thioredoxin-dependent peroxiredoxin
    "1.5.3.11": "1.5.3.17",   # deleted; FMS1-type non-specific polyamine oxidase
    "2.1.1.43": None,         # histone-lysine N-methyltransferase: site-specific successors, can't choose
}


def openmaybe(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="latin-1")


def parse_gff(path):
    genes = []
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            a = dict((k, v) for k, _, v in (x.partition("=") for x in f[8].split(";")) if k)
            pid = a.get("proteinId")
            if not pid:
                continue
            lo, hi = int(f[3]), int(f[4])
            if f[6] == "-":            # PathoLogic encodes strand as STARTBASE > ENDBASE
                lo, hi = hi, lo
            genes.append({"scaffold": f[0], "pid": pid, "start": lo, "end": hi,
                          "strand": f[6], "jgi_name": a.get("Name", ""),
                          "transcript": a.get("transcriptId", "")})
    return genes


def parse_cds(path):
    """{proteinId: [(lo, hi), ...]} ordered 5'->3' along the transcript.

    93% of IFO0880 genes are multi-exon. Without CODING-SEGMENT lines PathoLogic
    treats the whole gene span as coding and translates through the introns.
    """
    # JGI GFF3: CDS rows carry only Parent=mRNA_N; the proteinId is on the mRNA row.
    segs = collections.defaultdict(list)
    strand, mrna_pid, rows = {}, {}, []
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("mRNA", "CDS"):
                continue
            a = dict((k, v) for k, _, v in (x.partition("=") for x in f[8].split(";")) if k)
            if f[2] == "mRNA":
                if a.get("ID") and a.get("proteinId"):
                    mrna_pid[a["ID"]] = a["proteinId"]
            else:
                rows.append((f, a))
    for f, a in rows:
            pid = mrna_pid.get(a.get("Parent", ""))
            if pid:
                segs[pid].append((int(f[3]), int(f[4])))
                strand[pid] = f[6]
    out = {}
    for pid, lst in segs.items():
        lst.sort()
        out[pid] = lst[::-1] if strand[pid] == "-" else lst
    return out


def read_fasta(path):
    seqs, cur = {}, None
    with openmaybe(path) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def parse_model(path):
    model = json.load(open(path))
    rxn_by_gene = collections.defaultdict(list)
    tok = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
    for rxn in model["reactions"]:
        rule = rxn.get("gene_reaction_rule") or ""
        for t in tok.findall(rule):
            if t in ("and", "or", "AND", "OR") or t in PSEUDO:
                continue
            if rxn not in rxn_by_gene[t]:
                rxn_by_gene[t].append(rxn)
    out = {}
    for g in model.get("genes", []):
        gid = g.get("id")
        if gid in PSEUDO:
            continue
        notes, ann = g.get("notes") or {}, g.get("annotation") or {}
        raw = notes.get("protein_id")
        if not raw:
            continue
        m = re.fullmatch(r"[Rr][Tt]0*(\d+)", str(raw))
        pid = m.group(1) if m else str(raw)
        rxns = rxn_by_gene.get(gid, [])
        names, ecs = [], []
        for r in rxns:
            nm = (r.get("name") or "").strip()
            if nm and nm not in names:
                names.append(nm)
            v = (r.get("annotation") or {}).get("ec-code")
            for e in (v if isinstance(v, list) else [v] if v else []):
                for piece in re.split(r"[;,|\s]+", str(e)):
                    if piece and "-" not in piece and piece not in ecs:
                        ecs.append(piece)      # PathoLogic rejects partial EC numbers
        out[pid] = {"model_gene": gid, "name": (g.get("name") or "").strip(),
                    "sc_ids": [x.strip() for x in (ann.get("sc_id") or "").split(",") if x.strip()],
                    "functions": names, "ecs": ecs, "n_rxn": len(rxns)}
    return out


def parse_db_export(path):
    """Curation present in the PGDB. Used only where the model has nothing."""
    out = {}
    if not path:
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            pid = r.get("protein_id")
            if not pid:
                continue
            cn = r.get("db_common_name") or ""
            sgd = DB_FIXES.get(r.get("db_sgd") or "", r.get("db_sgd") or "")
            out[pid] = {"name": "" if re.search(r"\|\d+\s*$", cn) else cn, "sgd": sgd}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--db-export", default=None)
    ap.add_argument("--multifunction-cutoff", type=int, default=3)
    ap.add_argument("--org-id", default="RTIFO0880",
                    help="PGDB organism id. Defaults to a scratch id so a trial "
                         "build cannot collide with the live IFO0880 PGDB.")
    ap.add_argument("--uniprot-pairs", default=None,
                    help="rbh_pair.py output (a_id=JGI protein id, b_id=UniProt); "
                         "only rows with confident=yes become DBLINKs")
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args()
    uniprot = {}
    if args.uniprot_pairs:
        for r in csv.DictReader(open(args.uniprot_pairs), delimiter="\t"):
            if r["confident"] == "yes":
                uniprot[r["a_id"]] = (r["b_id"], r["pident"])
    ec_log = []

    genes = parse_gff(args.gff)
    cds = parse_cds(args.gff)
    seqs = read_fasta(args.fasta)
    model = parse_model(args.model)
    dbx = parse_db_export(args.db_export)
    os.makedirs(args.outdir, exist_ok=True)

    by_scaffold = collections.defaultdict(list)
    for g in genes:
        by_scaffold[g["scaffold"]].append(g)

    st = collections.Counter()
    dropped_sgd = []
    for sc in sorted(seqs):
        recs = []
        for g in sorted(by_scaffold.get(sc, []), key=lambda x: min(x["start"], x["end"])):
            pid = g["pid"]
            m = model.get(pid)
            d = dbx.get(pid, {})
            st["genes"] += 1

            name = (m or {}).get("name") or d.get("name") or g["jgi_name"] or ("PID_" + pid)
            syns = {s for s in ("PID_" + pid, g["jgi_name"],
                                (m or {}).get("model_gene") or "") if s and s != name}

            if m and m["functions"]:
                if m["n_rxn"] > args.multifunction_cutoff:
                    func, extra = NEUTRAL_FUNCTION, m["functions"]
                    st["multifunction_neutralised"] += 1
                else:
                    func, extra = m["functions"][0], m["functions"][1:]
                    st["function_from_model"] += 1
            else:
                func, extra = UNANNOTATED, []
                st["unannotated"] += 1

            ecs = []
            for e in (m or {}).get("ecs") or []:
                new = EC_UPDATES.get(e, e)
                if new is None or not EC_PAT.match(new):
                    ec_log.append((pid, name, e, "dropped")); continue
                if new != e:
                    ec_log.append((pid, name, e, new))
                if new not in ecs:
                    ecs.append(new)
            if ecs:
                st["genes_with_ec"] += 1
            st["ec_lines"] += len(ecs)

            sgd = ((m or {}).get("sc_ids") or [None])[0] or d.get("sgd") or ""
            if sgd:
                if SGD_PAT.match(sgd):
                    st["sgd_links"] += 1
                else:
                    dropped_sgd.append((pid, name, sgd)); sgd = ""

            rec = [("ID", "PID_" + pid), ("NAME", name)]
            rec += [("SYNONYM", s) for s in sorted(syns)]
            rec += [("STARTBASE", g["start"]), ("ENDBASE", g["end"])]
            # Reverse-strand segments are written high-low, matching how
            # STARTBASE/ENDBASE encode strand.
            for lo, hi in cds.get(pid, []):
                rec.append(("CODING-SEGMENT",
                            "%d-%d" % ((hi, lo) if g["strand"] == "-" else (lo, hi))))
            if len(cds.get(pid, [])) > 1:
                st["multi_exon_genes"] += 1
            rec += [("PRODUCT-TYPE", "P"), ("FUNCTION", func)]
            if extra:
                rec.append(("FUNCTION-COMMENT",
                            "Activities attributed by iRhto1108 GPR: " + "; ".join(extra)))
            rec += [("EC", e) for e in ecs]
            if sgd:
                rec.append(("DBLINK", "SGD:" + sgd))
            up = uniprot.get(pid)
            if up:
                rec.append(("DBLINK", "UNIPROT:" + up[0]))
                st["uniprot_links"] += 1
            prov = ["JGI protein id %s" % pid]
            if up:
                prov.append("UniProt %s is the matching protein in the UniProt IFO0880 reference "
                            "proteome UP000199069 (separate UC Berkeley gene models), "
                            "reciprocal best hit at %s%% identity" % (up[0], up[1]))
            if m:
                prov.append("iRhto1108 gene %s (Dinh et al. 2019, doi:10.1016/j.mec.2019.e00101)"
                            % m["model_gene"])
            if d.get("name") and not (m or {}).get("name"):
                prov.append("name carried forward from IFO0880Cyc curation")
            rec.append(("GENE-COMMENT", ". ".join(prov) + "."))
            recs.append(rec)

        pf = os.path.join(args.outdir, "%s.pf" % sc)
        with open(pf, "w") as fh:
            for rec in recs:
                for k, v in rec:
                    fh.write("%s\t%s\n" % (k, v))
                fh.write("//\n")
        with open(os.path.join(args.outdir, "%s.fsa" % sc), "w") as fh:
            s = seqs[sc]
            fh.write(">%s\n" % sc)
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
        st["scaffolds"] += 1
        if not recs:
            st["scaffolds_without_genes"] += 1

    with open(os.path.join(args.outdir, "organism-params.dat"), "w") as fh:
        for k, v in [("ID", args.org_id), ("STORAGE", "FILE"), ("NAME", "Rhodotorula toruloides"),
                     ("ABBREV-NAME", "R. toruloides"), ("STRAIN", ORG_STRAIN),
                     ("NCBI-TAXON-ID", ORG_TAXON), ("RANK", "strain"),
                     ("DOMAIN", "TAX-2759"), ("CREATE?", "t"), ("PRIVATE?", "NIL"),
                     ("REFERENCE-DB", "MetaCyc")]:
            fh.write("%s\t%s\n" % (k, v))

    with open(os.path.join(args.outdir, "genetic-elements.dat"), "w") as fh:
        for sc in sorted(seqs):
            for k, v in [("ID", sc.upper()), ("NAME", sc), ("TYPE", ":CONTIG"),
                         ("CIRCULAR?", "N"), ("ANNOT-FILE", "%s.pf" % sc),
                         ("SEQ-FILE", "%s.fsa" % sc), ("CODON-TABLE", "1")]:
                fh.write("%s\t%s\n" % (k, v))
            fh.write("//\n")

    print("wrote %s" % args.outdir)
    for k in ("scaffolds", "scaffolds_without_genes", "genes", "function_from_model",
              "multifunction_neutralised", "unannotated", "genes_with_ec", "ec_lines",
              "multi_exon_genes",
              "sgd_links", "uniprot_links"):
        print("  %-26s %d" % (k, st[k]))
    with open(os.path.join(os.path.dirname(os.path.abspath(args.outdir)),
                           os.path.basename(os.path.abspath(args.outdir)) + "_ec_changes.tsv"), "w") as fh:
        fh.write("protein_id\tname\told_ec\tnew_ec\n")
        for row in ec_log:
            fh.write("\t".join(row) + "\n")
    print("  %-26s %d  (see *_ec_changes.tsv beside the output dir)" % ("ec_changed_or_dropped", len(ec_log)))
    if dropped_sgd:
        print("  malformed SGD dropped      %d  %s" % (len(dropped_sgd), dropped_sgd[:3]))


if __name__ == "__main__":
    main()
