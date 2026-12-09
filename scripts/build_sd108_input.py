#!/usr/bin/env python3
"""PathoLogic input for Issatchenkia orientalis (Pichia kudriavzevii) SD108.

Genome: NCBI GCA_000764455.1 (ASM76445v1, 2,482 scaffolds, the only SD108 assembly).
Its own annotation calls every one of the 7,107 genes "hypothetical protein", and the
existing ISORI2 PGDB has no gene names or links at all, so all function comes from:

  1. iIsor850  -- Suthers et al. genome-scale model, keyed directly on SD108 locus tags
                  (JL09_g####): gene names, reaction names, EC numbers.
  2. UP000249293 -- UniProt reference proteome of P. kudriavzevii (a different strain, the
                  best-annotated one available; SD108's own proteome UP000029867 has been
                  withdrawn from UniProtKB). Paired by reciprocal best hit.
  3. UP000002311 -- S. cerevisiae S288C. Paired by reciprocal best hit, for SGD links and
                  budding-yeast gene names, the same kind of link IFO0880Cyc carries.

Each gene's comment says where its name, function and links came from, so nothing inferred
is presented as if it were measured in SD108.

usage (from cabbi_biocyc/):
  python3 scripts/build_sd108_input.py -o build/sd108
"""
import argparse, collections, csv, gzip, os, re, sys
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_pathologic_input import EC_UPDATES, EC_PAT          # same EC fixes as IFO0880

GFF = "ref/ncbi_io/ncbi_dataset/data/GCA_000764455.1/genomic.gff"
FNA = "ref/ncbi_io/sd108_genome/ncbi_dataset/data/GCA_000764455.1/GCA_000764455.1_ASM76445v1_genomic.fna"
MODEL = "ref/iisor850/iIsor850.xml"
PKUD = ("ref/uniprot_io/UP000249293.tsv", "out/io_sd108_pkud_rbh.tsv")
SCER = ("ref/uniprot_io/UP000002311.tsv", "out/io_sd108_scer_rbh.tsv")
SGD_PAT = re.compile(r"^Y[A-P][LR]\d{3}[WC](-[A-Z])?$")
NS = {"s": "http://www.sbml.org/sbml/level3/version1/core",
      "fbc": "http://www.sbml.org/sbml/level3/version1/fbc/version2"}


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def parse_gff(path):
    """locus_tag -> gene record; plus CDS segments per locus_tag."""
    genes, cds = {}, collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            tag = attr.get("locus_tag")
            if not tag:
                continue
            if f[2] == "gene":
                genes[tag] = {"scaffold": f[0], "lo": int(f[3]), "hi": int(f[4]),
                              "strand": f[6], "biotype": attr.get("gene_biotype", "")}
            elif f[2] == "CDS":
                cds[tag].append((int(f[3]), int(f[4]), attr.get("protein_id", ""),
                                 int(f[7]) if f[7].isdigit() else 0))
    for t in cds:
        cds[t].sort()
    return genes, cds


def parse_model(path):
    """SD108 locus tag -> {name, functions, ecs} from iIsor850."""
    root = ET.parse(path).getroot()
    names = {}
    for gp in root.iter("{%s}geneProduct" % NS["fbc"]):
        label = gp.get("{%s}label" % NS["fbc"])
        nm = (gp.get("{%s}name" % NS["fbc"]) or "").strip()
        if label:
            names[label] = nm
    out = {t: {"name": names[t], "functions": [], "ecs": []} for t in names}
    ec_re = re.compile(r"identifiers\.org/ec-code/([0-9.\-]+)")
    for rxn in root.iter("{%s}reaction" % NS["s"]):
        rname = (rxn.get("name") or "").strip()
        ecs = ec_re.findall(ET.tostring(rxn, encoding="unicode"))
        tags = set(re.findall(r"JL09_g\d+", ET.tostring(rxn, encoding="unicode")))
        for t in tags:
            if t not in out:
                continue
            if rname and rname not in out[t]["functions"]:
                out[t]["functions"].append(rname)
            for e in ecs:
                if e not in out[t]["ecs"]:
                    out[t]["ecs"].append(e)
    return out


def parse_pairs(tsv, pairs_file, b_key="b_id"):
    """SD108 locus tag -> (uniprot row, pair row) for confident reciprocal best hits."""
    ann = {r["Entry"]: r for r in csv.DictReader(open(tsv), delimiter="\t")}
    out = {}
    for p in csv.DictReader(open(pairs_file), delimiter="\t"):
        if p["class"] == "RBH" and p[b_key] in ann:
            out[p["a_id"]] = (ann[p[b_key]], p)
    return out


def clean_protein_name(s):
    """UniProt 'Name (EC 1.2.3.4) (Alt name)' -> 'Name'; drop uninformative ones."""
    s = re.sub(r"\s*\((?:EC [0-9.\-]+|Fragment)\)", "", s or "").strip()
    s = re.split(r"\s+\(", s)[0].strip()
    return "" if (not s or "ncharacterized" in s or s.lower() == "hypothetical protein") else s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    seqs = read_fasta(FNA)
    genes, cds = parse_gff(GFF)
    model = parse_model(MODEL)
    pkud = parse_pairs(*PKUD)
    scer = parse_pairs(*SCER)
    st = collections.Counter()
    ec_changes, by_scaffold = [], collections.defaultdict(list)

    for tag, g in sorted(genes.items(), key=lambda kv: int(kv[0].split("_g")[1])):
        if g["biotype"] != "protein_coding" or tag not in cds:
            st["skipped_non_coding"] += 1
            continue
        assert g["scaffold"] in seqs, g["scaffold"]
        m = model.get(tag)
        pk, pkp = pkud.get(tag, (None, None))
        sc, scp = scer.get(tag, (None, None))
        sc_conf = scp is not None and scp["confident"] == "yes"
        pk_conf = pkp is not None and pkp["confident"] == "yes"

        # --- name: model > confident S. cerevisiae symbol > confident P. kudriavzevii symbol
        name, name_src = tag, ""
        if m and m["name"]:
            name, name_src = m["name"], "model"
            st["name_from_model"] += 1
        elif sc_conf and sc["Gene Names (primary)"]:
            name, name_src = sc["Gene Names (primary)"], "scer"
            st["name_from_scer"] += 1
        elif pk_conf and pk["Gene Names (primary)"]:
            name, name_src = pk["Gene Names (primary)"], "pkud"
            st["name_from_pkud"] += 1
        else:
            st["name_locus_tag_only"] += 1

        # --- function
        func, func_src = "hypothetical protein", ""
        extra = []
        if m and m["functions"]:
            func, func_src = m["functions"][0], "model"
            extra = m["functions"][1:]
            st["function_from_model"] += 1
        elif pk_conf and clean_protein_name(pk["Protein names"]):
            func, func_src = clean_protein_name(pk["Protein names"]), "pkud"
            st["function_from_pkud"] += 1
        elif sc_conf and clean_protein_name(sc["Protein names"]):
            func, func_src = clean_protein_name(sc["Protein names"]), "scer"
            st["function_from_scer"] += 1
        else:
            st["function_hypothetical"] += 1

        # --- EC numbers, with the same 2018+ renumbering fixes used for IFO0880
        raw = []
        for src, vals in (("model", (m or {}).get("ecs", [])),
                          ("pkud", (pk["EC number"].split("; ") if pk_conf and pk["EC number"] else [])),
                          ("scer", (sc["EC number"].split("; ") if sc_conf and sc["EC number"] else []))):
            for e in vals:
                e = e.strip()
                if e and EC_PAT.match(e) and e not in raw:
                    raw.append(e)
        ecs = []
        for e in raw:
            if e in EC_UPDATES:
                new = EC_UPDATES[e]
                ec_changes.append((tag, name, e, new or "(dropped)"))
                if not new:
                    continue
                e = new
            if e not in ecs:
                ecs.append(e)
        if ecs:
            st["genes_with_ec"] += 1
        st["ec_lines"] += len(ecs)

        # --- record
        rec = [("ID", tag), ("NAME", name)]
        syns = {tag} | ({m["name"]} if m and m["name"] and m["name"] != name else set())
        pid = next((p for _, _, p, _ in cds[tag] if p), "")
        if pid:
            syns.add(pid)
        rec += [("SYNONYM", s) for s in sorted(syns - {name})]
        lo, hi = g["lo"], g["hi"]
        ph0 = (list(reversed(cds[tag])) if g["strand"] == "-" else list(cds[tag]))[0][3]
        rec += [("STARTBASE", (hi - ph0) if g["strand"] == "-" else (lo + ph0)),
                ("ENDBASE", lo if g["strand"] == "-" else hi)]
        # A partial gene truncated by a contig edge starts mid-codon; the GFF phase of its
        # first CDS says how many bases to drop so the sequence reads in frame. PathoLogic
        # has no phase field, so trim the first segment instead.
        segs = list(reversed(cds[tag])) if g["strand"] == "-" else list(cds[tag])
        phase = segs[0][3]
        if phase:
            st["phase_trimmed"] += 1
        for i, (a, b, _, _) in enumerate(segs):
            if g["strand"] == "-":
                hi_, lo_ = b, a
                if i == 0:
                    hi_ -= phase
                rec.append(("CODING-SEGMENT", "%d-%d" % (hi_, lo_)))
            else:
                lo_, hi_ = a, b
                if i == 0:
                    lo_ += phase
                rec.append(("CODING-SEGMENT", "%d-%d" % (lo_, hi_)))
        if len(cds[tag]) > 1:
            st["multi_exon_genes"] += 1
        rec += [("PRODUCT-TYPE", "P"), ("FUNCTION", func)]
        if extra:
            rec.append(("FUNCTION-COMMENT", "Further activities attributed by the iIsor850 "
                                            "gene-protein-reaction rules: " + "; ".join(extra)))
        rec += [("EC", e) for e in ecs]
        # systematic name (YPR026W), the form IFO0880Cyc uses and Pathway Tools links on
        sgd = sc["Gene Names (ordered locus)"].split(";")[0].strip() if sc_conf else ""
        if sgd and SGD_PAT.match(sgd):
            rec.append(("DBLINK", "SGD:" + sgd))
            st["sgd_links"] += 1

        prov = ["NCBI locus tag %s in assembly GCA_000764455.1; NCBI annotates it only as a "
                "hypothetical protein" % tag]
        if m:
            prov.append("iIsor850 metabolic model gene %s, which supplies its name%s "
                        "(Suthers et al., github.com/maranasgroup/iIsor_memote)"
                        % (tag, " and function" if func_src == "model" else ""))
        if pkp:
            prov.append("UniProt %s of the P. kudriavzevii reference proteome UP000249293 (a "
                        "different strain) is its reciprocal best hit at %s%% identity%s"
                        % (pk["Entry"], pkp["pident"], "" if pk_conf else ", below our confidence cut-off"))
        if scp:
            prov.append("S. cerevisiae %s (UniProt %s) is its reciprocal best hit at %s%% "
                        "identity%s" % (sc["Gene Names (primary)"] or sc["Entry"], sc["Entry"],
                                        scp["pident"], "" if sc_conf else ", below our confidence cut-off"))
        if name_src in ("scer", "pkud") or func_src in ("scer", "pkud") or sgd:
            prov.append("Names, functions and SGD links taken from those orthologues are "
                        "inferred from sequence similarity, not measured in SD108")
        rec.append(("GENE-COMMENT", ". ".join(prov) + "."))
        by_scaffold[g["scaffold"]].append(rec)
        st["genes"] += 1

    # --- write package: one .pf and .fsa per scaffold that has genes
    stem = lambda sc: sc.replace(".", "_")
    for scaf, recs in by_scaffold.items():
        with open(os.path.join(args.outdir, "%s.pf" % stem(scaf)), "w") as fh:
            for rec in recs:
                for k, v in rec:
                    fh.write("%s\t%s\n" % (k, v))
                fh.write("//\n")
        with open(os.path.join(args.outdir, "%s.fsa" % stem(scaf)), "w") as fh:
            s = seqs[scaf]
            fh.write(">%s\n" % scaf)
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    with open(os.path.join(args.outdir, "genetic-elements.dat"), "w") as fh:
        for scaf in sorted(by_scaffold):
            for k, v in [("ID", stem(scaf).upper()), ("NAME", scaf), ("TYPE", ":CONTIG"),
                         ("CIRCULAR?", "N"), ("ANNOT-FILE", "%s.pf" % stem(scaf)),
                         ("SEQ-FILE", "%s.fsa" % stem(scaf)), ("CODON-TABLE", "1")]:
                fh.write("%s\t%s\n" % (k, v))
            fh.write("//\n")
    with open(os.path.join(args.outdir, "organism-params.dat"), "w") as fh:
        for k, v in [("ID", "SD108"), ("STORAGE", "FILE"),
                     ("NAME", "Issatchenkia orientalis"), ("ABBREV-NAME", "I. orientalis"),
                     ("STRAIN", "SD108"), ("NCBI-TAXON-ID", "4909"), ("RANK", "strain"),
                     ("DOMAIN", "TAX-2759"), ("CREATE?", "t"), ("PRIVATE?", "NIL"),
                     ("REFERENCE-DB", "MetaCyc")]:
            fh.write("%s\t%s\n" % (k, v))

    with open("out/sd108_ec_changes.tsv", "w") as fh:
        fh.write("locus_tag\tname\told_ec\tnew_ec\n")
        for row in ec_changes:
            fh.write("\t".join(row) + "\n")

    print("wrote %s: %d scaffolds with genes (of %d), %d genes"
          % (args.outdir, len(by_scaffold), len(seqs), st["genes"]))
    for k in sorted(st):
        print("  %-24s %d" % (k, st[k]))
    print("  EC changes written to out/sd108_ec_changes.tsv (%d)" % len(ec_changes))


if __name__ == "__main__":
    main()
