#!/usr/bin/env python3
"""Check which UniProt accessions in an SBML metabolic model are still live.

Models carry UniProt accessions captured when they were built. TrEMBL entries
are deleted when their source proteome is redundant or withdrawn, so an old
model's accessions can silently rot. Any plan to pair model genes to a PGDB
through UniProt depends on these still resolving, so measure it before relying
on it.

Usage:
    python3 check_model_uniprot.py iIsor850.xml -o out/uniprot_status.tsv
"""
import argparse, json, re, sys, time, urllib.request

API = "https://rest.uniprot.org/uniprotkb/accessions"


def fetch(accs):
    url = "%s?accessions=%s&fields=accession,id,protein_name,organism_name" % (
        API, ",".join(accs))
    with urllib.request.urlopen(url, timeout=90) as fh:
        return json.load(fh)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sbml")
    ap.add_argument("-o", "--out", required=True)
    args = ap.parse_args()

    text = open(args.sbml, encoding="latin-1").read()
    pairs = re.findall(
        r'<fbc:geneProduct [^>]*fbc:label="([^"]+)"(.*?)</fbc:geneProduct>',
        text, re.S)
    gene_acc = {}
    for label, body in pairs:
        m = re.search(r"identifiers\.org/uniprot/([A-Z0-9]+)", body)
        if m:
            gene_acc[label] = m.group(1)
    print("gene products with a UniProt accession: %d" % len(gene_acc))

    live, info = set(), {}
    accs = sorted(set(gene_acc.values()))
    for i in range(0, len(accs), 90):
        chunk = accs[i:i + 90]
        data = fetch(chunk)
        for e in data.get("results", []):
            a = e.get("primaryAccession")
            live.add(a)
            info[a] = (e.get("uniProtkbId", ""),
                       (e.get("organism") or {}).get("scientificName", ""))
        time.sleep(0.4)

    with open(args.out, "w") as fh:
        fh.write("gene\taccession\tstatus\tuniprot_id\torganism\n")
        for g, a in sorted(gene_acc.items()):
            st = "live" if a in live else "deleted_or_missing"
            uid, org = info.get(a, ("", ""))
            fh.write("%s\t%s\t%s\t%s\t%s\n" % (g, a, st, uid, org))

    n_live = sum(1 for a in gene_acc.values() if a in live)
    print("distinct accessions : %d" % len(accs))
    print("still live          : %d" % len(live))
    print("genes resolving     : %d / %d (%.1f%%)" %
          (n_live, len(gene_acc), 100.0 * n_live / max(1, len(gene_acc))))
    orgs = {}
    for a in live:
        orgs[info[a][1]] = orgs.get(info[a][1], 0) + 1
    print("organisms on live entries:", dict(sorted(orgs.items(), key=lambda x: -x[1])[:5]))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
