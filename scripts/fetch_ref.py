#!/usr/bin/env python3
"""Refill ref/ from public sources.

ref/ is ~170 MB of downloaded source data and is deliberately not tracked by git. This script
re-downloads everything that is publicly fetchable, and reports clearly on the pieces that are not.

    python3 scripts/fetch_ref.py --check     report what is present and what is missing
    python3 scripts/fetch_ref.py             download everything missing
    python3 scripts/fetch_ref.py --force     re-download even if present

Four sources cannot be fetched automatically: two journal supplementary files and two Illinois
Data Bank deposits. They are reported with the page to get them from. Everything else -- NCBI
assemblies, UniProt proteomes, the iIsor850 model, the Rao lab RNA-seq -- comes down without
intervention.

Nothing here is destructive: existing files are left alone unless --force is passed.
"""

import argparse
import io
import json
import os
import ssl
import sys
import urllib.error
import urllib.parse
import urllib.request
import zipfile

REF = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ref")
UA = "cabbi-biocyc-fetch/1.0 (research data management; stdlib urllib)"
TIMEOUT = 300

# UniProt column sets, in order. These produce the exact TSV headers the build scripts read by
# name -- changing either list changes the header and breaks the script that consumes it.
#
# ANNOT is for annotation transfer (build_sd108_input.py).
# XREFS is for cross-references (the Rt UniProt link set).
# Note the Rhea field is "rhea". Both "xref_rhea" and "xref_rhea_full" are rejected with a
# bare HTTP 400 -- UniProt renamed it. The authoritative list is at
# https://rest.uniprot.org/configure/uniprotkb/result-fields
UNIPROT_ANNOT = "accession,protein_name,gene_primary,gene_oln,ec,go_id,xref_sgd,length,reviewed"
UNIPROT_XREFS = "accession,reviewed,protein_name,gene_names,ec,rhea,xref_kegg,organism_name"

# --- what belongs in ref/ -------------------------------------------------------------------
# Each entry: folder, description, and how to get it.

NCBI_ASSEMBLIES = [
    # (folder, accession, subdir, include types, a file that proves it worked)
    ("ncbi_rt", "GCA_000988875.2", "",
     "GENOME_FASTA,PROT_FASTA,GENOME_GFF",
     "ncbi_dataset/data/GCA_000988875.2/genomic.gff"),
    ("ncbi_io", "GCA_000764455.1", "",
     "PROT_FASTA,GENOME_GFF",
     "ncbi_dataset/data/GCA_000764455.1/genomic.gff"),
    ("ncbi_io", "GCA_000764455.1", "sd108_genome",
     "GENOME_FASTA",
     "ncbi_dataset/data/GCA_000764455.1/GCA_000764455.1_ASM76445v1_genomic.fna"),
    ("ncbi_yl", "GCA_029531965.1", "",
     "GENOME_FASTA,PROT_FASTA,GENOME_GFF",
     "ncbi_dataset/data/GCA_029531965.1/genomic.gff"),
]

UNIPROT_PROTEOMES = [
    # (folder, proteome id, output filename, format, field set, what it is)
    # The Rt proteome is used two ways: the sequences, for matching by sequence rather than by
    # accession (its accessions for our gene models were deleted), and the cross-reference table.
    ("uniprot_rt", "UP000199069", "UP000199069.fasta", "fasta", None,
     "R. toruloides proteome sequences"),
    ("uniprot_rt", "UP000199069", "UP000199069_xrefs.tsv", "tsv", UNIPROT_XREFS,
     "R. toruloides cross-references (KEGG, Rhea, EC)"),
    ("uniprot_io", "UP000249293", "UP000249293.tsv", "tsv", UNIPROT_ANNOT,
     "P. kudriavzevii -- stands in for SD108, whose own proteome was withdrawn"),
    ("uniprot_io", "UP000002311", "UP000002311.tsv", "tsv", UNIPROT_ANNOT,
     "S. cerevisiae reference proteome"),
]

GITHUB_FILES = [
    # (folder, repo, basename to find anywhere in the tree)
    ("iisor850", "maranasgroup/iIsor_memote", "iIsor850.xml"),
    ("rt88_growth", "raogroupuiuc/rt88_growth", "CPM_normalized_log2.txt"),
    ("rt88_growth", "raogroupuiuc/rt88_growth", "out_conts_new.txt"),
]

MANUAL = [
    ("shen2024", "TableS10c_AbsProtIoSC108.csv",
     "Shen 2024 absolute protein abundance in I. orientalis SD108",
     "Illinois Data Bank doi:10.13012/B2IDB-7981190_V1 (CC BY). The site serves files to a browser "
     "only, so these are downloaded by hand; see scripts/shen_omics.py"),
    ("shen2024", "TableS11b_RelProtIo.csv",
     "Shen 2024 relative protein, I. orientalis",
     "the same deposit"),
    ("shen2024", "TableS11d_RelProtIoResp.csv",
     "Shen 2024 relative protein, respiratory",
     "the same deposit"),
    ("shen2024", "Fig3a_MetabolicFluxYeasts.csv",
     "Shen 2024 central-carbon flux",
     "the same deposit"),
    ("dubinkina2024", "TableS2_TPM.xlsx",
     "Dubinkina 2024 Table S2 -- TPM expression, 5,142 genes x 123 samples (27 of them SD108)",
     "PMC10783018 supplementary files; also fetchable from the Europe PMC supplementaryFiles endpoint"),
    ("dubinkina2024", "Pickud1_GeneCatalog_proteins_20181128.aa.fasta.gz",
     "JGI Mycocosm Pickud1 proteins -- the bridge from Table S2's gene IDs to SD108 genes",
     "https://mycocosm.jgi.doe.gov/Pickud1/ -> Download -> filtered proteins (JGI account needed)"),
    ("li2026", "Li_et_al_Protein_Abundance_2026.xlsx",
     "Li et al. 2026 proteomics supplement (R. toruloides and Y. lipolytica)",
     "Metab Eng 93 (Jan 2026), PMID 40850368, doi:10.1016/j.ymben.2025.08.010 -- supplementary files"),
    ("cao2022_tal", "TableS1a_TargetsDNASeqPrimers.txt",
     "Cao 2022 TAL target genes and primers",
     "Cao et al. 2022, Biotechnol Bioeng, doi:10.1002/bit.28159 -- supplementary Table S1a, saved as text"),
    ("cao2022_tal", "TableS1b_TargetsDNASeqN20.txt",
     "Cao 2022 sgRNA (N20) sequences",
     "the same paper's supplementary Table S1b, saved as text"),
    ("zhao_sites", "",
     "Xu et al. 2025 integration sites, Tables S2-S4",
     "Illinois Data Bank deposit IDB-4854964 -- https://databank.illinois.edu"),
    ("jagtap2021_idb", "KeyGenes.csv",
     "Jagtap 2021 key genes",
     "the Jagtap 2021 Illinois Data Bank deposit"),
]


def opener():
    ctx = ssl.create_default_context()
    return urllib.request.build_opener(urllib.request.HTTPSHandler(context=ctx))


def get(url, accept=None):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    if accept:
        req.add_header("Accept", accept)
    with opener().open(req, timeout=TIMEOUT) as r:
        return r.read()


def human(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return "%.0f %s" % (n, unit) if unit != "B" else "%d B" % n
        n /= 1024.0


def present(path):
    return os.path.exists(path) and os.path.getsize(path) > 0


# --- fetchers -------------------------------------------------------------------------------

def fetch_ncbi(folder, accession, subdir, include, proof, force):
    base = os.path.join(REF, folder, subdir) if subdir else os.path.join(REF, folder)
    target = os.path.join(base, proof)
    if present(target) and not force:
        return "have", os.path.getsize(target)
    url = (
        "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/"
        + urllib.parse.quote(accession)
        + "/download?include_annotation_type="
        + urllib.parse.quote(include)
    )
    blob = get(url)
    os.makedirs(base, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        z.extractall(base)
    if not present(target):
        inner = [n for n in zipfile.ZipFile(io.BytesIO(blob)).namelist() if not n.endswith("/")]
        raise RuntimeError(
            "downloaded %s but %s is missing. Archive held: %s"
            % (accession, proof, ", ".join(inner[:6]) or "nothing")
        )
    return "fetched", len(blob)


def fetch_uniprot(folder, proteome, fname, fmt, fields, force):
    base = os.path.join(REF, folder)
    target = os.path.join(base, fname)
    if present(target) and not force:
        return "have", os.path.getsize(target)
    url = (
        "https://rest.uniprot.org/uniprotkb/stream?query="
        + urllib.parse.quote("(proteome:%s)" % proteome)
        + "&format=" + fmt
        + ("&fields=" + fields if fields else "")
    )
    blob = get(url)
    entries = blob.count(b"\n>") + 1 if fmt == "fasta" and blob[:1] == b">" else blob.count(b"\n") - 1
    if entries < 1:
        raise RuntimeError(
            "%s returned no entries. A proteome can be withdrawn -- UP000029867 was, which is why "
            "SD108 annotation comes from a related strain. Check the accession on uniprot.org "
            "before assuming this is a network problem." % proteome
        )
    os.makedirs(base, exist_ok=True)
    with open(target, "wb") as fh:
        fh.write(blob)
    return "fetched (%d entries)" % entries, len(blob)


def github_tree(repo):
    data = json.loads(get("https://api.github.com/repos/%s/git/trees/HEAD?recursive=1" % repo,
                          accept="application/vnd.github+json"))
    if "tree" not in data:
        raise RuntimeError("GitHub gave no file tree for %s: %s"
                           % (repo, str(data.get("message", data))[:100]))
    return [t["path"] for t in data["tree"] if t.get("type") == "blob"]


def fetch_github(folder, repo, basename, force, _cache={}):
    base = os.path.join(REF, folder)
    target = os.path.join(base, basename)
    if present(target) and not force:
        return "have", os.path.getsize(target)
    if repo not in _cache:
        _cache[repo] = github_tree(repo)
    hits = [p for p in _cache[repo] if os.path.basename(p) == basename]
    if not hits:
        raise RuntimeError(
            "%s is not in %s any more. The repository may have been reorganised; "
            "look for it at https://github.com/%s" % (basename, repo, repo)
        )
    path = sorted(hits, key=len)[0]
    blob = get("https://raw.githubusercontent.com/%s/HEAD/%s"
               % (repo, urllib.parse.quote(path)))
    os.makedirs(base, exist_ok=True)
    with open(target, "wb") as fh:
        fh.write(blob)
    return "fetched (%s)" % path, len(blob)


# --- main -----------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="report only, download nothing")
    ap.add_argument("--force", action="store_true", help="re-download even if present")
    args = ap.parse_args()

    jobs = []
    for folder, acc, sub, inc, proof in NCBI_ASSEMBLIES:
        where = os.path.join(folder, sub) if sub else folder
        jobs.append((where, acc, lambda f=folder, a=acc, s=sub, i=inc, p=proof:
                     fetch_ncbi(f, a, s, i, p, args.force),
                     os.path.join(REF, where, proof)))
    for folder, prot, fname, fmt, fields, what in UNIPROT_PROTEOMES:
        jobs.append((folder, "%s -- %s" % (fname, what),
                     lambda f=folder, p=prot, n=fname, m=fmt, fl=fields:
                     fetch_uniprot(f, p, n, m, fl, args.force),
                     os.path.join(REF, folder, fname)))
    for folder, repo, name in GITHUB_FILES:
        jobs.append((folder, "%s from %s" % (name, repo),
                     lambda f=folder, r=repo, n=name: fetch_github(f, r, n, args.force),
                     os.path.join(REF, folder, name)))

    if args.check:
        print("Automatically fetchable:\n")
        missing = 0
        for where, what, _, proof in jobs:
            ok = present(proof)
            missing += 0 if ok else 1
            print("  %-4s %-22s %s" % ("have" if ok else "MISS", where, what))
        print("\nManual -- these cannot be downloaded without a browser:\n")
        for folder, fname, what, source in MANUAL:
            p = os.path.join(REF, folder, fname) if fname else os.path.join(REF, folder)
            ok = present(p) or (not fname and os.path.isdir(p) and os.listdir(p))
            print("  %-4s %-22s %s" % ("have" if ok else "MISS", folder, what))
            if not ok:
                print("       get it from: %s" % source)
        print("\n%d of %d automatic sources missing." % (missing, len(jobs)))
        return 0

    total = 0
    failed = []
    for where, what, fn, _ in jobs:
        sys.stdout.write("  %-22s %-52s " % (where, what[:52]))
        sys.stdout.flush()
        try:
            status, n = fn()
            total += n if status != "have" else 0
            print("%s%s" % (status, "" if status == "have" else ", " + human(n)))
        except (urllib.error.URLError, urllib.error.HTTPError, RuntimeError,
                zipfile.BadZipFile, json.JSONDecodeError) as e:
            print("FAILED")
            failed.append((where, what, str(e)))

    print("\nDownloaded %s." % human(total))

    if failed:
        print("\n%d source(s) failed:" % len(failed))
        for where, what, err in failed:
            print("  %s -- %s\n    %s" % (where, what, err))

    outstanding = [(f, n, w, s) for f, n, w, s in MANUAL
                   if not (present(os.path.join(REF, f, n)) if n
                           else os.path.isdir(os.path.join(REF, f)) and os.listdir(os.path.join(REF, f)))]
    if outstanding:
        print("\nStill needed, by hand -- these are journal supplements and data-bank deposits\n"
              "that have no public download URL:\n")
        for folder, fname, what, source in outstanding:
            print("  ref/%s/%s" % (folder, fname))
            print("    %s" % what)
            print("    from: %s\n" % source)

    print("Provenance for every folder is recorded in ref/README.md.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
