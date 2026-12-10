#!/usr/bin/env python3
"""Build the two researcher review queues: uncertain gene-ID calls, one row per decision.

Same shape as out/ifo0880_transport_review.tsv -- evidence on the left, an empty DECISION column
on the right, sorted so the rows that matter come first.

  out/rt_li2026_id_review.tsv    Li 2026 Rt proteomics accessions whose gene ID we could not
                                 confirm against the JGI gene models
  out/io_iisor850_pair_review.tsv  iIsor850 model genes whose SD108 <-> Isori2 protein pairing is
                                 not a confident reciprocal best hit

Priority is driven by consequence, not by how uncertain a row is. An unresolved accession that
carries no measurements changes nothing if it stays unresolved, so it sorts last; a row that would
put real numbers on the wrong gene sorts first.

Run from cabbi_biocyc/:  python3 scripts/review_queue.py
"""
import csv, os, sys

LI = "out/rt_li2026_to_jgi.tsv"
IO = "out/io_iisor850_to_isori2cyc.tsv"
XLSX = "ref/li2026/Li_et_al_Protein_Abundance_2026.xlsx"
RBH = "out/rt_jgi_uniprot_rbh.tsv"
LI_OUT = "review/rt_li2026_id_review.tsv"
IO_OUT = "review/io_iisor850_pair_review.tsv"

DECISION, NOTES = "DECISION", "RESEARCHER NOTES"


def quantified_accessions():
    """UniProt accessions in the Li Rt sheet that actually carry numbers."""
    try:
        import openpyxl
    except ImportError:
        print("openpyxl not installed: cannot tell which accessions carry data.", file=sys.stderr)
        return None
    ws = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)["Table 4a. abs_prot_Rt"]
    rows = list(ws.iter_rows(values_only=True))
    # row 0 unit, row 1 TMT channels, row 2 header ("Entry", "Gene ID", samples...), data from 3
    out = set()
    for r in rows[3:]:
        if r[0] and any(isinstance(v, (int, float)) for v in r[2:]):
            out.add(str(r[0]).strip())
    return out


def resolve(acc, row, seq):
    """Where the protein sequences settle a disagreement, say so instead of asking a researcher."""
    hit = seq.get(acc)
    if not hit or row["status"] != "disagree":
        return ""
    try:
        pid, ca, cb = float(hit["pident"]), float(hit["a_cov"]), float(hit["b_cov"])
    except (TypeError, ValueError):
        return ""
    if pid >= 99 and ca >= 0.99 and cb >= 0.99:
        return ("SETTLED by sequence: JGI %s is the same protein (%.1f%% identity over the full "
                "length of both). The paper's ID %s is a different gene. Use %s."
                % (hit["a_id"], pid, row["li2026_gene_id"], hit["a_id"]))
    return "sequence pairing gives JGI %s at %.1f%% identity" % (hit["a_id"], pid)


def write(path, rows, cols):
    with open(path, "w", newline="") as o:
        w = csv.DictWriter(o, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sequence_evidence():
    """UniProt accession -> the confident reciprocal best hit for it, if there is one."""
    out = {}
    if not os.path.exists(RBH):
        return out
    for r in csv.DictReader(open(RBH), delimiter="\t"):
        if r["class"] == "RBH" and r["confident"] == "yes":
            out[r["b_id"]] = r
    return out


def li_queue():
    quant = quantified_accessions()
    seq = sequence_evidence()
    why = {
        "disagree": "the paper's gene ID and our sequence pairing point at DIFFERENT JGI genes",
        "paper_id_only": "the paper gives a gene ID we could not confirm by sequence",
        "unresolved": "neither the paper's ID nor sequence pairing gave a JGI gene",
        "rescued_by_pairing": "the paper's ID was unusable; sequence pairing supplied one",
    }
    rank = {"disagree": 0, "paper_id_only": 1, "unresolved": 2, "rescued_by_pairing": 3}
    rows = []
    for r in csv.DictReader(open(LI), delimiter="\t"):
        if r["status"] == "agree":
            continue
        acc = r["uniprot"].strip()
        has = "" if quant is None else ("yes" if acc in quant else "no")
        rows.append({
            "uniprot": acc,
            "paper_gene_id": r["li2026_gene_id"],
            "jgi_protein_id_by_sequence": r["jgi_protein_id_by_rbh"],
            "status": r["status"],
            "carries_measurements": has,
            "why_it_needs_a_look": why.get(r["status"], ""),
            "sequence_evidence": resolve(acc, r, seq),
            "consequence": ("measurements would be attributed to the wrong gene"
                            if r["status"] == "disagree" else
                            "measurements are left off the gene page" if has == "yes" else
                            "nothing is lost: this accession has no measurements"),
            DECISION: "", NOTES: "",
        })
    rows.sort(key=lambda r: (rank.get(r["status"], 9), r["carries_measurements"] != "yes",
                             r["uniprot"]))
    write(LI_OUT, rows, list(rows[0].keys()))
    return rows


def io_queue():
    why = {
        "no counterpart in Isori2": "no SD108 protein matched this model gene at all",
        "review: paralogue": "the best match is not reciprocal, so a paralogue may have been picked",
        "review: partial/short model": "reciprocal best hit, but the alignment covers too little "
                                       "of one or both proteins",
    }
    rank = {"no counterpart in Isori2": 0, "review: paralogue": 1,
            "review: partial/short model": 2}
    rows = []
    for r in csv.DictReader(open(IO), delimiter="\t"):
        act = r["suggested_action"]
        if act == "load":
            continue
        rows.append({
            "model_gene": r["model_gene"],
            "uniprot": r["uniprot"],
            "sd108_protein_id": r["isori2_protein_id"],
            "isori2cyc_frame": r["isori2cyc_frame"],
            "pair_class": r["pair_class"],
            "percent_identity": r["pident"],
            "coverage_sd108": r["sd108_cov"],
            "coverage_isori2": r["isori2_cov"],
            "suggested_action": act,
            "why_it_needs_a_look": why.get(act, ""),
            DECISION: "", NOTES: "",
        })

    def pid(r):
        try:
            return float(r["percent_identity"])
        except (TypeError, ValueError):
            return -1.0

    rows.sort(key=lambda r: (rank.get(r["suggested_action"], 9), pid(r)))
    write(IO_OUT, rows, list(rows[0].keys()))
    return rows


def main():
    for p in (LI, IO):
        if not os.path.exists(p):
            sys.exit("%s not found." % p)

    li = li_queue()
    print("%s  %d rows" % (LI_OUT, len(li)))
    for s in ("disagree", "paper_id_only", "unresolved", "rescued_by_pairing"):
        n = [r for r in li if r["status"] == s]
        if n:
            print("    %-20s %3d  (%d carry measurements)"
                  % (s, len(n), sum(1 for r in n if r["carries_measurements"] == "yes")))

    io = io_queue()
    print("%s  %d rows" % (IO_OUT, len(io)))
    for s in ("no counterpart in Isori2", "review: paralogue", "review: partial/short model"):
        n = sum(1 for r in io if r["suggested_action"] == s)
        if n:
            print("    %-30s %3d" % (s, n))

    real = sum(1 for r in li if r["carries_measurements"] == "yes" or r["status"] == "disagree")
    print("\nRows that change something if answered: %d of %d in the Rt queue, all %d in the Io queue."
          % (real, len(li), len(io)))


if __name__ == "__main__":
    main()
