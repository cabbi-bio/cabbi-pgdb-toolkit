#!/usr/bin/env python3
"""Gene names and KOG functional categories from the Maranas group's 2026 model repositories.

Two separate jobs, two separate batches, because they target two different databases.

IFO0880 (from rtRBA, Mooney et al. 2026, PMID 41338332):
  - 3 gene names. The paper says it so plainly that it is worth quoting: the update
    "include[s] three genes omitted from iRhto1108C (LOT6, GRX1 and COQ4)". All three still
    carry a `jgi.p|Rhoto_IFO0880_4|N` placeholder name in our database.
  - alternative S. cerevisiae orthologue names, as SYNONYMS not corrections. Where the model
    says CDC19 and we say PYK1, both are right -- they are the same gene under two naming
    conventions, and a reader searching either should find it.
  - KOG functional categories. **These are not Mooney's work.** They come from the JGI
    Mycocosm annotation of IFO0880 and are merely carried in the model's gene table; the word
    "KOG" does not appear in the paper. The comment says so. The citation points at Mooney
    because that supplementary file is where a reader can go and check.

SD108 (from pkRBA, github.com/maranasgroup/pkRBA, no paper known):
  - gene names for genes the iIsor850 model we built from did not cover.

Both batches obey the two house naming rules that IFO0880Cyc and SD108Cyc were cleaned to:
  comma-joined names   "ATO2,ADY2" is two names stuck together: the first becomes the name,
                       the rest become synonyms. A comma name ending in a bare number
                       (ADE5,7 / DUR1,2) is one real gene name and stays whole.
  duplicate names      a name may sit on only one gene page. Where several genes claim one
                       name, the lowest locus tag keeps it and the others keep their locus
                       tag as the name and the contested name as a synonym, so nothing
                       becomes unfindable and no two pages claim the same thing.

Nothing here invents a name. Every value comes from a file in ref/, and every row records
which one.

usage (from cabbi_biocyc/):
  python3 scripts/mooney_kog.py ifo0880
  python3 scripts/mooney_kog.py sd108
  python3 scripts/mooney_kog.py both
"""
import collections
import csv
import datetime
import glob
import json
import os
import re
import sys

MOONEY_PMID = "41338332"
SCVSRT = "ref/mooney2026/SCvsRT.xlsx"
COGFUN = "ref/mooney2026/cog_functional_categories.tab"
PKRBA = "ref/pkrba/iPickudri866.json"
IISOR = "ref/iisor850/iIsor850.xml"
RT_PKG = "build/ifo0880"
IO_PKG = "build/sd108"
RT_EDITS = "registry/gene_edits_ifo0880.tsv"
IO_FIXES = "registry/sd108_name_fixes.tsv"
REAL_COMMA = re.compile(r",\d+$")      # ADE5,7 and friends: one real name, leave it alone


# ---------------------------------------------------------------- shared helpers

def lq(s):
    assert all(ord(c) < 128 for c in s), "non-ASCII text: %r" % s
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def package_names(pkg):
    """locus tag / PID -> NAME, as PathoLogic was given it."""
    out = {}
    for p in sorted(glob.glob(os.path.join(pkg, "*.pf"))):
        gid = None
        for line in open(p, errors="replace"):
            if line.startswith("ID\t"):
                gid = line.split("\t", 1)[1].strip()
            elif line.startswith("NAME\t") and gid:
                out[gid] = line.split("\t", 1)[1].strip()
            elif line.startswith("//"):
                gid = None
    return out


def is_placeholder(name, gid):
    return (not name) or name == gid or name.startswith("jgi.p|") or name.startswith("JL09_g")


def split_comma(name):
    """('ATO2', ['ADY2']) -- or (name, []) when the comma is part of one real name."""
    if "," not in name or REAL_COMMA.search(name):
        return name, []
    parts = [p.strip() for p in name.split(",") if p.strip()]
    return parts[0], parts[1:]


def kog_table():
    """one-letter COG/KOG functional category -> its description, straight from NCBI."""
    out = {}
    for line in open(COGFUN):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and len(f[0]) == 1:
            out[f[0]] = f[2].strip()
    assert len(out) > 20, "COG category table looks wrong: %d entries" % len(out)
    return out


def rt_genes_sheet():
    """the rt-genes sheet of SCvsRT.xlsx, as a list of dicts."""
    from openpyxl import load_workbook
    wb = load_workbook(SCVSRT, read_only=True, data_only=True)
    ws = wb["rt-genes"]
    rows = [r for r in ws.iter_rows(values_only=True)]
    wb.close()
    hdr = [str(c).strip() if c is not None else "" for c in rows[2]]
    return [{h: v for h, v in zip(hdr, r) if h} for r in rows[3:]]


def filled(v):
    s = str(v or "").strip()
    return "" if s.lower() in ("", "none", "nan", "#name?", "#ref!", "#n/a", "unassigned") else s


# ---------------------------------------------------------------- IFO0880

def ifo0880():
    pkg = package_names(RT_PKG)

    # names already applied after the build, so we compare against what is live, not the package
    live = dict(pkg)
    applied_syn = collections.defaultdict(set)
    for r in csv.DictReader(open(RT_EDITS), delimiter="\t"):
        a = (r.get("action") or "").strip().lower()
        if r.get("status") != "apply":
            continue
        if a == "name":
            live[r["gene_id"]] = (r.get("value") or "").strip()
        elif a == "synonym":
            applied_syn[r["gene_id"]].add((r.get("value") or "").strip())

    taken = {}                      # NAME -> the gene that holds it
    for g, n in live.items():
        if not is_placeholder(n, g):
            taken.setdefault(n, g)

    kog = kog_table()
    rows = []

    def add(gid, action, value, why, status="apply"):
        rows.append(dict(gene_id=gid, current_name=live.get(gid, ""), action=action,
                         value=value, pmid=MOONEY_PMID, source="Mooney 2026 SCvsRT.xlsx, rt-genes",
                         status=status, why=why))

    n_name = n_syn = n_kog = n_skip = 0
    for r in rt_genes_sheet():
        m = re.fullmatch(r"RT0*(\d+)", str(r.get("protein_id") or ""))
        if not m:
            continue
        gid = "PID_" + m.group(1)
        if gid not in pkg:
            continue

        model_name = filled(r.get("name"))
        if model_name:
            head, rest = split_comma(model_name)
            cur = live.get(gid, "")
            if is_placeholder(cur, gid):
                # the gene has no real name: give it one, unless another gene holds it
                if head in taken and taken[head] != gid:
                    add(gid, "synonym", head,
                        "name %s is already on %s; kept searchable here" % (head, taken[head]))
                    n_syn += 1
                else:
                    add(gid, "name", head, "gene still carried a jgi.p| placeholder name")
                    taken[head] = gid
                    n_name += 1
            elif head != cur and head not in applied_syn.get(gid, ()):
                # we already have a name; the model's is an alternative, not a correction
                add(gid, "synonym", head,
                    "alternative S. cerevisiae orthologue name; ours is %s" % cur)
                n_syn += 1
            for extra in rest:
                if extra != live.get(gid) and extra not in applied_syn.get(gid, ()):
                    add(gid, "synonym", extra, "second half of the model name %r" % model_name)
                    n_syn += 1

        letters = [c.strip() for c in str(r.get("KOG") or "").split(",") if c.strip()]
        letters = [c for c in letters if len(c) == 1 and c in kog]
        if letters:
            cats = "; ".join(kog[c] for c in letters)
            add(gid, "comment",
                "Functional category (KOG): %s. Assigned in the JGI Mycocosm annotation of "
                "IFO0880 and carried in the gene table of the rtRBA resource-balance model "
                "(Mooney et al. 2026, supplementary file SCvsRT.xlsx), which is where this "
                "was read from." % cats,
                "KOG letter(s) %s" % ",".join(letters))
            n_kog += 1
        elif filled(r.get("KOG")) == "":
            n_skip += 1

    os.makedirs("registry", exist_ok=True)
    out_tsv = "registry/gene_edits_ifo0880_mooney.tsv"
    cols = ["gene_id", "current_name", "action", "value", "pmid", "source", "status", "why"]
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    stamp = datetime.date.today().isoformat()
    out = "out/ifo0880_mooney_kog_%s.lisp" % stamp
    order = {"name": 0, "synonym": 1, "comment": 2}
    use = sorted((r for r in rows if r["status"] == "apply"),
                 key=lambda r: (int(r["gene_id"][4:]), order[r["action"]]))
    with open(out, "w") as fh:
        fh.write(RT_HEAD.replace("@DATE@", stamp).replace("@N@", str(len(use)))
                 .replace("@FILE@", os.path.basename(out)))
        for r in use:
            fh.write("  (%s :%s %s %s)\n" % (lq(r["gene_id"]), r["action"], lq(r["value"]),
                                             lq(r["pmid"])))
        fh.write('))\n\n(format t "~&Loaded ~D IFO0880 edits from Mooney 2026. '
                 'Next: (cabbi-edits) for a dry run.~%" (length *cabbi-edits*))\n')

    print("%s  %d rows" % (out_tsv, len(rows)))
    print("%s  %d edits" % (out, len(use)))
    print("  names given to placeholder genes : %d" % n_name)
    print("  synonyms added                   : %d" % n_syn)
    print("  KOG category comments            : %d" % n_kog)
    print("  genes with no KOG assignment     : %d" % n_skip)


# ---------------------------------------------------------------- SD108

def sd108():
    pkg = package_names(IO_PKG)
    live = dict(pkg)
    try:
        for r in csv.DictReader(open(IO_FIXES), delimiter="\t"):
            if r.get("name_after"):
                live[r["locus_tag"]] = r["name_after"].strip()
    except FileNotFoundError:
        pass

    taken = {}
    for g, n in live.items():
        if not is_placeholder(n, g):
            taken.setdefault(n, g)

    # genes the model we built from already covered
    old = set()
    for m in re.finditer(r'fbc:label="([^"]*)"', open(IISOR).read()):
        t = m.group(1).replace("G_", "")
        old.add("JL09_" + t if re.fullmatch(r"g\d+", t) else t)

    model = json.load(open(PKRBA))
    cand = []
    for g in model["genes"]:
        gid = g["id"]
        gid = "JL09_" + gid if re.fullmatch(r"g\d+", gid) else gid
        nm = (g.get("name") or "").strip()
        if not nm or nm in (gid, g["id"]) or gid in old or gid not in pkg:
            continue
        if not is_placeholder(live.get(gid, ""), gid):
            continue
        cand.append((gid, nm))
    cand.sort(key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0))   # lowest locus tag first

    rows, edits = [], []

    def add(gid, action, value, why):
        rows.append([gid, live.get(gid, ""), action, value, why])
        edits.append((gid, ":" + action, value))

    for gid, nm in cand:
        head, rest = split_comma(nm)
        if head in taken and taken[head] != gid:
            add(gid, "synonym", head,
                "name %s is already on %s; kept searchable here" % (head, taken[head]))
        else:
            add(gid, "name", head, "gene had no name; from iPickudri866")
            taken[head] = gid
        for extra in rest:
            add(gid, "synonym", extra, "second half of the model name %r" % nm)

    out_tsv = "registry/sd108_pkrba_names.tsv"
    with open(out_tsv, "w", newline="") as fh:
        fh.write("locus_tag\tname_before\taction\tvalue\twhy\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    stamp = datetime.date.today().isoformat()
    out = "out/sd108_pkrba_names_%s.lisp" % stamp
    with open(out, "w") as fh:
        fh.write(IO_HEAD.replace("@DATE@", stamp).replace("@N@", str(len(edits)))
                 .replace("@FILE@", os.path.basename(out)))
        for gid, action, value in edits:
            fh.write("  (%s %s %s)\n" % (lq(gid), action, lq(value)))
        fh.write('))\n\n(format t "~&Loaded ~D SD108 name edits from pkRBA. '
                 'Next: (cabbi-edits) for a dry run.~%" (length *cabbi-edits*))\n')

    print("%s  %d rows" % (out_tsv, len(rows)))
    print("%s  %d edits" % (out, len(edits)))
    for r in rows:
        print("   %-14s %-8s %-10s %s" % (r[0], r[2], r[3], r[4]))


RT_HEAD = r''';;; IFO0880: gene names and KOG functional categories from Mooney et al. 2026.
;;; Generated @DATE@ by scripts/mooney_kog.py from registry/gene_edits_ifo0880_mooney.tsv
;;; (@N@ edits). ASCII only. Separate from the main gene-edit batch on purpose: that one is
;;; already applied, and re-running it is not something this should require.
;;;
;;; Run on the server, with the desktop Pathway Tools CLOSED:
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
;;;   pathway-tools -lisp
;;;   (load "/home/a-m/YOUR-NETID/@FILE@")
;;;   (cabbi-edits)                 ; dry run: counts what would change, changes nothing
;;;   (cabbi-show "PID_15038")      ; GRX1, one of the three newly named genes
;;;   (cabbi-edits :apply t)        ; make the changes in memory
;;;   (with-organism (:org-id 'IFO0880) (save-kb))
;;;   :exit
;;;
;;; Nothing is on disk until save-kb returns. Every edit checks first, so re-running is
;;; harmless. Restart the web server afterwards so the running copy picks the changes up.

(in-package :ecocyc)

(defparameter *cabbi-org* 'IFO0880)

(defun cabbi-index ()
  (let ((h (make-hash-table :test 'equal)))
    (dolist (g (get-class-all-instances '|Genes|) h)
      (dolist (v (append (list (string (get-frame-name g)))
                         (list (get-slot-value g 'common-name))
                         (get-slot-values g 'accession-1)
                         (get-slot-values g 'synonyms)))
        (when (stringp v) (pushnew g (gethash v h)))))))

(defun cabbi-do (g action value pmid apply)
  (case action
    (:name
     (let ((old (get-slot-value g 'common-name)))
       (if (equal old value)
           :name-already
           (progn
             (when apply
               (let ((syns (remove value (get-slot-values g 'synonyms) :test #'equal)))
                 (when (and (stringp old) (not (find #\, old))
                            (not (member old syns :test #'equal)))
                   (setq syns (append syns (list old))))
                 (put-slot-values g 'synonyms syns)
                 (put-slot-value g 'common-name value)))
             :name-changed))))
    (:synonym
     (let ((syns (get-slot-values g 'synonyms)))
       (if (or (member value syns :test #'equal)
               (equal value (get-slot-value g 'common-name)))
           :synonym-already
           (progn
             (when apply (put-slot-values g 'synonyms (append syns (list value))))
             :synonym-added))))
    (:comment
     (let ((old (get-slot-value g 'comment))
           (text (if pmid (format nil "~A |CITS: [~A]|" value pmid) value)))
       (if (and (stringp old) (search "Functional category (KOG)" old))
           :comment-already
           (progn
             (when apply
               (put-slot-value g 'comment
                               (if (and (stringp old) (> (length old) 0))
                                   (format nil "~A~%~%~A" old text)
                                   text))
               (when pmid
                 (let ((c (format nil "[~A]" pmid))
                       (cits (get-slot-values g 'citations)))
                   (unless (member c cits :test #'equal)
                     (put-slot-values g 'citations (append cits (list c)))))))
             :comment-added))))
    (t :unknown-action)))

(defun cabbi-edits (&key apply)
  (with-organism (:org-id *cabbi-org*)
    (let ((idx (cabbi-index)) (counts nil) (problems nil))
      (dolist (e *cabbi-edits*)
        (destructuring-bind (id action value pmid) e
          (let ((hits (gethash id idx)))
            (if (/= (length hits) 1)
                (pushnew (list id (length hits)) problems :test #'equal)
                (let* ((r (cabbi-do (first hits) action value pmid apply))
                       (cell (assoc r counts)))
                  (if cell (incf (cdr cell)) (push (cons r 1) counts)))))))
      (format t "~&~:[DRY RUN - nothing was changed~;APPLIED in memory - now save with (with-organism (:org-id 'IFO0880) (save-kb))~]~%" apply)
      (dolist (c (reverse counts)) (format t "  ~A: ~D~%" (car c) (cdr c)))
      (format t "  gene IDs not found (0) or ambiguous (>1): ~D~@[ e.g. ~S~]~%"
              (length problems) (subseq problems 0 (min 10 (length problems))))
      (values))))

(defun cabbi-show (id)
  (with-organism (:org-id *cabbi-org*)
    (dolist (g (gethash id (cabbi-index)) (values))
      (format t "~&~A~%  name: ~S~%  synonyms: ~S~%  citations: ~S~%  comment: ~A~%"
              (get-frame-name g) (get-slot-value g 'common-name)
              (get-slot-values g 'synonyms) (get-slot-values g 'citations)
              (get-slot-value g 'comment)))))

(defparameter *cabbi-edits* '(
'''

IO_HEAD = r''';;; SD108: gene names from the pkRBA model iPickudri866, which updates the iIsor850
;;; model SD108Cyc was built from. Generated @DATE@ by scripts/mooney_kog.py from
;;; registry/sd108_pkrba_names.tsv (@N@ edits). ASCII only.
;;;
;;; Source: github.com/maranasgroup/pkRBA, build_model/input/non-decomp/iPickudri866.json.
;;; No publication is known for it yet, so these edits carry no citation.
;;;
;;; Run on the server:
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
;;;   pathway-tools -lisp
;;;   (load "/home/a-m/YOUR-NETID/@FILE@")
;;;   (cabbi-edits)                 ; dry run: counts what would change, changes nothing
;;;   (cabbi-show "JL09_g191")
;;;   (cabbi-edits :apply t)        ; make the changes in memory
;;;   (with-organism (:org-id 'SD108) (save-kb))
;;;   :exit
;;;
;;; Genes resolve through an index over frame name, common-name, accession-1 and synonyms,
;;; so the mixed-case locus tags below are found even though PathoLogic upcased the frame IDs.

(in-package :ecocyc)

(defparameter *cabbi-org* 'SD108)

(defun cabbi-index ()
  (let ((h (make-hash-table :test 'equal)))
    (dolist (g (get-class-all-instances '|Genes|) h)
      (dolist (v (append (list (string (get-frame-name g)))
                         (list (get-slot-value g 'common-name))
                         (get-slot-values g 'accession-1)
                         (get-slot-values g 'synonyms)))
        (when (stringp v) (pushnew g (gethash v h)))))))

(defun cabbi-do (g action value apply)
  (case action
    (:name
     (let ((old (get-slot-value g 'common-name)))
       (if (equal old value)
           :name-already
           (progn
             (when apply
               (let ((syns (remove value (get-slot-values g 'synonyms) :test #'equal)))
                 (when (and (stringp old) (not (find #\, old))
                            (not (member old syns :test #'equal)))
                   (setq syns (append syns (list old))))
                 (put-slot-values g 'synonyms syns)
                 (put-slot-value g 'common-name value)))
             :name-changed))))
    (:synonym
     (let ((syns (get-slot-values g 'synonyms)))
       (if (or (member value syns :test #'equal)
               (equal value (get-slot-value g 'common-name)))
           :synonym-already
           (progn
             (when apply (put-slot-values g 'synonyms (append syns (list value))))
             :synonym-added))))
    (t :unknown-action)))

(defun cabbi-edits (&key apply)
  (with-organism (:org-id *cabbi-org*)
    (let ((idx (cabbi-index)) (counts nil) (problems nil))
      (dolist (e *cabbi-edits*)
        (destructuring-bind (id action value) e
          (let ((hits (gethash id idx)))
            (if (/= (length hits) 1)
                (pushnew (list id (length hits)) problems :test #'equal)
                (let* ((r (cabbi-do (first hits) action value apply))
                       (cell (assoc r counts)))
                  (if cell (incf (cdr cell)) (push (cons r 1) counts)))))))
      (format t "~&~:[DRY RUN - nothing was changed~;APPLIED in memory - now save with (with-organism (:org-id 'SD108) (save-kb))~]~%" apply)
      (dolist (c (reverse counts)) (format t "  ~A: ~D~%" (car c) (cdr c)))
      (format t "  gene IDs not found (0) or ambiguous (>1): ~D~@[ e.g. ~S~]~%"
              (length problems) (subseq problems 0 (min 10 (length problems))))
      (values))))

(defun cabbi-show (id)
  (with-organism (:org-id *cabbi-org*)
    (dolist (g (gethash id (cabbi-index)) (values))
      (format t "~&~A~%  name: ~S~%  synonyms: ~S~%"
              (get-frame-name g) (get-slot-value g 'common-name)
              (get-slot-values g 'synonyms)))))

(defparameter *cabbi-edits* '(
'''

if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "both"
    if cmd in ("sd108", "both"):
        sd108()
        print()
    if cmd in ("ifo0880", "both"):
        ifo0880()
