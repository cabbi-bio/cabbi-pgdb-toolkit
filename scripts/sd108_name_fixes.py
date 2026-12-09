#!/usr/bin/env python3
"""Clean up SD108 gene names in the live PGDB, the way IFO0880's were cleaned.

The SD108 build named 1,783 genes from three sources (the iIsor850 model, S. cerevisiae
orthologues, P. kudriavzevii orthologues) without the guards IFO0880Cyc got, leaving two
problems on the gene pages:

  comma-joined names   46 names carried straight out of the model, e.g. ACC1,HFA1 / ADH6,ADH7.
                       Rule, as for IFO0880: a comma name ending in a bare number (ADE5,7 /
                       DUR1,2 / ARG5,6) is a real gene name and stays whole. Any other comma
                       name is two names stuck together: keep the first, make the rest synonyms.

  duplicate names      69 names sitting on 151 genes, e.g. ADH6 on three, AMD2 on five.
                       Rule, as for IFO0880: one gene keeps the name, the others fall back to
                       their locus tag and keep the contested name as a synonym, so nothing
                       becomes unfindable and no two gene pages claim the same name.

                       The keeper is the best-supported gene: a name from the iIsor850 model
                       outranks one from an orthologue (the model is published for THIS
                       organism), and between orthologues the higher percent identity wins.
                       Ties break on locus tag, so the result is reproducible.

Writes a reviewable TSV and a Lisp batch that runs against the live PGDB. The Lisp resolves
genes through an index over frame name, accession-1 and synonyms, so it finds them by their
mixed-case locus tag even though PathoLogic upcased the frame IDs (JL09_g50 -> JL09_G50).

usage (from cabbi_biocyc/):
  python3 scripts/sd108_name_fixes.py
"""
import collections, csv, datetime, glob, os, re, sys

PKG = "build/sd108"
PAIRS = {"scer": "out/io_sd108_scer_rbh.tsv", "pkud": "out/io_sd108_pkud_rbh.tsv"}
MODEL = "ref/iisor850/iIsor850.xml"
REAL_COMMA = re.compile(r",\d+$")          # ADE5,7 and friends: one real name
SRC_RANK = {"model": 0, "scer": 1, "pkud": 2, "": 3}


def read_package():
    """locus tag -> current NAME, as built and as now in the PGDB."""
    names = {}
    for f in glob.glob(PKG + "/*.pf"):
        tag = None
        for line in open(f):
            line = line.rstrip("\n")
            if line.startswith("ID\t"):
                tag = line[3:]
            elif line.startswith("NAME\t") and tag:
                names[tag] = line[5:]
                tag = None
    return names


def read_support():
    """locus tag -> (source, pident) for whichever source named it."""
    model = set(re.findall(r'fbc:label="(JL09_g\d+)"', open(MODEL).read()))
    best = {}
    for src, path in PAIRS.items():
        for p in csv.DictReader(open(path), delimiter="\t"):
            if p["class"] == "RBH" and p["confident"] == "yes":
                best.setdefault(p["a_id"], {})[src] = float(p["pident"])
    out = {}
    for tag in set(model) | set(best):
        if tag in model:
            out[tag] = ("model", 100.0)
        elif "scer" in best.get(tag, {}):
            out[tag] = ("scer", best[tag]["scer"])
        elif "pkud" in best.get(tag, {}):
            out[tag] = ("pkud", best[tag]["pkud"])
    return out


def main():
    names, support = read_package(), read_support()
    edits, rows = [], []
    final_name, extra_syns = {}, {}
    # ---- 1. split the comma-joined names before looking for duplicates, because a split
    #         can itself create a collision (ADH6,ADH7 -> ADH6, which already exists).
    resolved = {}
    for tag, name in names.items():
        if name == tag or "," not in name or REAL_COMMA.search(name):
            resolved[tag] = name
            continue
        parts = [p.strip() for p in name.split(",") if p.strip()]
        resolved[tag] = parts[0]
        extra_syns.setdefault(tag, []).extend(parts[1:])
        rows.append(("comma_joined", tag, name, parts[0],
                     "kept %s, %s now a synonym" % (parts[0], " and ".join(parts[1:]))))

    # ---- 2. duplicates: best-supported gene keeps the name, the rest revert to locus tag
    by_name = collections.defaultdict(list)
    for tag, name in resolved.items():
        if name != tag:
            by_name[name].append(tag)
    for name, tags in sorted(by_name.items()):
        if len(tags) < 2:
            continue
        def rank(t):
            src, pid = support.get(t, ("", 0.0))
            return (SRC_RANK[src], -pid, t)
        keeper = sorted(tags, key=rank)[0]
        for t in sorted(tags):
            src, pid = support.get(t, ("", 0.0))
            if t == keeper:
                rows.append(("duplicate_keeper", t, name, name,
                             "best support (%s %.1f%%) of %d genes" % (src or "none", pid, len(tags))))
                continue
            final_name[t] = t
            extra_syns.setdefault(t, []).append(name)
            rows.append(("duplicate_demoted", t, name, t,
                         "%s kept by %s; %s stays a synonym here" % (name, keeper, name)))

    # ---- emit NET edits only: one :name per gene that ends up differently named, then its
    #      synonyms. Emitting each intermediate step instead would rename a gene twice in one
    #      run (comma-split, then demoted), which re-runs then report as a change every time.
    for tag in sorted(set(list(final_name) + list(extra_syns)), key=lambda t: int(t.split("_g")[1])):
        want = final_name.get(tag, resolved.get(tag, names[tag]))
        if want != names[tag]:
            edits.append((tag, ":name", want))
        for s in dict.fromkeys(extra_syns.get(tag, [])):
            if s != want:
                edits.append((tag, ":synonym", s))

    # ---- check: nothing is left sharing a name
    final = dict(names)
    for tag, action, value in edits:
        if action == ":name":
            final[tag] = value
    clash = {n: t for n, t in collections.Counter(
        v for k, v in final.items() if v != k).items() if t > 1}
    assert not clash, "names still shared after resolution: %s" % clash

    os.makedirs("registry", exist_ok=True)
    with open("registry/sd108_name_fixes.tsv", "w") as fh:
        fh.write("issue\tlocus_tag\tname_before\tname_after\twhy\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    stamp = datetime.date.today().isoformat()
    out = "out/sd108_name_fixes_%s.lisp" % stamp
    with open(out, "w") as fh:
        fh.write(LISP_HEAD)
        for tag, action, value in edits:
            fh.write('  ("%s" %s "%s")\n' % (tag, action, value))
        fh.write('))\n\n(format t "~&Loaded ~D SD108 name fixes. '
                 'Next: (cabbi-edits) for a dry run.~%" (length *cabbi-edits*))\n')

    print("registry/sd108_name_fixes.tsv  %d rows" % len(rows))
    print("%s  %d edits" % (out, len(edits)))
    print("  comma-joined names split : %d" % sum(1 for r in rows if r[0] == "comma_joined"))
    print("  duplicate names resolved : %d" % sum(1 for r in rows if r[0] == "duplicate_keeper"))
    print("  genes reverted to tag    : %d" % sum(1 for r in rows if r[0] == "duplicate_demoted"))
    print("  named genes after fix    : %d" % sum(1 for k, v in final.items() if v != k))


LISP_HEAD = r''';;; SD108 gene-name fixes -- generated by scripts/sd108_name_fixes.py
;;;
;;; Run on the server:
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 && pathway-tools -lisp
;;;   (load "/home/a-m/YOUR-NETID/sd108_name_fixes.lisp")
;;;   (cabbi-edits)                 ; dry run: counts what would change, changes nothing
;;;   (cabbi-show "JL09_g3217")     ; look at one gene
;;;   (cabbi-edits :apply t)        ; make the changes in memory
;;;   (with-organism (:org-id 'SD108) (save-kb))
;;;   :exit
;;;
;;; Genes are found through an index over frame name, accession-1 and synonyms, so the
;;; mixed-case locus tags below resolve even though the frame IDs are upper case.

(in-package :ecocyc)

(defparameter *cabbi-org* 'SD108)

(defun cabbi-index ()
  (let ((h (make-hash-table :test 'equal)))
    (dolist (g (get-class-all-instances '|Genes|) h)
      ;; common-name is indexed too: a demoted gene's locus tag moves OUT of synonyms and
      ;; becomes its name, and without this the batch could not find it a second time.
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
                 ;; keep the old name searchable, except comma names, whose parts are
                 ;; added separately as synonyms
                 (when (and (stringp old) (not (find #\, old))
                            (not (member old syns :test #'equal)))
                   (setq syns (append syns (list old))))
                 (setq syns (remove-if (lambda (s)
                                         (and (stringp old) (equal s old) (find #\, old)))
                                       syns))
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
      (format t "~&~A~%  name: ~S~%  accession-1: ~S~%  synonyms: ~S~%"
              (get-frame-name g) (get-slot-value g 'common-name)
              (get-slot-values g 'accession-1) (get-slot-values g 'synonyms)))))

(defparameter *cabbi-edits* '(
'''

if __name__ == "__main__":
    main()
