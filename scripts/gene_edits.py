#!/usr/bin/env python3
"""Cited gene edits for the live IFO0880 PGDB, without a rebuild.

  gene_edits.py build   -> registry/gene_edits_ifo0880.tsv   (the reviewable source of truth)
  gene_edits.py lisp    -> out/ifo0880_gene_edits_<date>.lisp (run in `pathway-tools -lisp`)

Run from cabbi_biocyc/. The TSV can be edited by hand (change status to apply/skip);
`lisp` only emits rows whose status is "apply". Every edit is idempotent in Lisp, so
the file can be re-run safely.

TSV columns: gene_id  current_name  action  value  pmid  source  status  why
  action: name (old name kept as a synonym) | synonym | comment (citation added if pmid)

Sources
  Cao et al. 2022, PMID 35701887 (TAL overproduction; Data Bank IDB-1539865 Tables S1a/S1b)
  Jagtap et al. 2021, PMID 34491401 (Data Bank IDB-7363800 KeyGenes.csv)
  Old IFO0880 database curation (out/rt_db_vs_model.tsv), lost in the rebuild
  JGI transcript IDs mRNA_N (out/rt_jgi_mrna_to_protein.tsv), used by the Jagtap data

Name rule (researchers, Dec 2026): the newest published name wins (Cao 2022 > Jagtap 2021 >
model iRhto 2019), old name kept as synonym. Applied automatically only when the gene has no
real name yet, or the published name is one of the build's comma-joined paralogue names.
Conflicts with an existing real name, and published labels that are not gene symbols, are
status=review: the published name is still added as a synonym so searches find it.
"""
import csv, datetime, glob, os, re, sys

CAO, JAG, DINH = "35701887", "34491401", "31720216"
SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9_.-]*$")
PLACEHOLDER = re.compile(r"^(jgi\.p\|.*|PID_\d+|)$")
TSV = "registry/gene_edits_ifo0880.tsv"
COLS = ["gene_id", "current_name", "action", "value", "pmid", "source", "status", "why"]


def build_names():
    new = {}
    for f in glob.glob("build/ifo0880/*.pf"):
        cur = None
        for l in open(f):
            k, _, v = l.rstrip("\n").partition("\t")
            if k == "ID":
                cur = new.setdefault(v, {"NAME": "", "SYN": []})
            elif k == "NAME":
                cur["NAME"] = v
            elif k == "SYNONYM":
                cur["SYN"].append(v)
    return new


def comma_parts(name):
    """'IMA1,IMA2' -> ['IMA1','IMA2']; real SGD names like 'DUR1,2' / 'ARG5,6' stay whole."""
    if "," not in name or re.search(r",\d+$", name):
        return [name]
    return [p.strip() for p in name.split(",") if p.strip()]


def fc_sentence(r):
    return ("RNA-seq fold change relative to glucose: xylose %s, acetate %s, soybean oil %s; "
            "glucose relative to YP medium alone: %s (signed fold changes from the paper's Key "
            "Genes table; negative means lower)." % (r["FC.Xyl_vs_Glc"], r["FC.Ac_vs_Glc"],
                                                       r["FC.So_vs_Glc"], r["FC.Glc_vs_YP"]))


def build():
    new = build_names()
    rows = []

    def add(g, action, value, pmid, source, status, why=""):
        assert g in new or g == "ORGANISM", g
        rows.append(dict(gene_id=g, current_name=new[g]["NAME"] if g in new else "", action=action, value=value,
                         pmid=pmid or "", source=source, status=status, why=why))

    # ---- published names and notes -------------------------------------------------
    pub = {}  # gene -> (name, pmid, source); Cao overrides Jagtap (newer)
    cao_note = {}
    s1a = open("ref/cao2022_tal/TableS1a_TargetsDNASeqPrimers.txt", encoding="latin-1").read().splitlines()
    for l in s1a:
        f = l.split("\t")
        if len(f) > 1 and f[0].strip() and f[1].strip().isdigit():
            g, nm = "PID_" + f[1].strip(), f[0].strip()
            txt = ("Engineering target for triacetic acid lactone (TAL) production in IFO0880 "
                   "(Cao et al. 2022): its coding sequence was cloned for overexpression to "
                   "increase acetyl-CoA supply (primers in the paper's Table S1a).")
            if nm == "ACL1":
                txt += (" Overexpressing ACL1 raised TAL production by 45% compared with the "
                        "strain expressing the 2-pyrone synthase gene GhPS alone.")
            if nm == "ACC1":
                txt += (" Overexpressing ACC1 in addition to ACL1 raised TAL production by a "
                        "further 29% (strain I12-ACL1-ACC1).")
            cao_note[g] = txt
            pub[g] = (nm, CAO, "Cao 2022 Table S1a")
    for l in open("ref/cao2022_tal/TableS1b_TargetsDNASeqN20.txt", encoding="latin-1").read().splitlines()[1:]:
        f = l.split("\t")
        if len(f) > 1 and f[1].strip().isdigit():
            g, nm = "PID_" + f[1].strip(), f[0].strip()
            cao_note[g] = ("Engineering target for triacetic acid lactone (TAL) production in "
                           "IFO0880 (Cao et al. 2022): a CRISPR-Cas9 guide RNA was designed "
                           "against this gene (N20 sequence in the paper's Table S1b) to disrupt "
                           "a pathway competing for acetyl-CoA.")
            pub[g] = (nm, CAO, "Cao 2022 Table S1b")

    jag = {}
    for r in csv.DictReader(open("ref/jagtap2021_idb/KeyGenes.csv", encoding="utf-8-sig")):
        g = "PID_" + r["Protein ID"].strip()
        e = jag.setdefault(g, {"row": r, "pathways": []})
        p = r["Pathway"].strip()
        if p not in e["pathways"]:
            e["pathways"].append(p)
    for g, e in jag.items():
        pub.setdefault(g, (e["row"]["Gene name"].strip(), JAG, "Jagtap 2021 Key Genes"))

    for g, (nm, pmid, src) in sorted(pub.items(), key=lambda kv: int(kv[0][4:])):
        cur = new[g]["NAME"]
        parts = comma_parts(cur)
        tokens = [t.strip() for t in nm.split("/") if t.strip()]
        clean = bool(SYMBOL.match(nm))
        if cur.upper() == nm.upper():
            pass
        elif clean and PLACEHOLDER.match(cur):
            add(g, "name", nm, pmid, src, "apply", "gene had no name")
        elif clean and len(parts) > 1 and nm.upper() in [p.upper() for p in parts]:
            add(g, "name", nm, pmid, src, "apply", "published name is one of the paralogue names")
            for p in parts:
                if p.upper() != nm.upper():
                    add(g, "synonym", p, "", "split of build name " + cur, "apply")
        else:
            why = ("published label is not a gene symbol" if not clean else
                   "conflicts with existing name %s" % cur)
            add(g, "name", nm, pmid, src, "review", why)
            for t in tokens:
                if SYMBOL.match(t) and t.upper() not in [p.upper() for p in parts]:
                    add(g, "synonym", t, pmid, src, "apply", "keeps the published name searchable")
        if g in cao_note:
            add(g, "comment", cao_note[g], CAO, "Cao 2022", "apply")
        if g in jag:
            e = jag[g]
            r = e["row"]
            txt = ("Key gene for %s in a transcriptomic and metabolomic study of IFO0880 grown on "
                   "glucose, xylose, acetate or soybean oil (Jagtap et al. 2021), where it is "
                   "listed as %s (%s). %s" % (" and ".join(p.lower() for p in e["pathways"]),
                                               r["Gene name"].strip(), r["Annotation"].strip(),
                                               fc_sentence(r)))
            add(g, "comment", txt, JAG, "Jagtap 2021", "apply")

    # ---- no auto-applied name may duplicate another gene's (current or new) name ------
    final = {g: n["NAME"].upper() for g, n in new.items()}
    for r in rows:
        if r["action"] == "name" and r["status"] == "apply":
            final[r["gene_id"]] = r["value"].upper()
    owners = {}
    for g, n in final.items():
        owners.setdefault(n, set()).add(g)
    for r in rows:
        if r["action"] == "name" and r["status"] == "apply" and len(owners[r["value"].upper()]) > 1:
            other = sorted(owners[r["value"].upper()] - {r["gene_id"]}, key=lambda x: int(x[4:]))
            r["status"] = "review"
            r["why"] = "name already used by %s" % ", ".join(other)
            if SYMBOL.match(r["value"]):
                add(r["gene_id"], "synonym", r["value"], r["pmid"], r["source"], "apply",
                    "keeps the published name searchable")

    # ---- remaining comma-joined build names -------------------------------------------
    named = {r["gene_id"] for r in rows if r["action"] == "name" and r["status"] == "apply"}
    for g, n in new.items():
        parts = comma_parts(n["NAME"])
        if len(parts) > 1 and g not in named and g not in pub:
            add(g, "name", parts[0], "", "split of build name " + n["NAME"], "apply",
                "comma-joined paralogue names; old database used first as name, rest as synonyms")
            for p in parts[1:]:
                add(g, "synonym", p, "", "split of build name " + n["NAME"], "apply")

    # ---- old database curation lost in the rebuild ------------------------------------
    have = {(r["gene_id"], r["value"].upper()) for r in rows if r["action"] in ("name", "synonym")}
    junk = re.compile(r"^(mRNA_\d+|PID_\d+|jgi\.p\|.*|K\d{5}\b.*)$")
    typo = {"crtl_rt"}  # old typo of crtI_rt, fixed in the build
    for r in csv.DictReader(open("out/rt_db_vs_model.tsv"), delimiter="\t"):
        g = "PID_" + r["protein_id"]
        if g not in new:
            continue
        names = {x.upper() for x in [new[g]["NAME"], *new[g]["SYN"], *comma_parts(new[g]["NAME"])]}
        cands = [s for x in r["db_synonyms"].split("$") for s in x.split("|")]
        cn = r["db_common_name"]
        if cn and not PLACEHOLDER.match(cn) and cn not in typo:
            cands.append(cn)
        for s in cands:
            s = s.strip()
            if s and not junk.match(s) and s.upper() not in names and (g, s.upper()) not in have:
                add(g, "synonym", s, "", "old IFO0880 database (curator %s)" % (r["db_sgd_curator"] or r["creator"]),
                    "apply", "curated name or synonym not carried into the rebuild")
                have.add((g, s.upper()))

    # ---- Maranas iRhto1108: both versions in one database (researchers, Dec 2026) -------
    # Verified 9 Dec from iRhto_memote/model_files/iRhto{C,N}.json: same 1,111 genes and
    # 2,251 reactions apart from the biomass reaction; the 6 acyl-CoA composition reactions
    # differ; the xylose/arabitol differences are the 2023 update present in iRhtoC only.
    mar = "Maranas iRhto1108 C/N comparison"
    add("ORGANISM", "comment",
        "Genome-scale metabolic model iRhto1108 (Dinh et al. 2019), maintained by the Maranas group at "
        "github.com/maranasgroup/iRhto_memote (release 2, 2023-03-01; Zenodo doi:10.5281/zenodo.7689588), "
        "comes in two versions that share all 1,111 genes and 2,251 reactions and differ in biomass "
        "composition, measured in IFO0880 grown in glucose chemostats at a dilution rate of 0.1 per hour: "
        "iRhtoC for carbon-limited growth (YNB with 0.8 g/L glucose; condition "
        "rt-ifo0880_chemo-d0.10_cs-glucose_lim-c_tea-oxygen_medium-ynb) and iRhtoN for nitrogen-limited "
        "growth (YNB without ammonium sulfate, with 20 g/L glucose and 0.05 g/L ammonium sulfate; condition "
        "rt-ifo0880_chemo-d0.10_cs-glucose_lim-n_tea-oxygen_medium-ynb). The iRhtoN "
        "biomass has about 7.7 times more triacylglycerol and about 29% less protein, and its acyl-CoA "
        "pool is richer in oleoyl-CoA (42% versus 21%) and poorer in linoleoyl-CoA (17% versus 36%). Gene "
        "pages in this database give each gene's iRhto1108 ID (rtNNNN). The 2023 update that routes xylose "
        "through the D-arabitol pathway (gene ARD1; Jagtap et al. 2021 |CITS: [34491401]|) is in iRhtoC "
        "only; iRhtoN still has xylose isomerase active. Gene names and functions in this database follow "
        "iRhtoC.", DINH, mar, "apply")
    ard = ("iRhto1108 versions differ for this gene (Dinh et al. 2019). iRhtoC, updated in 2023, names it "
           "ARD1 and assigns it D-arabinitol 2- and 4-dehydrogenase (NAD+ and NADP+) in the arabitol route "
           "for xylose assimilation (Jagtap et al. 2021 |CITS: [34491401]|). iRhtoN predates that update: "
           "there it is named OARm_rt, the NAD+ arabinitol dehydrogenase reactions are switched off, and the "
           "NADP+ reactions are assigned to SOR1 and SOR2.")
    add("PID_9990", "synonym", "OARm_rt", "", "iRhtoN gene name", "apply")
    add("PID_9990", "comment", ard, DINH, mar, "apply")
    for g in ("PID_12974", "PID_16452"):
        add(g, "comment",
            "iRhto1108 versions differ for this gene (Dinh et al. 2019). In iRhtoN it is one of two genes "
            "assigned NADP+-dependent D-arabinitol 2- and 4-dehydrogenase; iRhtoC, updated in 2023, assigns "
            "those reactions to ARD1 (PID_9990) instead.", DINH, mar, "apply")
    add("PID_16850", "comment",
        "iRhto1108 versions differ for this gene (Dinh et al. 2019). iRhtoC, updated in 2023, keeps the "
        "xylulokinase reaction but blocks it, because R. toruloides assimilates xylose through the "
        "D-arabitol pathway (Jagtap et al. 2021 |CITS: [34491401]|); iRhtoN, which predates the update, "
        "allows it.", DINH, mar, "apply")
    for g in ("PID_13728", "PID_9106"):
        add(g, "comment",
            "iRhto1108 versions differ for this gene (Dinh et al. 2019). iRhtoC, updated in 2023, keeps the "
            "xylose isomerase reaction but blocks it, because R. toruloides assimilates xylose through the "
            "D-arabitol pathway (Jagtap et al. 2021 |CITS: [34491401]|); iRhtoN, which predates the update, "
            "allows it in both directions.", DINH, mar, "apply")

    # ---- extra edit files produced by other scripts -----------------------------------
    # registry/gene_edits_<topic>.tsv, same columns; e.g. integration (scripts/integration_sites.py)
    for extra in sorted(glob.glob("registry/gene_edits_*.tsv")):
        if extra.replace(os.sep, "/") == TSV:
            continue
        for r in csv.DictReader(open(extra), delimiter="\t"):
            add(r["gene_id"], r["action"], r["value"], r["pmid"], r["source"], r["status"], r["why"])

    # ---- JGI transcript IDs (Jagtap data are keyed on these) --------------------------
    for r in csv.DictReader(open("out/rt_jgi_mrna_to_protein.tsv"), delimiter="\t"):
        add("PID_" + r["jgi_protein_id"], "synonym", r["jgi_mrna_id"], "", "JGI transcript ID", "apply")

    with open(TSV, "w", newline="") as o:
        w = csv.DictWriter(o, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    rev = [r for r in rows if r["action"] == "name" and r["status"] == "review"]
    with open("review/ifo0880_gene_names_review.tsv", "w") as o:
        o.write("gene_id\tname_in_database\tpublished_name\tpaper\tpmid\twhy_not_automatic\tdecision (rename/keep)\n")
        for r in rev:
            o.write("\t".join([r["gene_id"], r["current_name"], r["value"], r["source"], r["pmid"], r["why"], ""]) + "\n")
    print("review/ifo0880_gene_names_review.tsv", len(rev), "names for researcher review")
    from collections import Counter
    print(TSV, len(rows), "rows")
    for k, v in sorted(Counter((r["action"], r["status"]) for r in rows).items()):
        print("  %-8s %-7s %d" % (k[0], k[1], v))


def lq(s):
    assert all(ord(c) < 128 for c in s), "non-ASCII text: %r" % s
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


LISP_HEAD = r''';;; IFO0880 gene edits, generated %(date)s by scripts/gene_edits.py from
;;; registry/gene_edits_ifo0880.tsv (%(n)d edits with status "apply"). ASCII only.
;;;
;;; Use with the desktop Pathway Tools CLOSED, in a terminal on the server:
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
;;;   pathway-tools -lisp
;;;   (load "%(path)s")
;;;   (cabbi-edits)              ; dry run: counts what would change, changes nothing
;;;   (cabbi-show "PID_8639")    ; look at one gene
;;;   (cabbi-edits :apply t)     ; make the changes in memory
;;;   (cabbi-show "PID_8639")
;;;   (cabbi-show "ORGANISM")    ; the organism record (organism-level notes)
;;;   (cabbi-show-pub "35701887")
;;;   (with-organism (:org-id 'IFO0880) (save-kb))
;;; Every edit checks first, so re-running is harmless.

(in-package :ecocyc)

(defparameter *cabbi-org* 'IFO0880)

(defun cabbi-index ()
  (let ((h (make-hash-table :test 'equal)))
    (dolist (g (get-class-all-instances '|Genes|) h)
      (dolist (v (append (list (string (get-frame-name g)))
                         (get-slot-values g 'accession-1)
                         (get-slot-values g 'synonyms)))
        (when (stringp v) (pushnew g (gethash v h)))))))

(defun cabbi-org-frames ()
  ;; the PGDB's own organism record: an instance of Organisms named ...toruloides...
  (remove-if-not (lambda (o)
                   (let ((n (get-slot-value o 'common-name)))
                     (and (stringp n) (search "toruloides" n :test #'char-equal))))
                 (ignore-errors (get-class-all-instances '|Organisms|))))

(defun cabbi-targets (id idx)
  (if (equal id "ORGANISM") (cabbi-org-frames) (gethash id idx)))

(defun cabbi-do (g action value pmid apply)
  (case action
    (:name
     (let ((old (get-slot-value g 'common-name)))
       (if (equal old value)
           :name-already
           (progn
             (when apply
               (let ((syns (remove value (get-slot-values g 'synonyms) :test #'equal)))
                 ;; keep the old name searchable, except build names like "IMA1,IMA2"
                 ;; whose parts are added as separate synonyms
                 (when (and (stringp old) (not (find #\, old))
                            (not (member old syns :test #'equal)))
                   (setq syns (append syns (list old))))
                 (setq syns (remove-if (lambda (s) (and (stringp old) (equal s old) (find #\, old))) syns))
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
       (if (and (stringp old) (search value old))
           :comment-already
           (progn
             (when apply
               (put-slot-value g 'comment
                               (if (and (stringp old) (> (length old) 0))
                                   (format nil "~A~%%~%%~A" old text)
                                   text))
               (when pmid
                 (let ((c (format nil "[~A]" pmid))
                       (cits (get-slot-values g 'citations)))
                   (unless (member c cits :test #'equal)
                     (put-slot-values g 'citations (append cits (list c)))))))
             :comment-added))))
    (t :unknown-action)))

(defun cabbi-create-pub-frame (sym)
  ;; GFP creation calls differ between versions: try the likely forms, keep the first that works
  (dolist (try (list (lambda () (create-instance sym '|Publications|))
                     (lambda () (create-instance sym '(|Publications|)))
                     (lambda () (create-frame sym :instance :direct-types '(|Publications|))))
               nil)
    (handler-case (progn (funcall try)
                         (when (coercible-to-frame-p sym) (return t)))
      (error (e) (format t "~&  (one way of creating ~A failed: ~A)~%%" sym e)))))

(defun cabbi-pubs (apply)
  ;; Publication records PUB-<PMID>, so the References tab lists the cited papers
  (let ((new 0) (old 0) (fail 0))
    (dolist (p *cabbi-pubs*)
      (destructuring-bind (pmid title authors source year) p
        (let ((sym (intern (format nil "PUB-~A" pmid))))
          (cond ((coercible-to-frame-p sym) (incf old))
                ((not apply) (incf new))
                ((cabbi-create-pub-frame sym)
                 (put-slot-value sym 'pubmed-id pmid)
                 (put-slot-value sym 'title title)
                 (put-slot-values sym 'authors authors)
                 (put-slot-value sym 'source source)
                 (put-slot-value sym 'year year)
                 (ignore-errors (put-slot-value sym 'creation-date (get-universal-time)))
                 (incf new))
                (t (incf fail))))))
    (format t "~&  PUBLICATION-~:[TO-CREATE~;CREATED~]: ~D~%%  PUBLICATION-ALREADY: ~D~%%" apply new old)
    (when (> fail 0) (format t "  PUBLICATION-FAILED: ~D  <- stop and send this output~%%" fail))))

(defun cabbi-show-pub (pmid)
  (with-organism (:org-id *cabbi-org*)
    (let ((id (format nil "PUB-~A" pmid)))
      (if (coercible-to-frame-p id)
          (dolist (s '(pubmed-id title authors source year) (values))
            (format t "~&  ~A: ~S~%%" s (get-slot-values id s)))
          (format t "~&~A does not exist~%%" id)))))

(defun cabbi-edits (&key apply)
  (with-organism (:org-id *cabbi-org*)
    (let ((idx (cabbi-index))
          (counts nil)
          (problems nil))
      (dolist (e *cabbi-edits*)
        (destructuring-bind (id action value pmid) e
          (let ((hits (cabbi-targets id idx)))
            (if (/= (length hits) 1)
                (pushnew (list id (length hits)) problems :test #'equal)
                (let* ((r (cabbi-do (first hits) action value pmid apply))
                       (cell (assoc r counts)))
                  (if cell (incf (cdr cell)) (push (cons r 1) counts)))))))
      (format t "~&~:[DRY RUN - nothing was changed~;APPLIED in memory - now save with (with-organism (:org-id 'IFO0880) (save-kb))~]~%%" apply)
      (cabbi-pubs apply)
      (dolist (c (reverse counts)) (format t "  ~A: ~D~%%" (car c) (cdr c)))
      (format t "  gene IDs not found (0) or ambiguous (>1): ~D~@[ e.g. ~S~]~%%"
              (length problems) (subseq problems 0 (min 10 (length problems))))
      (values))))

(defun cabbi-show (id)
  (with-organism (:org-id *cabbi-org*)
    (dolist (g (cabbi-targets id (cabbi-index)) (values))
      (format t "~&~A~%%  name: ~S~%%  accession-1: ~S~%%  synonyms: ~S~%%  citations: ~S~%%  comment: ~A~%%"
              (get-frame-name g) (get-slot-value g 'common-name)
              (get-slot-values g 'accession-1) (get-slot-values g 'synonyms)
              (get-slot-values g 'citations) (get-slot-value g 'comment)))))

(defparameter *cabbi-edits* '(
'''


PUBS = "registry/publications.tsv"


def ascii_fold(t):
    import unicodedata
    t = t.replace("\u00df", "ss")
    return unicodedata.normalize("NFKD", t).encode("ascii", "ignore").decode()


def publications(pmids):
    """PubMed details for each PMID, cached in registry/publications.tsv (ASCII-folded)."""
    import json, urllib.request
    cols = ["pmid", "authors", "title", "source", "year"]
    have = {}
    try:
        have = {r["pmid"]: r for r in csv.DictReader(open(PUBS), delimiter="\t")}
    except FileNotFoundError:
        pass
    need = sorted(set(pmids) - set(have))
    if need:
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="
               + ",".join(need))
        d = json.load(urllib.request.urlopen(url, timeout=60))["result"]
        for u in need:
            x = d[u]
            src = "%s %s%s;%s" % (x["source"], x["volume"], "(%s)" % x["issue"] if x["issue"] else "", x["pages"])
            have[u] = {"pmid": u, "authors": "; ".join(ascii_fold(a["name"]) for a in x["authors"]),
                       "title": ascii_fold(x["title"]), "source": ascii_fold(src),
                       "year": x["pubdate"][:4]}
        with open(PUBS, "w", newline="") as o:
            w = csv.DictWriter(o, cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(sorted(have.values(), key=lambda r: r["pmid"]))
    return [have[p] for p in sorted(set(pmids))]


def lisp():
    tag = sys.argv[2] if len(sys.argv) > 2 else ""
    rows = [r for r in csv.DictReader(open(TSV), delimiter="\t") if r["status"] == "apply"]
    order = {"name": 0, "synonym": 1, "comment": 2}
    rows.sort(key=lambda r: (-1 if r["gene_id"] == "ORGANISM" else int(r["gene_id"][4:]), order[r["action"]]))
    date = datetime.date.today().isoformat()
    path = "out/ifo0880_gene_edits_%s%s.lisp" % (date, tag)
    pubs = publications([r["pmid"] for r in rows if r["pmid"]])
    with open(path, "w") as o:
        o.write(LISP_HEAD % {"date": date, "n": len(rows), "path": "~/" + path.split("/")[-1]})
        for r in rows:
            o.write("  (%s :%s %s %s)\n" % (lq(r["gene_id"]), r["action"], lq(r["value"]),
                                           lq(r["pmid"]) if r["pmid"] else "nil"))
        o.write("))\n\n(defparameter *cabbi-pubs* '(\n")
        for p in pubs:
            o.write("  (%s %s (%s) %s %s)\n" % (lq(p["pmid"]), lq(p["title"]),
                    " ".join(lq(a) for a in p["authors"].split("; ")), lq(p["source"]), int(p["year"])))
        o.write("))\n\n(format t \"~&Loaded ~D IFO0880 edits. Next: (cabbi-edits) for a dry run.~%\" (length *cabbi-edits*))\n")
    print(path, len(rows), "edits")


if __name__ == "__main__":
    {"build": build, "lisp": lisp}[sys.argv[1]]()
