;;; SD108: gene names from the pkRBA model iPickudri866, which updates the iIsor850
;;; model SD108Cyc was built from. Generated 2026-12-17 by scripts/mooney_kog.py from
;;; registry/sd108_pkrba_names.tsv (10 edits). ASCII only.
;;;
;;; Source: github.com/maranasgroup/pkRBA, build_model/input/non-decomp/iPickudri866.json.
;;; No publication is known for it yet, so these edits carry no citation.
;;;
;;; Run on the server:
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
;;;   pathway-tools -lisp
;;;   (load "/home/a-m/YOUR-NETID/sd108_pkrba_names_2026-12-17.lisp")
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
  ("JL09_g191" :synonym "ATO2")
  ("JL09_g191" :synonym "ADY2")
  ("JL09_g192" :synonym "ATO2")
  ("JL09_g192" :synonym "ADY2")
  ("JL09_g420" :name "ALD4")
  ("JL09_g946" :synonym "ADE3")
  ("JL09_g2166" :synonym "ORT1")
  ("JL09_g3719" :name "PPA2")
  ("JL09_g3775" :synonym "ATO2")
  ("JL09_g3775" :synonym "ADY2")
))

(format t "~&Loaded ~D SD108 name edits from pkRBA. Next: (cabbi-edits) for a dry run.~%" (length *cabbi-edits*))
