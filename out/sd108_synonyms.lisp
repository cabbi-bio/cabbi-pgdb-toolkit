;; Add organism synonyms to SD108Cyc so the chooser finds it by the names people use.
;;
;; Why: of the seven databases the organism chooser lists, SD108 is the only one whose entry
;; carries no synonyms at all. The chooser searches synonyms, so typing "Issatchenkia orientalis"
;; -- the name used in every one of these papers -- returns the old uncurated ISORI2 database and
;; not this one. Both databases belong in the menu; this makes the curated one findable.
;;
;; Net edits only: a synonym already present is left alone, so this is safe to re-run.
;; Set *apply* to t only after reading the dry run.

(defparameter *syns*
  '("Issatchenkia orientalis"
    "Issatchenkia orientalis SD108"
    "I. orientalis SD108"
    "SD108"
    "Candida krusei"
    "Pichia kudriavzevii"))

(defparameter *apply* nil)

(with-organism (:org-id '|SD108|)
  (dolist (f (get-class-all-instances '|Organisms|))
    (let* ((cur (get-slot-values f 'synonyms))
           (missing (remove-if (lambda (s) (member s cur :test #'string-equal)) *syns*)))
      (format t "~%frame ~a~%" f)
      (format t "  common-name : ~a~%" (get-slot-value f 'common-name))
      (format t "  current syns: ~a~%" cur)
      (format t "  would add   : ~a~%" missing)
      (when (and *apply* missing)
        (put-slot-values f 'synonyms (append cur missing))
        (format t "  ADDED ~a~%" (length missing))))))

;; Then, and only after *apply* was t and the output looked right:
;;   (with-organism (:org-id '|SD108|) (save-kb))
;; Nothing is on disk until save-kb returns.
