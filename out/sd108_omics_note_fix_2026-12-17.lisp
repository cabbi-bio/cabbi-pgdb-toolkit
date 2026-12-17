;;; Remove the "provisional column headings" sentence from SD108's organism comment.
;;;
;;; Why: that sentence was true while omics/io_dubinkina2024_rnaseq_tpm_acids_PROVISIONAL.tsv
;;; existed. The growth-condition convention now records a dose with the
;;; conc-<compound>-<value><unit> modifier (meeting item E, decision 2), the file has been rebuilt
;;; as io_dubinkina2024_rnaseq_tpm_acids.tsv with real condition names, and the sentence is stale.
;;; Nothing else in the comment changes; the file count stays 5.
;;;
;;; Dry run first (this is what the file does as written):
;;;   export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
;;;   /opt/pathway-tools/pathway-tools -lisp
;;;   (load "/home/a-m/YOUR-NETID/sd108_omics_note_fix_2026-12-17.lisp")
;;;
;;; It prints what it would change and changes nothing. To apply, set *apply* to t at the Lisp
;;; prompt and load it again, then save:
;;;   (defparameter *apply* t)
;;;   (load "/home/a-m/YOUR-NETID/sd108_omics_note_fix_2026-12-17.lisp")
;;;   (with-organism (:org-id '|SD108|) (save-kb))
;;;
;;; Nothing is on disk until save-kb returns. Restart the web server afterwards so the running
;;; server picks up the new copy:
;;;   sudo systemctl stop pathway-tools && sudo systemctl start pathway-tools

(defparameter *stale*
  " One file's column headings are marked provisional, because the growth-condition naming scheme cannot yet record a compound's concentration; the README explains which and why.")

(defvar *apply* nil)

(defun strip-once (haystack needle)
  "HAYSTACK without the first occurrence of NEEDLE, or NIL if it does not occur."
  (let ((i (search needle haystack)))
    (when i
      (concatenate 'string (subseq haystack 0 i) (subseq haystack (+ i (length needle)))))))

(with-organism (:org-id '|SD108|)
  (dolist (f (get-class-all-instances '|Organisms|))
    (let* ((c (get-slot-value f 'comment))
           (s (and c (string c)))
           (new (and s (strip-once s *stale*))))
      (format t "~%frame: ~a~%" f)
      (cond
        ((null s)
         (format t "  comment is empty -- nothing to do~%"))
        ((null new)
         (format t "  the stale sentence is not present -- nothing to do~%")
         (format t "  (comment is ~a chars)~%" (length s)))
        (t
         (format t "  would shorten the comment from ~a to ~a chars~%" (length s) (length new))
         (format t "  removing: ~a~%" *stale*)
         (if *apply*
             (progn (put-slot-value f 'comment new)
                    (format t "  APPLIED. Now run (with-organism (:org-id '|SD108|) (save-kb))~%"))
             (format t "  dry run -- nothing changed~%")))))))
