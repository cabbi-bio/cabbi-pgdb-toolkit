;; Probe only -- reads, changes nothing, saves nothing.
;; Run:  pathway-tools -lisp   then paste this in.
;; Purpose: find the frame whose comment shows on each database's organism summary page,
;; and show what that comment holds now, before anything is written to it.

(dolist (org '(|IFO0880| |SD108| |YARLIY64008|))
  (format t "~%==== ~a ====~%" org)
  (handler-case
      (with-organism (:org-id org)
        (let ((ofs (get-class-all-instances '|Organisms|)))
          (format t "  frames in class Organisms: ~a~%" (length ofs))
          (dolist (f ofs)
            (format t "  frame: ~a~%" f)
            (format t "    common-name : ~a~%" (get-slot-value f 'common-name))
            (format t "    synonyms    : ~a~%" (get-slot-values f 'synonyms))
            (let ((c (get-slot-value f 'comment)))
              (format t "    comment     : ~a~%"
                      (if c (format nil "~a chars, begins: ~a"
                                    (length (string c))
                                    (subseq (string c) 0 (min 120 (length (string c)))))
                          "(empty)")))
            (format t "    has repo link already: ~a~%"
                    (let ((c (get-slot-value f 'comment)))
                      (if (and c (search "cabbi-pgdb-toolkit" (string c))) "YES" "no"))))))
    (error (e) (format t "  could not open ~a: ~a~%" org e))))
