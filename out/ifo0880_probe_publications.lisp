;;; READ-ONLY probe (changes nothing). Why the References tab is empty: the genes cite
;;; PMIDs, but probably no Publication records exist for them. This shows what a Publication
;;; record looks like on this server and which built-in PubMed functions exist.
;;; Use:  pathway-tools -lisp   then   (load "~/ifo0880_probe_publications.lisp")   then   :exit
(in-package :ecocyc)

(defun cabbi-show-pubs (org)
  (handler-case
      (with-organism (:org-id org)
        (let ((pubs (get-class-all-instances '|Publications|)))
          (format t "~&~A: ~D Publication records~%" org (length pubs))
          (dolist (id '("PUB-35701887" "PUB-34491401"))
            (format t "  ~A exists: ~A~%" id (and (coercible-to-frame-p id) t)))
          (when pubs
            (let ((p (first pubs)))
              (format t "  example ~A~%" (get-frame-name p))
              (dolist (s (get-frame-slots p))
                (let ((v (get-slot-values p s)))
                  (when v (format t "    ~A: ~S~%" s v))))))))
    (error (e) (format t "~&~A: could not read (~A)~%" org e))))

(cabbi-show-pubs 'IFO0880)
(cabbi-show-pubs 'META)

(format t "~&Functions with PUBMED or PUBLICATION in the name:~%")
(dolist (s (remove-duplicates
            (remove-if-not #'fboundp
                           (append (apropos-list "PUBMED" :ecocyc)
                                   (apropos-list "IMPORT-PUB" :ecocyc)
                                   (apropos-list "CREATE-PUB" :ecocyc)))))
  (format t "  ~S~%" s))
(format t "create-instance: ~A   create-frame: ~A~%"
        (fboundp 'create-instance) (fboundp 'create-frame))
