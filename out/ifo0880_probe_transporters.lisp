;;; READ-ONLY probe (changes nothing). Dumps every transport reaction in IFO0880 with its
;;; substrates, compartments, enzymes and genes, so the Transport Inference Parser proposals
;;; can be turned into a researcher review table off the server.
;;;
;;; Use:  pathway-tools -lisp
;;;       (load "~/ifo0880_probe_transporters.lisp")
;;;       :exit        then  y
;;; Writes ~/ifo0880_transport_dump.tsv  -- scp that back.
(in-package :ecocyc)

(defvar *cabbi-tab* (string (code-char 9)))

(defun cabbi-s (x)
  "Anything -> a one-line string with no tabs."
  (let ((s (cond ((null x) "")
                 ((stringp x) x)
                 ((symbolp x) (symbol-name x))
                 (t (format nil "~A" x)))))
    (substitute #\Space #\Tab (substitute #\Space #\Newline s))))

(defun cabbi-name (f)
  "Readable name of a frame: common name if it has one, else the frame id."
  (or (ignore-errors (let ((n (get-slot-value f 'common-name))) (and n (cabbi-s n))))
      (ignore-errors (cabbi-s (get-frame-name f)))
      (cabbi-s f)))

(defun cabbi-join (list)
  (format nil "~{~A~^; ~}" (mapcar #'cabbi-s list)))

(defun cabbi-side (rxn slot)
  "Substrates on one side, each as name[compartment]."
  (cabbi-join
   (mapcar (lambda (v)
             (let ((cmp (ignore-errors (get-value-annot rxn slot v 'compartment))))
               (if cmp
                   (format nil "~A[~A]" (cabbi-name v) (cabbi-name cmp))
                   (cabbi-name v))))
           (or (ignore-errors (get-slot-values rxn slot)) '()))))

(defun cabbi-enzymes (rxn)
  (or (ignore-errors (enzymes-of-reaction rxn))
      (ignore-errors (mapcar (lambda (e) (get-slot-value e 'enzyme))
                             (get-slot-values rxn 'enzymatic-reaction)))
      '()))

(defun cabbi-genes (prot)
  (or (ignore-errors (genes-of-protein prot))
      (ignore-errors (get-slot-values prot 'gene))
      '()))

(defun cabbi-dump-transporters (&optional (path "~/ifo0880_transport_dump.tsv"))
  (with-organism (:org-id 'IFO0880)
    (let ((rxns (or (ignore-errors (get-class-all-instances '|Transport-Reactions|)) '()))
          (t* *cabbi-tab*))
      (format t "~&Transport reactions found: ~D~%" (length rxns))
      (with-open-file (o path :direction :output :if-exists :supersede
                              :if-does-not-exist :create)
        (format o "reaction_id~Aec~Aleft~Aright~Aenzyme_ids~Aenzyme_names~Agene_ids~Agene_names~Agene_function~Acredits~Acomment~%"
                t* t* t* t* t* t* t* t* t* t*)
        (dolist (r rxns)
          (let* ((enz (cabbi-enzymes r))
                 (genes (remove-duplicates (loop for e in enz append (cabbi-genes e)))))
            (format o "~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~A~%"
                    (cabbi-s (get-frame-name r)) t*
                    (cabbi-join (or (ignore-errors (get-slot-values r 'ec-number)) '())) t*
                    (cabbi-side r 'left) t*
                    (cabbi-side r 'right) t*
                    (cabbi-join (mapcar (lambda (e) (ignore-errors (get-frame-name e))) enz)) t*
                    (cabbi-join (mapcar #'cabbi-name enz)) t*
                    (cabbi-join (mapcar (lambda (g) (ignore-errors (get-frame-name g))) genes)) t*
                    (cabbi-join (mapcar #'cabbi-name genes)) t*
                    (cabbi-join (loop for g in genes
                                      append (or (ignore-errors
                                                  (loop for p in (get-slot-values g 'product)
                                                        collect (get-slot-value p 'common-name)))
                                                 '()))) t*
                    (cabbi-join (or (ignore-errors (get-slot-values r 'credits)) '())) t*
                    (cabbi-join (or (ignore-errors (get-slot-values r 'comment)) '()))))))
      (format t "~&Wrote ~A~%" path)
      (format t "~&Also counting transporter proteins:~%")
      (dolist (cls '(|Transport-Reactions| |Proteins| |Polypeptides|))
        (format t "  ~A: ~D~%" cls
                (length (or (ignore-errors (get-class-all-instances cls)) '())))))))

(cabbi-dump-transporters)
