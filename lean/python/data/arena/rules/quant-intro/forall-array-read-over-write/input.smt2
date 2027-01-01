(declare-fun U (Bool) Bool)
(assert (forall ((a (Array Int Bool))) (U (select (store a 0 (select a 0)) 0))))
(assert (not (U false)))
(check-sat)
