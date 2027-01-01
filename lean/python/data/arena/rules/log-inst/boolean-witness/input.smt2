(declare-fun p (Bool) Bool)
(assert (exists ((x Bool)) (p x)))
(assert (forall ((x Bool)) (not (p x))))
(check-sat)
