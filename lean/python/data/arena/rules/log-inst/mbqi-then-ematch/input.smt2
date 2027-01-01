(declare-fun f (Int) Int)
(assert (forall ((x Int)) (> (f x) x)))
(assert (forall ((x Int)) (< (f x) x)))
(check-sat)
