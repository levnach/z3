"""The verified checker z3check on lemmas that hold only after a sum of their premises is rounded.

`x + y = 3` and `x - y = 2` have the rational solution x = 5/2, y = 1/2 and no integer one: their
sum is `2x = 5`. Each premise alone has integer points, so the divided keys of the checker
(Z3Checker.normLe, normEq: `2x + 6y = 5` is false, `3x - 3y <= 2` is `x - y <= 0`) say nothing
about them, and no Farkas sum of the premises is a contradiction, since a Farkas sum is a
rational argument. Z3's sat.smt clause log has such lemmas under two hints:

- `cut`: `(cut 1 (= 2 (+ x (* (- 1) y))) 1 (= 2 (+ x (* (- 1) y))) 1 (= (+ x y) 3) 1 (= (+ x y) 3))`,
  with coefficients that are all 1 and tell nothing (ROUNDED_SUMS);
- `euf` (and `implied-eq`): a lemma that concludes an equality without an integer root,
  `(not (= x (+ 1 (* 2 z)))) (not (= x (* 2 y))) (= (* 2 y) (+ 1 (* 2 z)))`. The conclusion's key is
  the constant false, so what is left to justify is that `x = 2z + 1` and `x = 2y` have no common
  integer solution (NO_INTEGER_ROOT).

Until iteration 171 the normalizer (lean/checker/z3cert.py, not trusted) wrote these lemmas as
`x` steps ("cut lemma not justified", "euf lemma not justified") and the route rejected the input.

The checker needs no new rule for them. Over the integers the premises leave no point on either
side of one more atom: with `x <= 2`, the premises and `x >= 3` sum to a contradiction, and so do
the premises and `x <= 2`. The atom can be a node of the certificate's graph that no assertion
mentions; two Farkas steps (`f`) and a unit propagation (`r`) then give the lemma, and the
rounding is done where it is proved, in the key of the atom (`2x <= 5` is `x <= 2`).

What the tests assert:
- on each whole input the normalizer justifies every step without an obligation, z3check derives
  the empty clause from its certificate, and the reference checker refcheck.py agrees;
- the argument is for integers only and goes no further than they allow: the accepted
  certificates, changed into certificates of satisfiable problems (Z3 confirms that each changed
  problem is satisfiable), are refused by z3check and by refcheck.py. A changed certificate keeps
  its steps. With Real instead of Int variables it is what a checker that rounded a real sum
  would accept; with a constant of the assertions moved by one the sum has an integer root
  (`2x = 6`), and the steps that excluded both sides of the atom must not check any more.

The Lean Arena's unit tests of these steps are data/arena/rules/log-cut/sum-of-equalities,
sum-of-strict-bounds, even-term-equals-odd-application and
data/arena/rules/log-euf/equality-without-integer-root (test_proof_to_lean_arena).
"""

import re
import sys
import unittest

import lean_arena
from test_proof_to_lean_checker_applications import clause_log, verified
from test_proof_to_lean_checker_cut import REALS, asserted_nodes, changed, reference, z3check

DECLARATIONS = "(declare-const p Bool) (declare-const x Int) (declare-const y Int) (declare-const z Int)" \
               " (declare-const w Int) (declare-fun f (Int) Int)\n"

# Refuted by a `cut` lemma that rounds a sum of its premises (on the Z3 of 2026-12-17 every one of
# these logs has such a lemma, and the base normalizer stops at it: "cut lemma not justified").
ROUNDED_SUMS = {
    "two equalities: x + y = 3, x - y = 2 (2x = 5)":
        "(assert (= (+ x y) 3)) (assert (= (- x y) 2))",
    "four variables: x + y = z + w, x - y = z - w + 1 (2x = 2z + 1)":
        "(assert (= (+ x y) (+ z w))) (assert (= (- x y) (+ (- z w) 1)))",
    "three equalities: x + y + z = 4, x - y = 1, x - z = 2 (3x = 7)":
        "(assert (= (+ x y z) 4)) (assert (= (- x y) 1)) (assert (= (- x z) 2))",
    "bounds, not equalities: 3 <= x + y <= 3, 2 <= x - y <= 2, 0 <= x <= 10":
        "(assert (<= 3 (+ x y))) (assert (<= (+ x y) 3)) (assert (<= 2 (- x y))) (assert (<= (- x y) 2))"
        " (assert (<= 0 x)) (assert (<= x 10))",
    "over an application: f(x) + y = 3, f(x) - y = 2":
        "(assert (= (+ (f x) y) 3)) (assert (= (- (f x) y) 2))",
    "an application between an even term and 3: 2x = f(y), f(y) = 3":
        "(assert (= (* 2 x) (f y))) (assert (= (f y) 3))",
    "a rounded sum in each case of a split":
        "(assert (or p (= (+ x y) 3))) (assert (or p (= (- x y) 2)))"
        " (assert (or (not p) (= (+ x z) 5))) (assert (or (not p) (= (- x z) 2)))",
    "through an integer ite: 2x = (ite p y 3), y = 5":
        "(assert (= (* 2 x) (ite p y 3))) (assert (= y 5))",
    "4x = (ite p 1 3)":
        "(assert (= (* 4 x) (ite p 1 3)))",
}

# Refuted through an `euf` lemma that concludes an equality without an integer root (the base
# normalizer: "euf lemma not justified"). The first three certified before iteration 170, when
# the conclusion was an ordinary atom and the lemma a split step.
NO_INTEGER_ROOT = {
    "3y = 12x under an ite, y = 1":
        "(assert (ite p (= (* 3 y) (* 12 x)) (> x z))) (assert (<= y 1)) (assert (>= y 1))"
        " (assert (<= (ite p x y) 2)) (assert (>= (ite p x y) 2)) (assert (>= x z))",
    "the same with atoms Z3 divides":
        "(assert (ite p (= (* 3 y) (* 12 x)) (> (* 12 x) (* 12 z)))) (assert (= (* 2 y) 2))"
        " (assert (= (+ (* (- 2) (ite p x y)) (* 2 y)) (- 2))) (assert (>= x z))",
    "the same under a conjunction":
        "(assert (and (ite p (= (* 3 y) (+ (* 3 x) (* 9 x))) (> (+ (* 12 x) (* (- 12) z)) 0)) (= (* 2 y) 2)))"
        " (assert (= (+ (* (- 2) (ite p x y)) (* 2 y)) (- 2)))",
    "x is even and odd: x = 2y, x = 2z + 1":
        "(assert (= x (* 2 y))) (assert (= x (+ (* 2 z) 1)))",
    "f(x) is even and odd: f(x) = 2y, f(x) = 2z + 1":
        "(assert (= (f x) (* 2 y))) (assert (= (f x) (+ (* 2 z) 1)))",
    "f(x) is even and odd, in one case of a split":
        "(assert (or p (= (f x) (* 2 y)))) (assert (or p (= (f x) (+ (* 2 z) 1)))) (assert (not p))",
}

# Certificates of satisfiable problems, made from the certificate of an input: (input, what to
# change in the certificate's nodes, the same change made to the input, a model of it). REALS turns
# every Int variable into a Real one; a pair (pattern, replacement) rewrites one node line, here a
# numeral that the assertions use.
REAL_DECLARATIONS = "(declare-const p Bool) (declare-const x Real) (declare-const y Real) (declare-const z Real)" \
                    " (declare-const w Real) (declare-fun f (Real) Int)\n"
SATISFIABLE = [
    ("two equalities: x + y = 3, x - y = 2 (2x = 5)", REALS, None, "x = 5/2, y = 1/2"),
    ("two equalities: x + y = 3, x - y = 2 (2x = 5)", (r"k 3$", "k 4"),
     "(assert (= (+ x y) 4)) (assert (= (- x y) 2))", "x = 3, y = 1"),
    ("three equalities: x + y + z = 4, x - y = 1, x - z = 2 (3x = 7)", REALS, None, "x = 7/3, y = 4/3, z = 1/3"),
    ("three equalities: x + y + z = 4, x - y = 1, x - z = 2 (3x = 7)", (r"k 4$", "k 3"),
     "(assert (= (+ x y z) 3)) (assert (= (- x y) 1)) (assert (= (- x z) 2))", "x = 2, y = 1, z = 0"),
    ("bounds, not equalities: 3 <= x + y <= 3, 2 <= x - y <= 2, 0 <= x <= 10", REALS, None, "x = 5/2, y = 1/2"),
    ("bounds, not equalities: 3 <= x + y <= 3, 2 <= x - y <= 2, 0 <= x <= 10", (r"k 3$", "k 4"),
     "(assert (<= 4 (+ x y))) (assert (<= (+ x y) 4)) (assert (<= 2 (- x y))) (assert (<= (- x y) 2))"
     " (assert (<= 0 x)) (assert (<= x 10))", "x = 3, y = 1"),
    ("an application between an even term and 3: 2x = f(y), f(y) = 3", REALS, None, "x = 3/2, f(y) = 3"),
    ("an application between an even term and 3: 2x = f(y), f(y) = 3", (r"k 3$", "k 4"),
     "(assert (= (* 2 x) (f y))) (assert (= (f y) 4))", "x = 2, f(y) = 4"),
    ("x is even and odd: x = 2y, x = 2z + 1", REALS, None, "x = 1, y = 1/2, z = 0"),
    ("x is even and odd: x = 2y, x = 2z + 1", (r"k 1$", "k 2"),
     "(assert (= x (* 2 y))) (assert (= x (+ (* 2 z) 2)))", "x = 2, y = 1, z = 0"),
]


def source_of(assertions, declarations=DECLARATIONS):
    return declarations + assertions + "\n(check-sat)\n"


def satisfiable(source):
    """Z3's answer on an SMT-LIB script is sat."""
    import z3
    solver = z3.Solver()
    solver.add(z3.parse_smt2_string(source))
    return solver.check() == z3.sat


class CheckerRoundedSumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()
        if str(lean_arena.CHECKER_DIR) not in sys.path:
            sys.path.insert(0, str(lean_arena.CHECKER_DIR))

    def certified(self, source):
        """The certificate of an input the verified route accepts."""
        log = clause_log(source)
        result = verified(source, log)
        self.assertTrue(result["accepted"], "the verified route does not check the input: %s\nclause log:\n%s"
                        % (result["detail"], log))
        self.assertTrue(reference(result["certificate"]),
                        "refcheck.py does not accept the certificate z3check accepts:\n" + result["certificate"])
        return result["certificate"]

    def test_inputs_refuted_by_a_rounded_sum_of_premises_certify(self):
        for inputs in (ROUNDED_SUMS, NO_INTEGER_ROOT):
            for name, assertions in inputs.items():
                with self.subTest(name):
                    self.certified(source_of(assertions))

    def test_a_sum_is_rounded_for_integers_only_and_no_further_than_they_allow(self):
        inputs = dict(ROUNDED_SUMS)
        inputs.update(NO_INTEGER_ROOT)
        certificates = {}
        for name, change, changed_assertions, model in SATISFIABLE:
            with self.subTest(input=name, change=change, model=model):
                changed_source = source_of(inputs[name], REAL_DECLARATIONS) if change == REALS \
                    else source_of(changed_assertions)
                self.assertTrue(satisfiable(changed_source),
                                "the changed problem was meant to be satisfiable:\n" + changed_source)
                if name not in certificates:
                    certificates[name] = None  # asked for once: a refused input fails every change of it
                    certificates[name] = self.certified(source_of(inputs[name]))
                certificate = certificates[name]
                self.assertIsNotNone(certificate, "the verified route does not check the unchanged input")
                forged = changed(certificate, change)
                if change != REALS:  # the rewritten numeral is one the assertions use
                    node = int(re.search(r"(?m)^n (\d+) " + change[0], certificate).group(1))
                    self.assertIn(node, asserted_nodes(certificate),
                                  "the changed node is not part of an assertion:\n" + certificate)
                accepted, summary = z3check(forged)
                self.assertFalse(accepted, "z3check refuted a satisfiable problem (%s): %s\n%s"
                                 % (model, summary, forged))
                self.assertFalse(reference(forged), "refcheck.py refuted a satisfiable problem (%s):\n%s"
                                 % (model, forged))


if __name__ == "__main__":
    unittest.main()
