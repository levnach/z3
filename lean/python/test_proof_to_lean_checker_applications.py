"""The verified checker z3check on inputs with uninterpreted function applications.

Direct tests of the verified route (lean/checker/z3cert.py, which is not trusted, then the
executable z3check built from lean/Z3Checker) on whole small inputs, next to the per-step tests
of the Lean Arena (test_proof_to_lean_arena.py).

The inputs are chosen so that their refutations need nothing about the functions: Z3's clause
logs hold input clauses, unit propagation and linear-arithmetic lemmas (farkas, bound,
implied-eq) over the terms (f x), (g x y), (f (g x 1)), and no congruence lemma (hint euf). An
application is then an opaque term of the linear forms, as an arithmetic ite already is. Until
iteration 168 z3cert.py stopped on the first application with "unsupported operator: f", and
on its declaration in the log with "uninterpreted function in the log: f".

What each test asserts:
- the normalizer writes a certificate with every step justified and no obligation, and z3check
  derives the empty clause from it;
- an application is a node of the certificate's graph, not a variable: the variables of the
  certificate (node kinds iv, rv, bv) are the constants the input declares. Renaming (f x) to a
  fresh variable in the normalizer would put the application outside what z3check's theorem is
  about, and leave nothing for a congruence rule to read;
- a wrong variant of the same input is not accepted (an assertion removed; two applications of
  one function to different arguments taken for the same term).
"""

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import lean_arena
import proof_certificate
import proof_clause_log

DECLARATIONS = """
(declare-const p Bool) (declare-const x Int) (declare-const y Int)
(declare-fun f (Int) Int) (declare-fun g (Int Int) Int)
"""
CONSTANTS = {"p", "x", "y"}

# Input clauses, unit propagation and one Farkas lemma over (f (g x 1)) and (g y (f x)).
NESTED = [
    "(assert (or p (> (f (g x 1)) (g y (f x)))))",
    "(assert (or (not p) (> (f (g x 1)) (+ (g y (f x)) 2))))",
    "(assert (<= (f (g x 1)) (g y (f x))))",
]

# (f x) and (g x y) bound each other from both sides and differ: farkas, bound and implied-eq
# lemmas over the two terms.
SQUEEZED = [
    "(assert (not (= (f x) (g x y))))",
    "(assert (<= (f x) (g x y)))",
    "(assert (>= (f x) (g x y)))",
]

# Satisfiable: f may map x below y. The log claims a contradiction from (f x) < (f y) alone,
# which only holds when the two applications are the same term.
APART = ["(assert (< (f x) (f y)))"]
APART_FORGED_LOG = """
(declare-fun x () Int)
(declare-fun y () Int)
(declare-fun f (Int) Int)
(define-const $1 Int (f x))
(define-const $2 Int (f y))
(define-const $3 Bool (< $1 $2))
(assume $3)
(declare-fun farkas (Int Bool) Proof)
(define-const $4 Proof (farkas 1 $3))
(infer $4)
"""


def source_of(assertions):
    return DECLARATIONS + "\n".join(assertions) + "\n(check-sat)\n"


def clause_log(source):
    """Z3's sat.smt clause log of an input, as the Lean Arena takes it."""
    commands, _, _ = proof_certificate.query_snapshot(source, None)
    return proof_clause_log.run_clause_log(proof_certificate.default_z3_executable(), commands, 60, 4096)


def verified(source, log):
    """The verified route on an input and a clause log: dict(accepted, detail, certificate).
    Accepted means that the normalizer justified every step without an obligation and that
    z3check derived the empty clause from its certificate."""
    if str(lean_arena.CHECKER_DIR) not in sys.path:
        sys.path.insert(0, str(lean_arena.CHECKER_DIR))
    import z3cert
    try:
        text, stats, done = z3cert.certificate(source, log)
    except Exception as error:  # noqa: BLE001 -- whatever the normalizer raises, the input is not checked
        return dict(accepted=False, detail="normalizer: %s: %s" % (type(error).__name__, error), certificate=None)
    if not done or stats.get("x") or stats.get("o"):
        return dict(accepted=False, detail="normalizer: empty clause %s, steps %s" % (
            "derived" if done else "not derived", stats), certificate=text)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "input.cert"
        path.write_text(text, encoding="utf-8")
        result = subprocess.run([str(lean_arena.Z3CHECK), str(path)], capture_output=True, text=True, timeout=120)
    lines = result.stdout.strip().splitlines()
    summary = lines[0] if lines else result.stderr.strip()[:300]
    accepted = result.returncode == 0 and summary.startswith("empty clause derived") \
        and " failed 0," in summary and summary.endswith("obligations 0")
    return dict(accepted=accepted, detail="z3check: " + summary, certificate=text)


def variables(certificate):
    """The names of the variable nodes of a certificate (`n ID iv|rv|bv NAME`)."""
    return {match.group(1).strip() for match in re.finditer(r"(?m)^n \d+ (?:iv|rv|bv) (.*)$", certificate)}


class CheckerApplicationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()

    def certifies(self, assertions):
        source = source_of(assertions)
        log = clause_log(source)
        self.assertRegex(log, r"\(declare-fun [fg] \(Int", "the clause log mentions no application:\n" + log)
        self.assertNotIn("(declare-fun euf", log,
                         "the input was chosen so that its refutation has no congruence lemma:\n" + log)
        result = verified(source, log)
        self.assertTrue(result["accepted"], "the verified route does not check the input: %s\nclause log:\n%s"
                        % (result["detail"], log))
        self.assertLessEqual(variables(result["certificate"]), CONSTANTS,
                             "an application must be a node of the graph over its arguments, not a variable")
        return source, log

    def test_nested_applications_in_clauses_and_a_farkas_lemma(self):
        _, log = self.certifies(NESTED)
        # Without the third assertion nothing justifies the log's input clause for it.
        weaker = verified(source_of(NESTED[:2]), log)
        self.assertFalse(weaker["accepted"], "accepted without the assertion the refutation rests on: %s"
                         % weaker["detail"])

    def test_applications_squeezed_to_an_equality(self):
        self.certifies(SQUEEZED)
        # (f x) and (f y) are different terms: (f x) < (f y) alone is satisfiable.
        forged = verified(source_of(APART), APART_FORGED_LOG)
        self.assertFalse(forged["accepted"], "(f x) < (f y) was refuted, as if (f x) and (f y) were one term: %s"
                         % forged["detail"])


if __name__ == "__main__":
    unittest.main()
