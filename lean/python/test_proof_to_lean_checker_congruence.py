"""The verified checker z3check on refutations that need congruence: x = y gives f(x) = f(y).

The verified route is lean/checker/z3cert.py (the normalizer, not trusted), then the executable
z3check built from lean/Z3Checker, whose theorem check_sound is about the certificate's graph.
Since iteration 168 an application of an uninterpreted function is a node of that graph, valued
by an interpretation of its symbol at the values of its arguments, so congruence holds in the
semantics (`value_app` in Z3Checker/Proof/Node.lean). The checker has no step that uses it: an
application is a variable of its own in the linear forms, and nothing relates (f x) to (f y).
Z3's clause log justifies such a lemma with the hint euf and one `cc` term per congruence,

    (define-const $13 Proof (cc (= (f y) (f x))))
    (define-const $14 Proof (euf (not (= (f x) (f y))) (= x y) $13))
    (infer (not (= x y)) (= (f x) (f y)) $14)

and the normalizer writes it as an `x` step, "euf lemma not justified": the input is rejected.
On the SMT-LIB sample that is where six QF_UFLIA files stop (EufLaArithmetic medium12, hard5,
hard16, hard17 among them); the Lean Arena shows it as `log euf cc / with applications` FAIL on
the verified route (test_proof_to_lean_arena, data/arena/rules/log-euf-cc).

What the tests assert, on whole inputs:
- the normalizer justifies every step without an obligation and z3check derives the empty clause
  from its certificate; lean/checker/refcheck.py, the reference checker, reads that certificate
  the same way;
- an application stays a node of the graph over its arguments: the variables of the certificate
  are the constants the input declares. Identifying (f x) and (f y) in the normalizer, or
  renaming them to variables, would move the congruence out of what the theorem covers;
- a certificate whose nodes are changed into a satisfiable problem is not accepted (another
  function symbol, arguments in other positions, a bound where the equality was, an
  application of another kind), and neither is a clause log that claims a congruence that does
  not hold. These pass before the fix for the wrong reason (nothing with a `cc` is accepted);
  they are here for the step the fix adds.

The inputs are over Int and Real arguments and values. Out of this module's reach, and not
asserted: Bool arguments up to commutativity (`comm` terms), arguments that Z3 rewrites
((+ y 1) of the input is (+ 1 y) in the log), Bool-valued functions and uninterpreted sorts,
which z3cert.py refuses.
"""

import re
import sys
import unittest
from pathlib import Path

import lean_arena
import proof_certificate
import proof_clause_log
from test_proof_to_lean_checker_applications import clause_log, variables, verified
from test_proof_to_lean_checker_cut import asserted_nodes, reference, z3check

DECLARATIONS = """
(declare-const p Bool) (declare-const x Int) (declare-const y Int) (declare-const z Int)
(declare-const a Real) (declare-const b Real)
(declare-fun f (Int) Int) (declare-fun f2 (Int) Int) (declare-fun g (Int Int) Int)
(declare-fun h (Real) Real) (declare-fun k (Real Int) Real)
"""
CONSTANTS = {"p", "x", "y", "z", "a", "b"}

# One lemma, one congruence: each argument pair is one term twice or an equality the input asserts.
DIRECT = {
    "unary": ["(= x y)", "(not (= (f x) (f y)))"],
    "one argument of two": ["(= x y)", "(not (= (g x z) (g y z)))"],
    "both arguments": ["(= x y)", "(= y z)", "(not (= (g x y) (g y z)))"],
    "Real": ["(= a b)", "(not (= (h a) (h b)))"],
    "mixed sorts": ["(= a b)", "(= x y)", "(not (= (k a x) (k b y)))"],
    "numeral argument": ["(= y 0)", "(not (= (f y) (f 0)))"],
}

# The congruence is one part of the refutation: several `cc` terms in one lemma, argument
# equalities that follow from the lemma's literals by transitivity or from two bounds, a
# conclusion used by transitivity or by a linear-arithmetic lemma, several lemmas.
LONGER = {
    "nested": ["(= x y)", "(not (= (f (f x)) (f (f y))))"],
    "through another function": ["(= x y)", "(not (= (f (g x z)) (f (g y z))))"],
    "arguments equal by transitivity": ["(= x y)", "(= y z)", "(not (= (f x) (f z)))"],
    "conclusion used by transitivity": ["(= x y)", "(= (f x) z)", "(not (= (f y) z))"],
    "strict bound": ["(= x y)", "(< (f x) (f y))"],
    "arguments equal by two bounds": ["(<= x y)", "(>= x y)", "(< (f x) (f y))"],
    "two cases": ["(or (= x y) (= x z))", "(not (= (f x) (f y)))", "(not (= (f x) (f z)))"],
    "two lemmas": ["(= x y)", "(or (not (= (f x) (f y))) (not (= (g x x) (g y y))))"],
    "under a disjunction": ["(or (= x y) p)", "(or (= x y) (not p))", "(< (f y) (f x))"],
}

# A file of the SMT-LIB sample (z3test regressions/smtlib-sample, QF_UFLIA/mathsat/EufLaArithmetic/
# medium, 5,600 bytes): arithmetic modulo 12 over the functions Succ, Pred and Sum. Checked as
# lean/checker/z3log.py prepares it, on the trimmed clause log: 169 euf lemmas of 12 to 15
# literals and 8 or 10 `cc` terms each (congruences of Sum, Pred and Succ, 750, 412 and 169 of
# them, and one of `=` itself per lemma: (= (= x 12) (= z 12))); in none are all the argument
# equalities literals of the lemma. Also 113 unit propagations, 11 Farkas lemmas, 211 input clauses.
# Base (2026-12-18): clause log 0.03 s, trim 0.05 s, normalizer 0.3 s, 169 `x` steps.
BENCHMARK = Path(__file__).resolve().parent / "data" / "QF_UFLIA_EufLaArithmetic_medium12.smt2"

# Clause logs written by hand for satisfiable inputs: PREMISE and LEFT != RIGHT are asserted, and
# the log derives LEFT = RIGHT from PREMISE by an euf lemma with (cc (= LEFT RIGHT)).
LOG = """
(declare-fun x () Int)
(declare-fun y () Int)
(declare-fun z () Int)
(declare-fun f (Int) Int)
(declare-fun f2 (Int) Int)
(declare-fun g (Int Int) Int)
(define-const $1 Bool {premise})
(define-const $2 Int {left})
(define-const $3 Int {right})
(define-const $4 Bool (= $2 $3))
(define-const $5 Bool (not $4))
(assume $1)
(assume $5)
(declare-fun euf (Bool Bool Proof) Proof)
(declare-fun cc (Bool) Proof)
(define-const $6 Proof (cc $4))
(define-const $7 Proof (euf $5 $1 $6))
(infer (not $1) $4 $7)
(declare-fun rup () Proof)
(infer $4 rup)
(infer rup)
"""
# The same log for a congruence that holds: the route accepts it, so the ones below are refused
# for what they claim, not for how they are written.
GENUINE = ("(= x y)", "(f x)", "(f y)")
# (premise, left, right, a model of premise and left != right)
FORGED = [
    ("(= x y)", "(f x)", "(f2 y)", "two functions: x = y = 0, f 0 = 0, f2 0 = 1"),
    ("(= x y)", "(g x z)", "(g z y)", "arguments in other positions: x = y = 0, z = 1, g 0 1 = 0, g 1 0 = 1"),
    ("(= x y)", "(g x z)", "(g y x)", "the second arguments differ: x = y = 0, z = 1, g 0 1 = 0, g 0 0 = 1"),
    ("(= x z)", "(f x)", "(f y)", "an equality of other terms: x = z = 0, y = 1, f 0 = 0, f 1 = 1"),
    ("(<= x y)", "(f x)", "(f y)", "a bound, not an equality: x = 0, y = 1, f 0 = 0, f 1 = 1"),
    ("(= (f x) (f y))", "x", "y", "congruence backwards: x = 0, y = 1, f constant"),
]


def source_of(assertions):
    return DECLARATIONS + "\n".join("(assert %s)" % assertion for assertion in assertions) + "\n(check-sat)\n"


def node_lines(certificate):
    """{node id: (kind, [argument texts], the text after ` ; ` or None)} of a certificate."""
    out = {}
    for match in re.finditer(r"(?m)^n (\d+) (\S+)(.*)$", certificate):
        rest, _, name = match.group(3).partition(" ; ")
        out[int(match.group(1))] = (match.group(2), rest.split(), name or None)
    return out


def variable(certificate, name):
    """The node of the variable `name`."""
    found = [node for node, (kind, args, _) in node_lines(certificate).items()
             if kind in ("iv", "rv", "bv") and args == [name]]
    assert len(found) == 1, "%d variable nodes named %s:\n%s" % (len(found), name, certificate)
    return found[0]


def application(certificate, arguments):
    """The application node of the assertions whose arguments are the nodes `arguments` (its line:
    n ID fi|fr F A..)."""
    wanted, asserted = [str(argument) for argument in arguments], asserted_nodes(certificate)
    found = [node for node, (kind, args, _) in node_lines(certificate).items()
             if kind in ("fi", "fr") and args[1:] == wanted and node in asserted]
    assert len(found) == 1, "%d applications to the nodes %s:\n%s" % (len(found), wanted, certificate)
    return found[0]


def with_node(certificate, node, change):
    """The certificate with the line of `node` rewritten: change(kind, args) -> (kind, args)."""
    kind, args, name = node_lines(certificate)[node]
    kind, args = change(kind, list(args))
    line = "n %d %s %s" % (node, kind, " ".join(args)) + (" ; " + name if name is not None else "")
    text, count = re.subn(r"(?m)^n %d .*$" % node, lambda _: line, certificate)
    assert count == 1
    return text


def other_function(certificate, node):
    """The application `node` as an application of a function number the certificate does not use."""
    numbers = [int(args[0]) for kind, args, _ in node_lines(certificate).values() if kind in ("fi", "fr")]
    return with_node(certificate, node, lambda kind, args: (kind, [str(max(numbers) + 1)] + args[1:]))


def bound_for_equality(certificate, left, right):
    """The equality of the variables left and right as the bound left <= right, wherever it is a
    node: (= left right) becomes (<= left right) and (= right left) becomes (>= right left). The
    assertions hold one of them; the normalizer may have added the other for a step of its own,
    and a step that read it as an equality now reads a bound."""
    pair = [str(variable(certificate, left)), str(variable(certificate, right))]
    found = [node for node, (kind, args, _) in node_lines(certificate).items()
             if kind == "=" and sorted(args) == sorted(pair)]
    assert found and set(found) & asserted_nodes(certificate), \
        "no asserted equality of %s and %s:\n%s" % (left, right, certificate)
    for node in found:
        certificate = with_node(certificate, node, lambda kind, args: ("<=" if args == pair else ">=", args))
    return certificate


# Certificates of satisfiable problems, made from the certificate of an input of DIRECT or LONGER
# by rewriting node lines: (input, what is changed, the change, a model of the changed problem).
# Only node lines change, so this does not depend on how the fix writes its steps. Each was
# checked against a prototype of the step with one check left out (iteration 173, scratch/sloppy.py).
CHANGED = [
    ("unary", "(f y) is an application of another function",
     lambda c: other_function(c, application(c, [variable(c, "y")])), "x = y = 0, f 0 = 0, f' 0 = 1"),
    ("unary", "(f y) is Real-valued, (f x) stays Int-valued",
     lambda c: with_node(c, application(c, [variable(c, "y")]), lambda kind, args: ("fr", args)),
     "x = y = 0 and the function's value at 0 is 1/2: (f x) is its integer part, 0"),
    ("unary", "x <= y is asserted, not x = y", lambda c: bound_for_equality(c, "x", "y"),
     "x = 0, y = 1, f 0 = 0, f 1 = 1"),
    ("one argument of two", "(g y z) is (g z y)",
     lambda c: with_node(c, application(c, [variable(c, "y"), variable(c, "z")]),
                         lambda kind, args: (kind, [args[0], args[2], args[1]])),
     "x = y = 0, z = 1, g 0 1 = 0, g 1 0 = 1"),
    ("Real", "a <= b is asserted, not a = b", lambda c: bound_for_equality(c, "a", "b"),
     "a = 0, b = 1, h 0 = 0, h 1 = 1"),
    ("nested", "the inner (f y) is an application of another function",
     lambda c: other_function(c, application(c, [variable(c, "y")])),
     "x = y = 0, f 0 = 0, f 1 = 1, f' 0 = 1: f (f x) = 0, f (f' y) = 1"),
    ("arguments equal by transitivity", "y <= z is asserted, not y = z", lambda c: bound_for_equality(c, "y", "z"),
     "x = y = 0, z = 1, f 0 = 0, f 1 = 1"),
]


class CheckerCongruenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()
        if str(lean_arena.CHECKER_DIR) not in sys.path:
            sys.path.insert(0, str(lean_arena.CHECKER_DIR))

    def certified(self, source, trim=False):
        """The certificate of an input whose clause log has a congruence and which the verified
        route accepts (on the trimmed clause log if trim)."""
        log = clause_log(source)
        if trim:
            log = str(proof_clause_log.trim_clause_log(proof_certificate.default_z3_executable(), log, 60, 4096))
        self.assertRegex(log, r"\(define-const \S+ Proof \(cc ", "the clause log has no congruence:\n" + log[:4000])
        result = verified(source, log)
        self.assertTrue(result["accepted"], "the verified route does not check the input: %s%s"
                        % (result["detail"], "\nclause log:\n" + log if len(log) < 4000 else ""))
        certificate = result["certificate"]
        self.assertTrue(reference(certificate), "refcheck.py does not accept the certificate z3check accepts")
        return certificate

    def certified_inputs(self, inputs):
        """{name: certificate} of the inputs that certify; a subtest fails for each one that does not."""
        certificates = {}
        for name, assertions in inputs.items():
            with self.subTest(name):
                certificate = self.certified(source_of(assertions))
                self.assertLessEqual(variables(certificate), CONSTANTS,
                                     "an application must be a node of the graph over its arguments, not a variable")
                self.assertRegex(certificate, r"(?m)^n \d+ f[ir] \d+ [\d ]*; [fghk]$")
                certificates[name] = certificate
        return certificates

    def refuses_changed(self, certificates):
        for name, what, change, model in CHANGED:
            if name not in certificates:
                continue  # its subtest failed already
            with self.subTest(changed=name, what=what):
                certificate = change(certificates[name])
                self.assertNotEqual(certificate, certificates[name])
                accepted, summary = z3check(certificate)
                self.assertFalse(accepted, "z3check accepts a satisfiable problem (%s; %s): %s\n%s"
                                 % (what, model, summary, certificate))
                self.assertFalse(reference(certificate), "refcheck.py accepts a satisfiable problem (%s; %s)\n%s"
                                 % (what, model, certificate))

    def test_one_congruence_from_asserted_equalities(self):
        certificates = self.certified_inputs(DIRECT)
        self.assertEqual(sorted(certificates), sorted(DIRECT), "inputs that need one congruence are not certified")
        self.refuses_changed(certificates)

    def test_congruence_within_longer_refutations(self):
        certificates = self.certified_inputs(LONGER)
        self.assertEqual(sorted(certificates), sorted(LONGER), "inputs that need congruence are not certified")
        self.refuses_changed(certificates)
        with self.subTest("the hand-written log of a congruence that holds"):
            premise, left, right = GENUINE
            result = verified(source_of([premise, "(not (= %s %s))" % (left, right)]),
                              LOG.format(premise=premise, left=left, right=right))
            self.assertTrue(result["accepted"], result["detail"])
        for premise, left, right, model in FORGED:
            with self.subTest(forged=model):
                result = verified(source_of([premise, "(not (= %s %s))" % (left, right)]),
                                  LOG.format(premise=premise, left=left, right=right))
                self.assertFalse(result["accepted"], "a congruence that does not hold was accepted (%s): %s\n%s"
                                 % (model, result["detail"], result["certificate"]))

    def test_a_benchmark_with_congruence_lemmas_certifies(self):
        source = BENCHMARK.read_text(encoding="utf-8")
        certificate = self.certified(source, trim=True)
        self.assertLessEqual(variables(certificate), {"x", "y", "z"},
                             "Succ, Pred and Sum must stay applications in the certificate")
        self.assertEqual(set(re.findall(r"(?m)^n \d+ fi \d+ [\d ]*; (\w+)$", certificate)), {"Succ", "Pred", "Sum"})


if __name__ == "__main__":
    unittest.main()
