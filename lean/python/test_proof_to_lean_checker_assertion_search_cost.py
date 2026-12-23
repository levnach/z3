"""The normalizer of the verified route looking for the assertion that an input clause comes from.

The verified route is Z3's sat.smt clause log, the normalizer lean/checker/z3cert.py (not
trusted) and the compiled checker z3check. For every clause that the log assumes, the
normalizer writes a step `a ID ASSERTION LITERALS` that names an assertion of the input which
implies the clause by its keys; the checker checks that one implication. The log does not say
which assertion a clause comes from, so the normalizer looks for it (`find_assertion`): it
takes every assertion that shares a variable or an application with the clause, in the order
of the input, and asks `Keys.implies` of each until one answers yes. A candidate that does not
imply the clause costs a walk over all of its keys, and the walk starts again for the next
clause. So a clause costs the size of every assertion over its variables that stands before
its own, and an input costs the product of its clauses and those sizes.

Measured 2026-12-23 (Apple M-series, build of 000a618a3, each stage in a process of its own;
`state/iter-184/scratch/run_stage.py`, `timers.py`, `who.py`, `bench.py`, `fam.py`):

- QF_UF 2018-Goel-hwbench/QF_UF_sokoban.3.prop1_ab_br_max (1,391,629 bytes, 7,643 assertions;
  certifies): solve 0.5 s, trim 1.1 s, z3check 0.07 s, the normalizer 3.35 s; 2.65 s of it is
  `find_assertion` for the 1,463 assumed clauses. The input asserts `distinct` over 209
  elements of a sort twice (the values of a 32-bit register): a conjunction of 21,736
  disequalities by its key, and a candidate for most clauses, which are about those elements.
  Before a clause's own assertion is reached, 40 candidates are asked on average (59,422 in
  all) and 27.2 million keys are walked, nearly all of them in the two `distinct` assertions.
- The same file reduced to the assertions its refutation uses (BENCHMARK below; 203,970 bytes,
  1,391 assertions, 1,458 assumed clauses; certifies): the normalizer 3.06 s, 2.61 s of it in
  `find_assertion` (31,514 candidates asked, 22 a clause; 27.1 million keys walked), 53.5
  million Python-level calls.

"Prototype" below is the tree's normalizer with `find_assertion` replaced at run time
(`state/iter-184/scratch/proto.py`, 40 lines, not for merging as it is): one index over all
the assertions, key -> the assertions that have the key as a conjunct or as a member of a
conjunct that is a disjunction; the assertions found there under the clause's keys are asked
first, and the walk over every candidate is kept for a clause that none of them implies. It
writes a certificate of the same size and steps that z3check accepts: the reduced benchmark in
0.45 s instead of 3.06 s (`find_assertion` 0.01 s, 2.03 million calls); its counts are the
"prototype" numbers in the comments on the bounds.

The tests count the Python-level calls the normalizer makes for a whole certificate
(`sys.setprofile`, the `normalized` helper of test_proof_to_lean_checker_farkas_cost.py): the
count does not depend on the machine. A count stops at its bound, so a failing run is short.

- the benchmark, reduced: data/QF_UF_hwbench_sokoban.3.prop1_reduced.smt2;
- `cells_source(cells, values, conjoined)`, the benchmark's shape generated: `values`
  elements c_j of a sort, pairwise distinct by one `distinct` assertion that is stated first,
  and `cells` cells that the refutation needs one by one; the clauses of cell i are about the
  elements c_(i mod values) and the next one. With many values the `distinct` is the wide
  assertion that every clause passes; with two values every clause shares an element with
  every other, so the candidates of a clause are all the clauses before it.

What a search must still find is in AssertionSearchTests (logs written by hand; they pass
before the change): a clause that an assertion implies only through a disjunction of
conjunctions, under nested conjunctions, as a weaker clause, behind other assertions over the
same variables, and a pair of a `distinct`.
"""

import unittest
from pathlib import Path

import lean_arena
import lean_test_support
from test_proof_to_lean_checker_farkas_cost import normalized, trimmed_log, z3check

BENCHMARK = Path(__file__).resolve().parent / "data" / "QF_UF_hwbench_sokoban.3.prop1_reduced.smt2"

# The calls allowed on the reduced benchmark (7,330 nodes, 1,458 assumed clauses, 4,239 steps).
# Measured 2026-12-23: 53,456,639, of which the search for the assertions of the assumed
# clauses is all but 2 million; prototype 2,031,267.
BENCHMARK_CALLS = 8_000_000

# The elements of the benchmark's wide `distinct` (209: 21,736 pairs), and of a narrow one.
WIDE, NARROW = 209, 16

# The calls allowed for each pair that a `distinct` has more than a narrower one, the cells
# being the same: what it costs to read the pair and make its key, once. Measured 2026-12-23
# at 300 cells, 209 values against 16 (21,616 pairs more): 1,218 calls a pair (792,650 ->
# 26,968,772 calls: every pair is walked again for nearly every clause); prototype 21.4
# (390,424 -> 853,191). At 2,000 cells: 7,551 a pair (14,591,719 -> 177,825,957, 9.3 s
# uncounted); prototype 21.3 (2,561,608 -> 3,022,929, 0.6 s).
CALLS_PER_PAIR = 100
CELLS = 300
LARGE_CELLS = 2000

# Cells over two values, every clause sharing an element with every other: 4 times the cells
# may cost 6 times the calls. Measured 2026-12-23: 788,899 -> 8,398,041 calls (10.6 times; the
# candidates asked grow with the square); prototype 338,083 -> 1,344,975 (3.98 times).
SHARED_SIZES = (250, 1000)
SHARED_GROWTH = 6


def cells_source(cells, values, conjoined):
    """`values` elements c_j of a sort U, pairwise distinct (one `distinct`, the first
    assertion), and `cells` cells. Cell i has a register x_i : U and Booleans s_i, t_i:
        (or (not s_i) (= x_i c_a))   (or (not s_i) (= x_i c_b))   a = i mod values, b = a + 1
        (or s_i (not t_i) t_(i+1))
    one assertion each, or with `conjoined` one conjunction for the cell. With (or s_0 t_0) and
    (or s_0 (not t_cells)) the input is unsatisfiable: every s_i is false by an equality lemma
    over a pair of the distinct, so t_0, ..., t_cells are true. Every cell is used, and no
    assertion is a unit, so Z3 restates none of them."""
    lines = ["(set-logic QF_UF)", "(declare-sort U 0)"]
    lines += ["(declare-const c%d U)" % j for j in range(values)]
    for i in range(cells):
        lines += ["(declare-const x%d U)" % i, "(declare-const s%d Bool)" % i, "(declare-const t%d Bool)" % i]
    lines.append("(declare-const t%d Bool)" % cells)
    lines.append("(assert (distinct %s))" % " ".join("c%d" % j for j in range(values)))
    for i in range(cells):
        a, b = i % values, (i + 1) % values
        clauses = ["(or (not s%d) (= x%d c%d))" % (i, i, a), "(or (not s%d) (= x%d c%d))" % (i, i, b),
                   "(or s%d (not t%d) t%d)" % (i, i, i + 1)]
        if conjoined:
            lines.append("(assert (and %s))" % " ".join(clauses))
        else:
            lines += ["(assert %s)" % clause for clause in clauses]
    lines += ["(assert (or s0 t0))", "(assert (or s0 (not t%d)))" % cells, "(check-sat)"]
    return "\n".join(lines) + "\n"


def pairs(values):
    """The disequalities of a `distinct` over `values` elements."""
    return values * (values - 1) // 2


def assumed(log):
    """The clauses that a clause log assumes."""
    return sum(1 for line in log.splitlines() if line.startswith("(assume "))


def step_lines(certificate, kind):
    """The steps of one kind in a certificate, as lists of words."""
    return [line.split() for line in certificate.splitlines() if line.startswith(kind + " ")]


# What the search finds, whatever it costs: (what, the input, the clause log, the assertion
# that the `a` step of each assumed clause names, in the order of the log).
BOOLS = "(declare-const a Bool) (declare-const b Bool) (declare-const c Bool) (declare-const d Bool)\n"
LOG_BOOLS = "(declare-fun a () Bool)\n(declare-fun b () Bool)\n(declare-fun c () Bool)\n(declare-fun d () Bool)\n"
RUP = "(declare-fun rup () Proof)\n(infer rup)\n"
FOUND = [
    ("a disjunction of conjunctions that each have the literal",
     BOOLS + "(assert (or (and a b) (and a c)))\n(assert (not a))\n",
     LOG_BOOLS + "(assume a)\n(assume (not a))\n" + RUP, [0, 1]),
    ("a disjunction of conjunctions, a literal of the clause in each",
     BOOLS + "(assert (or (and a b) (and c d) (and b d)))\n(assert (not b))\n(assert (not d))\n",
     LOG_BOOLS + "(assume b d)\n(assume (not b))\n(assume (not d))\n" + RUP, [0, 1, 2]),
    ("a conjunct under nested conjunctions",
     BOOLS + "(assert (and a (and b (and (or c d) a))))\n(assert (and (not c) (not d)))\n",
     LOG_BOOLS + "(assume c d)\n(assume (not c))\n(assume (not d))\n" + RUP, [0, 1, 1]),
    ("a disjunction under a disjunction",
     BOOLS + "(assert (or a (or b c)))\n(assert (and (not a) (not b) (not c)))\n",
     LOG_BOOLS + "(assume a b c)\n(assume (not a))\n(assume (not b))\n(assume (not c))\n" + RUP, [0, 1, 1, 1]),
    ("a weaker clause than the assertion",
     BOOLS + "(assert (or a b))\n(assert (and (not a) (not b) (not c)))\n",
     LOG_BOOLS + "(assume a b c)\n(assume (not a))\n(assume (not b))\n(assume (not c))\n" + RUP, [0, 1, 1, 1]),
    # the first three assertions share every variable of the clause and do not imply it
    ("behind assertions over the same variables",
     BOOLS + "(assert (or a b c d))\n(assert (and (or a b c) (or a (not b)) (or (not a) d)))\n"
     "(assert (or (and a c) (and c d)))\n(assert (or a b))\n(assert (not a))\n(assert (not b))\n",
     LOG_BOOLS + "(assume a b)\n(assume (not a))\n(assume (not b))\n" + RUP, [3, 4, 5]),
    ("a pair of a distinct, and clauses over its elements behind it",
     "(declare-sort U 0) (declare-const c0 U) (declare-const c1 U) (declare-const c2 U) (declare-const c3 U)\n"
     "(declare-const x U) (declare-const s Bool)\n"
     "(assert (distinct c0 c1 c2 c3))\n(assert (or (not s) (= x c1)))\n(assert (or (not s) (= x c3)))\n(assert s)\n",
     "(declare-sort U 0)\n(declare-fun c1 () U)\n(declare-fun c3 () U)\n(define-const $1 Bool (= c1 c3))\n"
     "(assume (not $1))\n(declare-fun s () Bool)\n(declare-fun x () U)\n(define-const $2 Bool (= x c1))\n"
     "(assume (not s) $2)\n(define-const $3 Bool (= x c3))\n(assume (not s) $3)\n(assume s)\n"
     "(declare-fun euf (Bool Bool Bool Proof) Proof)\n(declare-fun cc (Bool) Proof)\n"
     "(define-const $4 Bool (= $1 $3))\n(define-const $5 Proof (cc $4))\n(define-const $6 Bool (not $1))\n"
     "(define-const $7 Proof (euf $6 $3 $2 $5))\n(infer $1 (not $3) (not $2) $7)\n" + RUP, [0, 1, 2, 3]),
]


def certificate_of(source, log):
    """(the certificate, the step counts, whether the empty clause is derived) of the
    normalizer on an input and a clause log, uncounted."""
    import sys
    if str(lean_arena.CHECKER_DIR) not in sys.path:
        sys.path.insert(0, str(lean_arena.CHECKER_DIR))
    import z3cert
    return z3cert.certificate(source, log)


class AssertionSearchTests(unittest.TestCase):
    """What is found, with no count of what it costs."""

    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()

    def test_an_assumed_clause_is_found_in_the_assertion_that_implies_it(self):
        """Each assumed clause of a hand-written log is one `a` step that names the one
        assertion implying it, however the implication goes through the assertion's
        conjunctions and disjunctions and whatever stands before it; z3check accepts."""
        for what, source, log, expected in FOUND:
            with self.subTest(what):
                certificate, stats, done = certificate_of(source, log)
                self.assertTrue(done and not stats.get("x") and not stats.get("o"), stats)
                self.assertEqual([int(words[2]) for words in step_lines(certificate, "a")], expected)
                derived, failed, obligations, summary = z3check(certificate)
                self.assertTrue(derived and failed == 0 and obligations == 0, summary)

    def test_a_clause_that_no_assertion_implies_is_not_assumed_from_one(self):
        """`(or a b)` where the input has `(or a b c)` and no unit: no `a` step states it, and
        the certificate is not accepted on it (an obligation, as before)."""
        source = BOOLS + "(assert (or a b c))\n(assert (or (not a) d))\n(assert (or (not b) d))\n(assert (not d))\n"
        log = LOG_BOOLS + "(assume a b)\n(assume (not a) d)\n(assume (not b) d)\n(assume (not d))\n" + RUP
        certificate, stats, done = certificate_of(source, log)
        self.assertEqual(stats.get("o"), 1, stats)
        self.assertEqual([int(words[2]) for words in step_lines(certificate, "a")], [1, 2, 3])
        derived, failed, obligations, summary = z3check(certificate)
        self.assertEqual((failed, obligations), (0, 1), summary)


class AssertionSearchCostTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()

    def certified(self, result, log, what):
        """The run justified every step with no obligation, every assumed clause is one `a` step
        (none is derived another way), and z3check accepts the certificate."""
        stats = result["stats"]
        self.assertTrue(result["done"] and not stats.get("x") and not stats.get("o"),
                        "the normalizer does not justify %s: %s" % (what, stats))
        self.assertEqual(stats.get("a"), assumed(log),
                         "the assumed clauses of %s are not one `a` step each: %s" % (what, stats))
        derived, failed, obligations, summary = z3check(result["certificate"])
        self.assertTrue(derived and failed == 0 and obligations == 0, "z3check on %s: %s" % (what, summary))

    def cells_beside_a_wide_distinct(self, cells):
        """`cells` cells, each a conjunction, beside a `distinct` over NARROW values and over
        WIDE: the pairs that the wide one has more cost at most CALLS_PER_PAIR calls each."""
        counts = []
        for values in (NARROW, WIDE):
            source = cells_source(cells, values, True)
            log = trimmed_log(source)
            self.assertGreaterEqual(assumed(log), 3 * cells, "Z3's refutation does not use every cell: pin another input")
            limit = counts[0] + CALLS_PER_PAIR * (pairs(WIDE) - pairs(NARROW)) if counts else None
            result = normalized(source, log, limit)
            if result["over"]:
                self.fail(
                    "the normalizer made %d calls on %d cells beside a distinct over %d values and more than %d "
                    "beside one over %d (stopped there): over %d calls for each of the %d pairs more. For an "
                    "assumed clause it asks every assertion over the clause's variables, in the order of the "
                    "input, whether it implies the clause, and an assertion that does not is walked whole: "
                    "the %d pairs of the distinct are walked again for nearly each of the %d clauses."
                    % (counts[0], cells, NARROW, limit, WIDE, CALLS_PER_PAIR, pairs(WIDE) - pairs(NARROW),
                       pairs(WIDE), assumed(log)))
            self.certified(result, log, "%d cells beside a distinct over %d values" % (cells, values))
            counts.append(result["calls"])

    def test_a_reduced_hardware_benchmark_finds_its_assertions_within_its_calls(self):
        """QF_UF hwbench sokoban.3.prop1, reduced to the 1,391 assertions its refutation uses
        (two of them `distinct` over 209 elements): the normalizer stays under 8 million calls
        (today 53.5 million, 2.6 of its 3.1 s looking for the assertions of 1,458 clauses),
        every assumed clause is an `a` step, and z3check accepts the certificate."""
        source = BENCHMARK.read_text(encoding="utf-8")
        log = trimmed_log(source)
        result = normalized(source, log, BENCHMARK_CALLS)
        if result["over"]:
            self.fail(
                "the normalizer made more than %d calls on %s (stopped there; 53,456,639 on 2026-12-23). For "
                "each of the %d assumed clauses `find_assertion` asks the assertions over the clause's "
                "variables one after the other, 22 on average, and walks the 21,736 disequalities of a "
                "`distinct` over 209 elements whenever that assertion stands before the clause's own."
                % (BENCHMARK_CALLS, BENCHMARK.name, assumed(log)))
        self.certified(result, log, BENCHMARK.name)

    def test_a_wide_distinct_is_read_once_not_for_every_clause(self):
        """300 cells (conjunctions of three clauses) about the elements of a `distinct`: with
        209 elements instead of 16 the normalizer may make 100 calls more for each of the
        21,616 pairs more (today 1,218: 26,968,772 calls against 792,650)."""
        self.cells_beside_a_wide_distinct(CELLS)

    def test_calls_grow_with_the_clauses_over_shared_elements_not_their_square(self):
        """Clauses that each share an element with every other (two values; a clause an
        assertion): 4 times the cells may cost 6 times the calls (today 10.6 times: the
        candidates asked for a clause are all the clauses before it)."""
        small, large = SHARED_SIZES
        counts = []
        for cells in (small, large):
            source = cells_source(cells, 2, False)
            log = trimmed_log(source)
            self.assertGreaterEqual(assumed(log), 3 * cells, "Z3's refutation does not use every cell: pin another input")
            result = normalized(source, log, SHARED_GROWTH * counts[0] if counts else None)
            if result["over"]:
                self.fail(
                    "the normalizer made %d calls on %d cells over two shared elements and more than %d on %d "
                    "(stopped there): over %d times the calls for %d times the cells. For an assumed clause it "
                    "asks every assertion that shares a variable with the clause, in the order of the input, "
                    "until one implies it: half of the %d clauses before the clause's own, on average."
                    % (counts[0], small, SHARED_GROWTH * counts[0], large, SHARED_GROWTH, large // small,
                       assumed(log)))
            self.certified(result, log, "%d cells over two shared elements" % cells)
            counts.append(result["calls"])

    @lean_test_support.slow("normalizes inputs of 6,000 clauses with every call counted: 25 s up to the bound")
    def test_2000_cells_beside_a_wide_distinct_cost_what_they_cost_beside_a_narrow_one(self):
        """The same bound for each pair at 2,000 cells (6,211 assumed clauses, four times the
        benchmark's): today 7,551 calls a pair, 177.8 million calls and 9.3 s uncounted where
        the cells beside a `distinct` over 16 values take 14.6 million."""
        self.cells_beside_a_wide_distinct(LARGE_CELLS)


if __name__ == "__main__":
    unittest.main()
