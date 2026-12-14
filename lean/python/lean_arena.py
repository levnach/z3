"""Lean Arena: one unit test per Z3 proof rule, checked step by step in Lean.

Each small SMT input in FIXTURES makes Z3's legacy core (the smt core with
proof=true) write a proof. Every step of that proof is an instance of one rule
(one row of ROWS). A unit test cuts one step out of the proof: its premises
become assertions of a new SMT input, the input also asserts the negation of
the step's conclusion, and the certificate is the step followed by one
unit-resolution with that negation (a step that concludes false is the root
itself). proof_to_lean reconstructs the certificate and Lean checks it, so only
that step is checked; the steps that derived its premises are not. A lemma
keeps its whole subproof, because its hypotheses are only meaningful inside it;
the hypothesis row is checked through the same subproofs.

Each instance also has a mutant: the same step claiming the negation of its
conclusion (or, for a step that concludes false, missing its last premise),
kept only when Z3 confirms the claim does not follow. The checker must reject
every mutant; an accepted mutant marks its row UNSOUND.

    python3 lean_arena.py run [--jobs N] [--round NAME] [--note TEXT]
    python3 lean_arena.py report

`run` checks every row, writes lean/arena/results.json, appends the round to
lean/arena/rounds.json, and regenerates the generated part of LeanArena.md
(between its lean-rules markers), doc/lean-arena/progress.svg, and progress.html. `report`
regenerates the last two from the checked-in results.
"""

import argparse
from collections import Counter, OrderedDict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from fractions import Fraction
import html
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import z3

import lean_test_support
import proof_certificate
import proof_to_lean


ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "LeanArena.md"
DATA = ROOT / "lean" / "arena"
RESULTS = DATA / "results.json"
ROUNDS = DATA / "rounds.json"
PICTURE = ROOT / "doc" / "lean-arena" / "progress.svg"
PAGE = ROOT / "doc" / "lean-arena" / "progress.html"
START, END = "<!-- lean-rules:start -->", "<!-- lean-rules:end -->"

INSTANCES = 3          # unit tests per row, from different fixtures where possible
TIMEOUT = 120          # seconds for one Lean check

PRELUDE = """
(declare-const p Bool) (declare-const q Bool) (declare-const r Bool)
(declare-const x Int) (declare-const y Int) (declare-const z Int)
(declare-const a Real) (declare-const b Real)
(declare-fun f (Int) Int) (declare-fun g (Int Int) Int) (declare-fun P (Int) Bool)
(declare-const A (Array Int Int))
"""

# Small unsatisfiable inputs; together their proofs use the rules of ROWS.
FIXTURES = OrderedDict([
    ("bounds", "(assert (>= x 1)) (assert (<= x 0))"),
    ("clauses", "(assert (or p q)) (assert (not p)) (assert (=> q (> y x))) (assert (< y 0)) (assert (> x 0))"),
    ("contradiction", "(assert (and p (not p)))"),
    ("denied-or", "(assert (not (or p q))) (assert (or p r)) (assert (or (not r) q))"),
    ("congruence", "(assert (= x y)) (assert (not (= (f x) (f y))))"),
    ("chain", "(assert (= x y)) (assert (= y z)) (assert (not (= (f x) (f z))))"),
    ("binary-congruence", "(assert (= x y)) (assert (not (= (g x z) (g y z))))"),
    ("ite-term", "(assert (> (ite p x y) 3)) (assert (< x 0)) (assert (< y 0))"),
    ("ite-formula", "(assert (ite p (> x 2) (> x 3))) (assert (< x 1))"),
    ("equivalence", "(assert (= p (> x 0))) (assert p) (assert (< x 0))"),
    ("xor", "(assert (xor p q)) (assert (= p q))"),
    ("distinct", "(assert (distinct x y z)) (assert (= x y))"),
    ("sums", "(assert (or (> (+ x y) 2) (> z 1))) (assert (< (+ x y) 1)) (assert (< z 0))"),
    ("parity", "(assert (= (* 2 x) 3))"),
    ("division", "(assert (= (div x 2) 3)) (assert (< x 5))"),
    ("reals", "(assert (> a b)) (assert (> b a))"),
    ("opposite-bounds", "(assert (<= x y)) (assert (<= y x)) (assert (not (= (f x) (f y))))"),
    ("doubled", "(assert (= (* 2 x) (+ y y))) (assert (not (= x y)))"),
    ("distributivity", "(assert (or p (and q r))) (assert (not p)) (assert (not q))"),
    ("array", "(assert (= (select (store A x 3) x) 4))"),
    ("skolem", "(assert (not (forall ((x Int)) (exists ((y Int)) (and (> (f x) y) (=> (> (f y) 2) (> (f x) 1)))))))"
               " (assert (forall ((x Int)) (> (f x) 5)))"),
    ("instance", "(assert (forall ((x Int)) (> (f x) x))) (assert (< (f 3) 2))"),
    ("two-instances", "(assert (forall ((x Int) (y Int)) (=> (P x) (P (+ x y))))) (assert (P 0)) (assert (not (P 5)))"),
    ("destructive-equality", "(assert (forall ((x Int)) (or (not (= x 3)) (P x)))) (assert (not (P 3)))"),
    ("unused-variable", "(assert (forall ((x Int) (y Int)) (P x))) (assert (not (P 1)))"),
    ("quantified-and", "(assert (and (forall ((x Int)) (P x)) (not (P 2))))"),
    ("existential", "(assert (exists ((x Int)) (and (P x) (> x 2)))) (assert (forall ((x Int)) (=> (> x 0) (not (P x)))))"),
    ("tautology", "(assert (not (forall ((x Int)) (or (P x) (not (P x))))))"),
    ("quantified-or", "(assert (or p (forall ((x Int)) (P x)))) (assert (not p)) (assert (not (P 2)))"),
])

# (group, [(row key, Z3 proof rule kind, th-lemma hint or None, description)])
GROUPS = [
    ("Assertions and lemmas", [
        ("asserted", z3.Z3_OP_PR_ASSERTED, None, "an assertion of the input"),
        ("hypothesis", z3.Z3_OP_PR_HYPOTHESIS, None, "a local hypothesis; checked inside the subproofs of the lemma row"),
        ("lemma", z3.Z3_OP_PR_LEMMA, None, "discharges the hypotheses of a refutation; the unit test keeps its subproof"),
        ("true-axiom", z3.Z3_OP_PR_TRUE, None, "proves true"),
        ("goal", z3.Z3_OP_PR_GOAL, None, "a goal of a tactic"),
    ]),
    ("Propositional reasoning", [
        ("mp", z3.Z3_OP_PR_MODUS_PONENS, None, "from p and p = q (or p => q), q"),
        ("unit-resolution", z3.Z3_OP_PR_UNIT_RESOLUTION, None, "resolves a clause with unit literals"),
        ("and-elim", z3.Z3_OP_PR_AND_ELIM, None, "a conjunct of a proved conjunction"),
        ("not-or-elim", z3.Z3_OP_PR_NOT_OR_ELIM, None, "a negated disjunct of a denied disjunction"),
        ("def-axiom", z3.Z3_OP_PR_DEF_AXIOM, None, "a Tseitin clause of a Boolean connective"),
        ("iff-true", z3.Z3_OP_PR_IFF_TRUE, None, "from p, p = true"),
        ("iff-false", z3.Z3_OP_PR_IFF_FALSE, None, "from not p, p = false"),
        ("commutativity", z3.Z3_OP_PR_COMMUTATIVITY, None, "swaps the arguments of a commutative operator"),
        ("distributivity", z3.Z3_OP_PR_DISTRIBUTIVITY, None, "distributes one operator over another"),
        ("intro-def", z3.Z3_OP_PR_DEF_INTRO, None, "introduces a name for a term"),
        ("apply-def", z3.Z3_OP_PR_APPLY_DEF, None, "replaces a term by its introduced name"),
        ("hyper-res", z3.Z3_OP_PR_HYPER_RESOLVE, None, "hyper-resolution (Horn clause solving)"),
    ]),
    ("Equality", [
        ("refl", z3.Z3_OP_PR_REFLEXIVITY, None, "t = t"),
        ("symm", z3.Z3_OP_PR_SYMMETRY, None, "from s = t, t = s"),
        ("trans", z3.Z3_OP_PR_TRANSITIVITY, None, "from s = t and t = u, s = u"),
        ("trans*", z3.Z3_OP_PR_TRANSITIVITY_STAR, None, "transitivity along a chain of equalities"),
        ("monotonicity", z3.Z3_OP_PR_MONOTONICITY, None, "congruence: equal arguments give equal applications"),
    ]),
    ("Rewriting", [
        ("rewrite", z3.Z3_OP_PR_REWRITE, None,
         "one rewriter step; ArenaCertified.md breaks it down by rewrite (1,145 rows)"),
        ("rewrite*", z3.Z3_OP_PR_REWRITE_STAR, None, "several rewriter steps at once"),
    ]),
    ("Theory lemmas", [
        ("th-lemma arith farkas", z3.Z3_OP_PR_TH_LEMMA, ("arith", "farkas"),
         "linear arithmetic conflict with Farkas coefficients"),
        ("th-lemma arith bound", z3.Z3_OP_PR_TH_LEMMA, ("arith", "bound"), "a bound implied by other bounds"),
        ("th-lemma arith triangle-eq", z3.Z3_OP_PR_TH_LEMMA, ("arith", "triangle-eq"),
         "x = y from x <= y and x >= y"),
        ("th-lemma arith implied-eq", z3.Z3_OP_PR_TH_LEMMA, ("arith", "implied-eq"),
         "an equality implied by arithmetic, for congruence"),
        ("th-lemma arith", z3.Z3_OP_PR_TH_LEMMA, ("arith",), "an arithmetic lemma without a hint"),
        ("th-lemma arith lp-input", z3.Z3_OP_PR_TH_LEMMA, ("arith", "lp-input"),
         "an input bound of the LP solver's explanation"),
        ("th-lemma arith lp-linear", z3.Z3_OP_PR_TH_LEMMA, ("arith", "lp-linear"),
         "a linear combination of the LP solver's explanation"),
    ]),
    ("Quantifiers", [
        ("nnf-pos", z3.Z3_OP_PR_NNF_POS, None, "negation normal form of a formula"),
        ("nnf-neg", z3.Z3_OP_PR_NNF_NEG, None, "negation normal form of a negated formula"),
        ("sk", z3.Z3_OP_PR_SKOLEMIZE, None, "Skolemization: an existential becomes a fresh function"),
        ("mp~", z3.Z3_OP_PR_MODUS_PONENS_OEQ, None, "modus ponens over equisatisfiability (~)"),
        ("iff~", z3.Z3_OP_PR_IFF_OEQ, None, "an equivalence is an equisatisfiability"),
        ("quant-intro", z3.Z3_OP_PR_QUANT_INTRO, None, "rewrites under a binder"),
        ("proof-bind", z3.Z3_OP_PR_BIND, None, "a proof abstracted over bound variables"),
        ("quant-inst", z3.Z3_OP_PR_QUANT_INST, None, "instantiates a universal formula"),
        ("pull-quant", z3.Z3_OP_PR_PULL_QUANT, None, "pulls a quantifier out of a connective"),
        ("push-quant", z3.Z3_OP_PR_PUSH_QUANT, None, "pushes a quantifier into a conjunction"),
        ("elim-unused", z3.Z3_OP_PR_ELIM_UNUSED_VARS, None, "drops unused bound variables"),
        ("der", z3.Z3_OP_PR_DER, None, "destructive equality resolution"),
    ]),
]
ROWS = [dict(key=key, kind=kind, hint=hint, description=description, group=group)
        for group, rows in GROUPS for key, kind, hint, description in rows]

STATUS_ORDER = ("ACCEPT", "PARTIAL", "FAIL", "UNSUPPORTED", "NO FIXTURE", "UNSOUND")


class Unsupported(Exception):
    """A step the exporter or reconstructor does not handle (quantifiers, ~, ...)."""


def _is_proof(expr):
    return z3.is_app(expr) and expr.sort().name() == "Proof"


def _premises(step):
    return [child for child in proof_certificate._proof_arguments(step)[:-1]]


def _conclusion(step):
    return step.children()[-1]


def row_of(step):
    """The row key of a proof step, or a description of an unlisted one."""
    decl = step.decl()
    kind = decl.kind()
    if kind == z3.Z3_OP_PR_TH_LEMMA:
        parameters = tuple(str(value) for value in decl.params()[:2])
        for row in ROWS:
            if row["kind"] == kind and row["hint"] == parameters:
                return row["key"]
        return "th-lemma " + " ".join(parameters)
    for row in ROWS:
        if row["kind"] == kind:
            return row["key"]
    return str(decl.name())


def solve(body):
    """The steps of the legacy core's proof of PRELUDE + body (a fixture), by row."""
    context = z3.Context(proof=True)
    solver = z3.Solver(ctx=context)
    solver.set("combined_solver.ignore_solver1", True)  # the smt core, as export_certificate
    solver.add(z3.parse_smt2_string(PRELUDE + body, ctx=context))
    if solver.check() != z3.unsat:
        raise ValueError("the fixture is not unsatisfiable")
    steps, seen, pending = {}, set(), [solver.proof()]
    while pending:
        step = pending.pop()
        if step.get_id() in seen:
            continue
        seen.add(step.get_id())
        steps.setdefault(row_of(step), []).append(step)
        pending.extend(child for child in _premises(step) if _is_proof(child))
    return context, steps


def _subproof(step):
    """The steps of a lemma's subproof, children first."""
    order, seen = [], set()

    def visit(node):
        if node.get_id() in seen:
            return
        seen.add(node.get_id())
        for child in _premises(node):
            visit(child)
        order.append(node)
    visit(step)
    return order


def _declarations(formulas):
    sorts, decls, seen = {}, {}, set()
    pending = list(formulas)
    while pending:
        expr = pending.pop()
        if expr.get_id() in seen:
            continue
        seen.add(expr.get_id())
        if z3.is_quantifier(expr):
            pending.append(expr.body())
            continue
        if not z3.is_app(expr):
            continue
        decl = expr.decl()
        if decl.kind() == z3.Z3_OP_UNINTERPRETED:
            decls[decl.name()] = decl
        for index in range(decl.arity()):
            sort = decl.domain(index)
            if sort.kind() == z3.Z3_UNINTERPRETED_SORT:
                sorts[sort.name()] = sort
        pending.extend(expr.children())
    return ["(declare-sort %s 0)" % name for name in sorted(sorts)] + \
           [decls[name].sexpr() for name in sorted(decls)]


def _require_first_order(formulas):
    """Reject formulas the checker cannot state yet, with a reason a reader understands."""
    pending, seen = list(formulas), set()
    while pending:
        expr = pending.pop()
        if expr.get_id() in seen:
            continue
        seen.add(expr.get_id())
        if z3.is_quantifier(expr) or z3.is_var(expr):
            raise Unsupported("quantified formulas: the Lean checker states quantifier-free formulas only")
        if z3.is_app(expr) and expr.decl().kind() == z3.Z3_OP_OEQ:
            raise Unsupported("equisatisfiability (~): the Lean checker states equivalences only")
        if z3.is_app(expr):
            pending.extend(expr.children())


def _complement(literal):
    return literal.arg(0) if z3.is_not(literal) else z3.Not(literal)


def _parameters(step, integer):
    """The declaration parameters the exporter gives a step (_encode_proof)."""
    decl = step.decl()
    arguments = proof_certificate._proof_arguments(step)
    if decl.kind() != z3.Z3_OP_PR_TH_LEMMA:
        if decl.params():
            raise Unsupported("native declaration parameters: %s" % decl.name())
        return []
    parameters = proof_certificate._th_lemma_parameters(decl, len(arguments) - 1, arguments[-1], integer=integer)
    if integer and parameters[0] in ("farkas", "bound") and len(parameters) > 1:
        coefficients = [Fraction(value) for value in parameters[1:]]
        if not proof_certificate._integer_coefficients_certify(step, parameters[0], coefficients):
            parameters = parameters[:1]  # Lean alone proves this one, as in the exporter
    return parameters


def isolate(step, keep_subproof=False, mutant=False):
    """(source, certificate) of the unit test of one step (see the module docstring).
    With mutant, the step claims the negation of its conclusion, or drops its last premise
    when it concludes false."""
    inner = _subproof(step) if keep_subproof else [step]
    inside = {node.get_id() for node in inner}
    conclusion = _conclusion(step)
    premises = _premises(step)
    if not z3.is_bool(conclusion) or any(not z3.is_bool(_conclusion(node)) for node in premises):
        raise Unsupported("a conclusion is not a formula (%s)" % conclusion.sort())
    _require_first_order([_conclusion(node) for node in premises + inner])
    if mutant:
        if z3.is_false(conclusion):
            if keep_subproof or not premises:
                raise Unsupported("no mutant for a refutation without premises")
            premises = premises[:-1]
        else:
            conclusion = z3.Not(conclusion)

    def children(node):
        return premises if node.eq(step) else _premises(node)

    def claimed(node):
        return conclusion if node.eq(step) else _conclusion(node)

    cut, cut_ids = [], set()  # steps outside the unit: their conclusions are assumed
    for node in inner:
        for child in children(node):
            if child.get_id() not in inside and child.get_id() not in cut_ids:
                cut_ids.add(child.get_id())
                cut.append(child)
    # An asserted step's source assertion is the original conclusion, also in a mutant.
    assumed = [_conclusion(node) for node in cut] + \
              [_conclusion(node) for node in inner if node.decl().kind() == z3.Z3_OP_PR_ASSERTED]
    # The negation of the claimed clause, one unit per literal.
    literals = [] if z3.is_false(conclusion) else (conclusion.children() if z3.is_or(conclusion) else [conclusion])
    claim = [_complement(literal) for literal in literals]
    formulas = assumed + claim
    lines = _declarations(formulas + [claimed(node) for node in inner])
    source = "\n".join(lines + ["(assert %s)" % formula.sexpr() for formula in formulas] + ["(check-sat)"]) + "\n"
    context = z3.Context()
    try:
        assertions, fragment = proof_certificate.parse_assertions(source, context, integer=True)
    except proof_certificate.ProofExportError as error:
        raise Unsupported(str(error))
    except z3.Z3Exception as error:
        raise Unsupported("not expressible in SMT-LIB: %s" % error)
    if len(assertions) != len(formulas):
        raise Unsupported("the source does not keep its assertions apart")
    integer = fragment in proof_certificate._INTEGER_FRAGMENTS
    # Every conclusion goes through the same SMT-LIB text as the source, so that a term
    # such as the numeral -1, printed (- 1), is the same node in the source and in the steps.
    parsed = z3.parse_smt2_string("\n".join(lines + ["(assert %s)" % claimed(node).sexpr() for node in inner]),
                                  ctx=context)
    if len(parsed) != len(inner):
        raise Unsupported("the conclusions do not keep apart")
    stated = {node.get_id(): formula for node, formula in zip(inner, parsed)}
    builder = proof_certificate.DagBuilder()
    asserted = builder.rule(z3.Z3_OP_PR_ASSERTED, "asserted", 0)
    encoded = [builder.expression(assertion) for assertion in assertions]
    nodes = {node.get_id(): builder.node(asserted, [expression]) for node, expression in zip(cut, encoded)}
    for node in inner:
        decl = node.decl()
        rule = builder.rule(decl.kind(), str(decl.name()), len(children(node)), _parameters(node, integer))
        nodes[node.get_id()] = builder.node(rule, [nodes[child.get_id()] for child in children(node)]
                                            + [builder.expression(stated[node.get_id()])])
    root = nodes[step.get_id()]
    if claim:
        units = [builder.node(asserted, [expression]) for expression in encoded[len(assumed):]]
        false = builder.expression(z3.BoolVal(False, ctx=context))
        root = builder.node(builder.rule(z3.Z3_OP_PR_UNIT_RESOLUTION, "unit-resolution", 1 + len(units)),
                            [root] + units + [false])
    return source, builder.certificate(source, fragment, encoded, root)


def _follows(source):
    """Whether the assertions of a unit test's source are unsatisfiable, so its claim holds."""
    solver = z3.Solver(ctx=z3.Context())
    solver.from_string(source)
    solver.set("timeout", 10000)
    return solver.check() == z3.unsat


def check(job):
    """Reconstruct and Lean-check one unit test; runs in a worker process."""
    source, certificate, mutant = job
    start = time.perf_counter()
    try:
        text = proof_to_lean.reconstruct(source, certificate)
    except proof_to_lean.ReconstructionError as error:
        message = str(error)
        unsupported = not mutant and ("unsupported" in message or "not supported" in message)
        return dict(outcome="UNSUPPORTED" if unsupported else "REJECTED", by="reconstructor",
                    detail=message[:300], ms=round(1000 * (time.perf_counter() - start), 1))
    with tempfile.TemporaryDirectory() as directory:
        paths = proof_to_lean.write_modules(text, Path(directory) / "unit.lean")
        result = lean_test_support.run_check_lean(paths, TIMEOUT)
    ms = round(1000 * (time.perf_counter() - start), 1)
    if "Lean checks passed." in result.stdout:
        return dict(outcome="ACCEPTED", by="lean", ms=ms)
    # Without the temporary directory, so that the recorded results do not change from run to run.
    output = (result.stdout + result.stderr).replace(str(Path(directory).resolve()) + "/", "") \
        .replace(directory + "/", "")
    errors = [line for line in output.splitlines() if "error" in line]
    return dict(outcome="REJECTED", by="lean", detail=("\n".join(errors[:3]) or output[-300:])[:300], ms=ms)


def _instances(steps_by_fixture, row):
    """Up to INSTANCES distinct steps of a row, smallest first, spread over fixtures."""
    key = row["key"]
    keep = row["kind"] in (z3.Z3_OP_PR_LEMMA, z3.Z3_OP_PR_HYPOTHESIS)
    if row["kind"] == z3.Z3_OP_PR_HYPOTHESIS:
        key = "lemma"  # a hypothesis is checked inside the lemma that discharges it
    candidates = []
    for fixture, (context, steps) in steps_by_fixture.items():
        found = steps.get(key, [])
        if row["kind"] == z3.Z3_OP_PR_HYPOTHESIS:
            found = [step for step in found
                     if any(node.decl().kind() == z3.Z3_OP_PR_HYPOTHESIS for node in _subproof(step))]
        seen = set()
        for step in sorted(found, key=lambda s: len(_conclusion(s).sexpr())):
            text = _conclusion(step).sexpr()
            if text not in seen:
                seen.add(text)
                candidates.append((fixture, step))
    chosen, used = [], Counter()
    while candidates and len(chosen) < INSTANCES:
        candidates.sort(key=lambda item: used[item[0]])
        fixture, step = candidates.pop(0)
        used[fixture] += 1
        chosen.append((fixture, step, keep))
    return chosen


def collect():
    """Solve every fixture; return its steps by row, and the rules no row lists."""
    steps_by_fixture, unlisted = OrderedDict(), Counter()
    keys = {row["key"] for row in ROWS}
    for name, body in FIXTURES.items():
        steps_by_fixture[name] = solve(body)
        for key, steps in steps_by_fixture[name][1].items():
            if key not in keys:
                unlisted[key] += len(steps)
    return steps_by_fixture, unlisted


def plan(steps_by_fixture, rows):
    """The unit tests of the rows: (row key, index, fixture, kind, job or failure)."""
    jobs = []
    for row in rows:
        for index, (fixture, step, keep) in enumerate(_instances(steps_by_fixture, row)):
            for mutant in (False, True):
                entry = dict(row=row["key"], index=index, fixture=fixture,
                             conclusion=_conclusion(step).sexpr()[:400], mutant=mutant)
                try:
                    source, certificate = isolate(step, keep, mutant)
                    if mutant and _follows(source):
                        entry["skip"] = "the mutated claim still follows"
                    else:
                        entry["job"] = (source, certificate, mutant)
                except Unsupported as error:
                    entry["result"] = dict(outcome="UNSUPPORTED", by="exporter", detail=str(error)[:300])
                except z3.Z3Exception as error:
                    entry["result"] = dict(outcome="UNSUPPORTED", by="exporter", detail=str(error)[:300])
                except proof_certificate.ProofExportError as error:
                    entry["result"] = dict(outcome="UNSUPPORTED" if not mutant else "REJECTED",
                                           by="exporter", detail=str(error)[:300])
                jobs.append(entry)
    return jobs


def _row_status(instances):
    if not instances:
        return "NO FIXTURE"
    if any(item.get("mutant", {}).get("outcome") == "ACCEPTED" for item in instances):
        return "UNSOUND"
    outcomes = [item["outcome"] for item in instances]
    if all(outcome == "ACCEPTED" for outcome in outcomes):
        return "ACCEPT"
    if "ACCEPTED" in outcomes:
        return "PARTIAL"
    if all(outcome == "UNSUPPORTED" for outcome in outcomes):
        return "UNSUPPORTED"
    return "FAIL"


def campaign(jobs=4, keys=None):
    """Check the unit tests of the rows (all, or those keyed by keys); return the results."""
    rows = [row for row in ROWS if keys is None or row["key"] in keys]
    steps_by_fixture, unlisted = collect()
    entries = plan(steps_by_fixture, rows)
    work = [entry for entry in entries if "job" in entry]
    # The first check builds the Lean project; the workers then skip the build.
    if work:
        work[0]["result"] = check(work[0]["job"])
    os.environ["Z3_LEAN_SKIP_BUILD"] = "1"
    with ProcessPoolExecutor(max_workers=jobs) as workers:
        for entry, result in zip(work[1:], workers.map(check, [entry["job"] for entry in work[1:]])):
            entry["result"] = result
    results = []
    for row in rows:
        instances = {}
        for entry in entries:
            if entry["row"] != row["key"]:
                continue
            item = instances.setdefault(entry["index"], dict(fixture=entry["fixture"],
                                                             conclusion=entry["conclusion"]))
            if entry["mutant"]:
                item["mutant"] = entry.get("result") or dict(outcome="SKIPPED", detail=entry["skip"])
            else:
                item.update(entry["result"])
        instances = [instances[index] for index in sorted(instances)]
        results.append(dict(key=row["key"], group=row["group"], description=row["description"],
                            status=_row_status(instances), instances=instances))
    return results, dict(unlisted)


def _revision():
    try:
        return subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"], text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def summarize(rows):
    counts = Counter(row["status"] for row in rows)
    return {status: counts.get(status, 0) for status in STATUS_ORDER}


# ---------------------------------------------------------------- report

# The colors of ArenaCertified.md's figure, so that the two reports read alike.
_BACKGROUND, _TEXT, _MUTED, _RING = "#111827", "#e5e7eb", "#94a3b8", "#64748b"
_CORE = {"ACCEPT": "#34d399", "PARTIAL": "#fb923c", "FAIL": "#f87171", "UNSOUND": "#f87171",
         "UNSUPPORTED": "#c084fc", "NO FIXTURE": None}
_SATELLITE = {"ACCEPTED": "#34d399", "REJECTED": "#f87171", "UNSUPPORTED": "#c084fc"}


def _label(key):
    if key == "th-lemma arith":
        return "no hint"
    return key[len("th-lemma arith "):] if key.startswith("th-lemma arith ") else key


def _tooltip(row):
    """The hover text of a rule: what it proves, its unit tests and mutants, and why
    a unit test does not check."""
    lines = ["%s: %s" % (row["key"], row["description"]), "Status: %s" % row["status"]]
    for item in row["instances"]:
        mutant = item.get("mutant", {}).get("outcome", "-")
        timing = " in %.0f ms" % item["ms"] if item.get("outcome") == "ACCEPTED" and "ms" in item else ""
        lines.append("- %s: %s%s; mutant %s" % (item["fixture"], item["outcome"].lower(), timing, mutant.lower()))
        if item.get("outcome") != "ACCEPTED" and item.get("detail"):
            lines.append("  " + item["detail"][:160])
        lines.append("  step: " + item["conclusion"][:120])
    if not row["instances"]:
        lines.append("No fixture makes Z3 use this rule yet.")
    return "\n".join(lines)


def _sunflower(count, spacing):
    """Points of a sunflower (phyllotaxis) spiral, stretched into an ellipse: (dx, dy) per point."""
    angle = math.pi * (3 - math.sqrt(5))
    return [(1.6 * spacing * math.sqrt(k + 0.5) * math.cos(k * angle),
             spacing * math.sqrt(k + 0.5) * math.sin(k * angle)) for k in range(count)]


def picture(data):
    """A static SVG in the style of ArenaCertified.md's figure: one core per rule, clustered by
    group in a sunflower ellipse, colored by status; small satellites around a core are its unit
    tests. Opened on its own, every rule shows its details on hover."""
    rows = data["rows"]
    groups = OrderedDict()
    for row in rows:
        groups.setdefault(row["group"], []).append(row)
    columns, panel_width, panel_height, top = 3, 400, 250, 150
    spacing, core = 21, 8
    parts = []
    for index, (group, members) in enumerate(groups.items()):
        x0 = 24 + (index % columns) * panel_width
        y0 = top + (index // columns) * panel_height
        accepted = sum(row["status"] == "ACCEPT" for row in members)
        title = group + (" (th-lemma arith)" if group == "Theory lemmas" else "")
        parts.append('<text x="%d" y="%d" font-size="17" fill="%s">%s</text>' % (x0, y0, _TEXT, html.escape(title)))
        parts.append('<text x="%d" y="%d" font-size="13" fill="%s">Lean: %d/%d rules accepted</text>'
                     % (x0, y0 + 22, _MUTED, accepted, len(members)))
        cx, cy = x0 + panel_width / 2 - 24, y0 + 40 + (panel_height - 60) / 2
        for row, (dx, dy) in zip(members, _sunflower(len(members), spacing)):
            x, y = cx + dx, cy + dy
            parts.append('<g data-rule="%s"><title>%s</title>' % (html.escape(row["key"]), html.escape(_tooltip(row))))
            fill = _CORE[row["status"]]
            if fill is None:
                parts.append('<circle cx="%.1f" cy="%.1f" r="%d" fill="none" stroke="%s" stroke-width="1.2" '
                             'stroke-dasharray="2 2"/>' % (x, y, core, _RING))
            else:
                ring = "#ffffff" if row["status"] == "UNSOUND" else _MUTED
                parts.append('<circle cx="%.1f" cy="%.1f" r="%d" fill="%s" stroke="%s" stroke-width="0.6"/>'
                             % (x, y, core, fill, ring))
            for k, item in enumerate(row["instances"]):
                theta = -math.pi / 2 + k * 2 * math.pi / 3
                color = _SATELLITE.get(item.get("outcome"), _RING)
                parts.append('<circle cx="%.1f" cy="%.1f" r="2.4" fill="%s"/>'
                             % (x + (core + 4) * math.cos(theta), y + (core + 4) * math.sin(theta), color))
            parts.append("</g>")
    height = top + ((len(groups) + columns - 1) // columns) * panel_height + 40
    width = 24 * 2 + columns * panel_width
    counts = summarize(rows)
    summary = ", ".join("%d %s" % (counts[status], status.lower()) for status in STATUS_ORDER if counts[status])
    head = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" viewBox="0 0 %d %d" role="img" '
        'aria-labelledby="title description">' % (width, height, width, height),
        '<title id="title">Lean Arena: Z3 proof rules checked in Lean</title>',
        '<desc id="description">One core per proof rule, clustered by group. Green: ACCEPT; orange: PARTIAL; '
        'purple: UNSUPPORTED; red: FAIL; dashed: no fixture. Satellites: the rule\'s unit tests.</desc>',
        '<rect width="100%%" height="100%%" fill="%s"/>' % _BACKGROUND,
        '<g font-family="sans-serif">',
        '<text x="24" y="34" font-size="24" fill="%s">Lean Arena: Z3 proof rules checked in Lean</text>' % _TEXT,
        '<text x="24" y="62" font-size="16" fill="%s">Round %s: %d rules; %s</text>'
        % (_TEXT, html.escape(data["round"]), len(rows), summary),
        '<text x="24" y="86" font-size="14" fill="%s">Core: green ACCEPT | orange PARTIAL | purple UNSUPPORTED | '
        'red FAIL | dashed: no fixture yet</text>' % _TEXT,
        '<text x="24" y="108" font-size="14" fill="%s">Satellites: the unit tests of a rule (green checked, red '
        'rejected, purple unsupported). Hover a rule for details.</text>' % _TEXT,
    ]
    return "\n".join(head + parts + ["</g>", "</svg>"]) + "\n"


def _cell(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


_PAGE_SCRIPT = """
const tip = document.getElementById("tip");
for (const group of document.querySelectorAll("g[data-rule]")) {
  const title = group.querySelector("title");
  const text = title ? title.textContent : "";
  if (title) title.remove();  // the page shows its own tooltip at once, not the browser's late one
  group.style.cursor = "pointer";
  group.addEventListener("mousemove", event => {
    tip.textContent = text;
    tip.style.display = "block";
    const right = event.clientX + 16 + tip.offsetWidth > window.innerWidth;
    tip.style.left = Math.max(8, right ? event.clientX - 16 - tip.offsetWidth : event.clientX + 16) + "px";
    tip.style.top = Math.max(8, Math.min(event.clientY + 16, window.innerHeight - tip.offsetHeight - 8)) + "px";
  });
  group.addEventListener("mouseleave", () => { tip.style.display = "none"; });
}
"""


def page(data):
    """The figure as a self-contained HTML page whose rules show their details on hover."""
    return "\n".join([
        "<!DOCTYPE html>", '<html lang="en">', "<head>", '<meta charset="utf-8">',
        "<title>Lean Arena: Z3 proof rules checked in Lean</title>",
        "<style>body{margin:0;background:%s}#tip{position:fixed;display:none;max-width:560px;"
        "padding:8px 10px;border-radius:6px;background:#1f2937;color:%s;border:1px solid %s;"
        "font:13px/1.4 ui-monospace,Menlo,monospace;white-space:pre-wrap;pointer-events:none}"
        "svg{display:block;max-width:100%%;height:auto}</style>" % (_BACKGROUND, _TEXT, _RING),
        "</head>", "<body>", picture(data), '<div id="tip"></div>',
        "<script>%s</script>" % _PAGE_SCRIPT, "</body>", "</html>", ""])


def section(data, rounds):
    rows = data["rows"]
    counts = summarize(rows)
    lines = [START, "",
             "Measured %s on revision `%s` with %s and %s." % (
                 data["timestamp"][:16].replace("T", " ") + " UTC", (data["revision"] or "unknown")[:9],
                 data["z3_version"], data["lean_version"]),
             "",
             "[![Z3 proof rules checked in Lean](doc/lean-arena/progress.svg)](doc/lean-arena/progress.html)",
             "",
             "One core per proof rule, clustered by group and colored by status; the small satellites "
             "around a core are its unit tests. [`doc/lean-arena/progress.html`](doc/lean-arena/progress.html) "
             "is the same figure with hover details: a rule's unit tests, their fixtures and outcomes, and the "
             "reason a step does not check. GitHub shows HTML files as source and SVG files as plain images, "
             "so download the HTML file and open it in a browser. It is self-contained and makes no network requests.",
             "",
             "| Status | Rules |", "|---|---:|"]
    lines += ["| %s | %d |" % (status, counts[status]) for status in STATUS_ORDER]
    lines += ["", "Status: **ACCEPT**: every unit test of the rule checks in Lean and every mutant is "
              "rejected. **PARTIAL**: some do. **FAIL**: the reconstructor or Lean rejects them. "
              "**UNSUPPORTED**: the exporter or reconstructor does not handle the formulas or the rule "
              "yet (for example quantifiers). **NO FIXTURE**: no fixture makes Z3 use the rule yet. "
              "**UNSOUND**: a mutant was accepted.", ""]
    group = None
    for row in rows:
        if row["group"] != group:
            group = row["group"]
            lines += ["### %s" % group, "",
                      "| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |",
                      "|---|---|---|---:|---:|---:|---|"]
        instances = row["instances"]
        passed = sum(item["outcome"] == "ACCEPTED" for item in instances)
        mutants = [item.get("mutant", {}) for item in instances]
        rejected = sum(mutant.get("outcome") == "REJECTED" for mutant in mutants)
        tried = sum(mutant.get("outcome") in ("REJECTED", "ACCEPTED") for mutant in mutants)
        times = [item["ms"] for item in instances if item.get("outcome") == "ACCEPTED"]
        lines.append("| `%s` | %s | %s | %s | %s | %s | %s |" % (
            row["key"], _cell(row["description"]), row["status"],
            "%d/%d" % (passed, len(instances)) if instances else "-",
            "%d/%d" % (rejected, tried) if tried else "-",
            "%.0f" % (sum(times) / len(times)) if times else "-",
            ", ".join(sorted({item["fixture"] for item in instances})) or "-"))
        if row["group"] != (rows[rows.index(row) + 1]["group"] if rows.index(row) + 1 < len(rows) else None):
            lines.append("")
    reasons = []
    for row in rows:
        failed = [item for item in row["instances"] if item.get("outcome") != "ACCEPTED"]
        if failed:
            reasons.append((row["key"], "%s (%s): %s" % (failed[0]["outcome"].lower(), failed[0]["fixture"],
                                                         failed[0].get("detail") or "")))
    if reasons:
        lines += ["<details>", "<summary>First reason per rule that does not check</summary>", "",
                  "| Rule | Reason |", "|---|---|"]
        lines += ["| `%s` | %s |" % (key, _cell(reason)[:200]) for key, reason in reasons]
        lines += ["", "</details>", ""]
    if data.get("unlisted"):
        lines += ["Rules Z3 used that no row lists: %s." % ", ".join(
            "`%s` (%d)" % item for item in sorted(data["unlisted"].items())), ""]
    lines += ["### Rounds", "", "| Round | Date | Revision | " + " | ".join(STATUS_ORDER) + " | Note |",
              "|---|---|---|" + "---:|" * len(STATUS_ORDER) + "---|"]
    for entry in rounds:
        lines.append("| %s | %s | `%s` | %s | %s |" % (
            _cell(entry["round"]), entry["timestamp"][:10], (entry["revision"] or "")[:9],
            " | ".join(str(entry["counts"].get(status, 0)) for status in STATUS_ORDER), _cell(entry.get("note", ""))))
    lines += ["", END]
    return "\n".join(lines)


def report():
    data = json.loads(RESULTS.read_text(encoding="utf-8"))
    rounds = json.loads(ROUNDS.read_text(encoding="utf-8")) if ROUNDS.exists() else []
    PICTURE.parent.mkdir(parents=True, exist_ok=True)
    PICTURE.write_text(picture(data), encoding="utf-8")
    PAGE.write_text(page(data), encoding="utf-8")
    text = REPORT.read_text(encoding="utf-8")
    if text.count(START) != 1 or text.count(END) != 1:
        raise ValueError("LeanArena.md must contain one %s and one %s marker" % (START, END))
    before, rest = text.split(START, 1)
    after = rest.split(END, 1)[1]
    REPORT.write_text(before + section(data, rounds) + after, encoding="utf-8")


def _lean_version():
    try:
        text = subprocess.check_output(["lean", "--version"], cwd=ROOT / "lean", text=True)
        return "Lean " + text.split("version ", 1)[1].split(",", 1)[0]
    except (OSError, subprocess.CalledProcessError, IndexError):
        return "Lean (version unknown)"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="check every row, record the round, regenerate the report")
    run.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    run.add_argument("--round", default=None, help="the round's name (default: the date)")
    run.add_argument("--note", default="")
    commands.add_parser("report", help="regenerate LeanArena.md and the picture from results.json")
    args = parser.parse_args(argv)
    if args.command == "run":
        rows, unlisted = campaign(args.jobs)
        now = datetime.now(timezone.utc).isoformat()
        data = dict(version=1, timestamp=now, round=args.round or now[:10], revision=_revision(),
                    z3_version="Z3 " + z3.get_version_string(), lean_version=_lean_version(),
                    fixtures=FIXTURES, unlisted=unlisted, rows=rows)
        DATA.mkdir(parents=True, exist_ok=True)
        RESULTS.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        rounds = json.loads(ROUNDS.read_text(encoding="utf-8")) if ROUNDS.exists() else []
        rounds.append(dict(round=data["round"], timestamp=now, revision=data["revision"],
                           counts=summarize(rows), note=args.note))
        ROUNDS.write_text(json.dumps(rounds, indent=1) + "\n", encoding="utf-8")
        report()
        print(summarize(rows))
        if unlisted:
            print("unlisted rules:", unlisted)
    else:
        report()


if __name__ == "__main__":
    main()
