# Lean Arena: Z3 proof rules checked one step at a time

This report tracks which rules of Z3's proofs the Lean checker in `lean/`
(`lean/python/proof_to_lean.py`) can check. It complements
[`ArenaCertified.md`](https://github.com/Z3Prover/z3/blob/arena/ArenaCertified.md)
on the `arena` branch: that report has one row per rewrite of Z3's rewriter
(the `rewrite` rule below, in detail), checked by the F* checker, by Carcara,
by sea-arena-lean, and by this Lean checker. This report has one row per proof
rule.

## How a rule is tested

A Z3 proof is a graph of steps, and every step is an instance of one rule.
For each rule, small SMT inputs (the fixtures in `lean/python/lean_arena.py`)
make Z3's smt core write proofs that use it. A unit test takes one step out of
such a proof:

- the conclusions of its premises become the assertions of a new SMT input;
- the input also asserts the negation of the step's conclusion;
- the certificate is the step followed by one unit resolution with that
  negation, so Lean checks this step only, not the steps that derived its
  premises.

A `lemma` keeps its whole subproof, because its hypotheses only have a meaning
inside it; the `hypothesis` row is checked through those subproofs. Each unit
test also has a mutant: the same step claiming the negation of its conclusion
(or, for a step that concludes false, missing its last premise), kept only when
Z3 confirms that the mutated claim does not follow. The checker must reject
every mutant.

Up to three steps per rule are tested, from different fixtures where
possible. The steps are real output of Z3, not hand-written proofs. A rule is
only as well tested as its fixtures: one ACCEPT does not mean that every
instance of the rule checks.

## Reproduce

From `lean/python`, with the Python bindings of a Z3 build on `PYTHONPATH`:

```text
python3 lean_arena.py run --round "<name>" --note "<what changed>"
python3 -m unittest test_proof_to_lean_arena
```

`run` checks every row, writes `lean/arena/results.json`, appends the round to
`lean/arena/rounds.json`, and regenerates the part of this file between the
`lean-rules` markers and `doc/lean-arena/progress.svg`. `python3 lean_arena.py
report` regenerates both from the checked-in results. The unit test fails when
a rule checks worse than in `results.json`, or when any mutant is accepted.

The clause-log pipeline (`proof_clause_log.py`, `sat.smt=true`) has its own
steps (theory lemmas with the hints farkas, bound, cut, implied-eq, euf, cnf,
tseitin, pb); they are not in this table yet.

## Rules

<!-- lean-rules:start -->

Measured 2026-12-14 20:09 UTC on revision `5571becea` with Z3 5.5.0 and Lean 4.34.0.

[![Z3 proof rules checked in Lean](doc/lean-arena/progress.svg)](doc/lean-arena/progress.html)

One core per proof rule, clustered by group and colored by status; the small satellites around a core are its unit tests. [`doc/lean-arena/progress.html`](doc/lean-arena/progress.html) is the same figure with hover details: a rule's unit tests, their fixtures and outcomes, and the reason a step does not check. GitHub shows HTML files as source and SVG files as plain images, so download the HTML file and open it in a browser. It is self-contained and makes no network requests.

| Status | Rules |
|---|---:|
| ACCEPT | 20 |
| PARTIAL | 1 |
| FAIL | 0 |
| UNSUPPORTED | 10 |
| NO FIXTURE | 12 |
| UNSOUND | 0 |

Status: **ACCEPT**: every unit test of the rule checks in Lean and every mutant is rejected. **PARTIAL**: some do. **FAIL**: the reconstructor or Lean rejects them. **UNSUPPORTED**: the exporter or reconstructor does not handle the formulas or the rule yet (for example quantifiers). **NO FIXTURE**: no fixture makes Z3 use the rule yet. **UNSOUND**: a mutant was accepted.

### Assertions and lemmas

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `asserted` | an assertion of the input | ACCEPT | 3/3 | 2/2 | 579 | bounds, clauses, contradiction |
| `hypothesis` | a local hypothesis; checked inside the subproofs of the lemma row | ACCEPT | 3/3 | 2/2 | 617 | ite-term, xor |
| `lemma` | discharges the hypotheses of a refutation; the unit test keeps its subproof | ACCEPT | 3/3 | 2/2 | 605 | ite-term, xor |
| `true-axiom` | proves true | ACCEPT | 1/1 | 1/1 | 553 | division |
| `goal` | a goal of a tactic | NO FIXTURE | - | - | - | - |

### Propositional reasoning

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `mp` | from p and p = q (or p => q), q | ACCEPT | 3/3 | 2/2 | 520 | clauses, contradiction, denied-or |
| `unit-resolution` | resolves a clause with unit literals | ACCEPT | 3/3 | 3/3 | 566 | bounds, clauses, denied-or |
| `and-elim` | a conjunct of a proved conjunction | PARTIAL | 2/3 | 2/2 | 565 | existential, quantified-and |
| `not-or-elim` | a negated disjunct of a denied disjunction | ACCEPT | 2/2 | 2/2 | 547 | denied-or |
| `def-axiom` | a Tseitin clause of a Boolean connective | ACCEPT | 3/3 | 3/3 | 569 | equivalence, ite-formula, ite-term |
| `iff-true` | from p, p = true | NO FIXTURE | - | - | - | - |
| `iff-false` | from not p, p = false | NO FIXTURE | - | - | - | - |
| `commutativity` | swaps the arguments of a commutative operator | ACCEPT | 1/1 | 1/1 | 563 | doubled |
| `distributivity` | distributes one operator over another | NO FIXTURE | - | - | - | - |
| `intro-def` | introduces a name for a term | NO FIXTURE | - | - | - | - |
| `apply-def` | replaces a term by its introduced name | NO FIXTURE | - | - | - | - |
| `hyper-res` | hyper-resolution (Horn clause solving) | NO FIXTURE | - | - | - | - |

### Equality

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `refl` | t = t | UNSUPPORTED | 0/1 | - | - | quantified-or |
| `symm` | from s = t, t = s | ACCEPT | 3/3 | 3/3 | 569 | chain, doubled, opposite-bounds |
| `trans` | from s = t and t = u, s = u | ACCEPT | 3/3 | 3/3 | 574 | clauses, ite-formula, ite-term |
| `trans*` | transitivity along a chain of equalities | ACCEPT | 1/1 | 1/1 | 566 | chain |
| `monotonicity` | congruence: equal arguments give equal applications | ACCEPT | 3/3 | 3/3 | 566 | chain, clauses, congruence |

### Rewriting

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `rewrite` | one rewriter step; ArenaCertified.md breaks it down by rewrite (1,145 rows) | ACCEPT | 3/3 | 3/3 | 557 | clauses, contradiction, denied-or |
| `rewrite*` | several rewriter steps at once | NO FIXTURE | - | - | - | - |

### Theory lemmas

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `th-lemma arith farkas` | linear arithmetic conflict with Farkas coefficients | ACCEPT | 3/3 | 3/3 | 572 | bounds, clauses, ite-term |
| `th-lemma arith bound` | a bound implied by other bounds | NO FIXTURE | - | - | - | - |
| `th-lemma arith triangle-eq` | x = y from x <= y and x >= y | ACCEPT | 3/3 | 3/3 | 569 | division, doubled, ite-term |
| `th-lemma arith implied-eq` | an equality implied by arithmetic, for congruence | ACCEPT | 1/1 | 1/1 | 576 | opposite-bounds |
| `th-lemma arith` | an arithmetic lemma without a hint | ACCEPT | 2/2 | 2/2 | 569 | division |
| `th-lemma arith lp-input` | an input bound of the LP solver's explanation | ACCEPT | 3/3 | 3/3 | 566 | clauses, division, ite-term |
| `th-lemma arith lp-linear` | a linear combination of the LP solver's explanation | ACCEPT | 3/3 | 2/2 | 576 | clauses, division, ite-term |

### Quantifiers

| Rule | What it proves | Status | Unit tests | Mutants rejected | Lean ms | Fixtures |
|---|---|---|---:|---:|---:|---|
| `nnf-pos` | negation normal form of a formula | UNSUPPORTED | 0/3 | - | - | instance, skolem, two-instances |
| `nnf-neg` | negation normal form of a negated formula | UNSUPPORTED | 0/1 | - | - | skolem |
| `sk` | Skolemization: an existential becomes a fresh function | UNSUPPORTED | 0/2 | - | - | existential, skolem |
| `mp~` | modus ponens over equisatisfiability (~) | UNSUPPORTED | 0/3 | - | - | instance, skolem, two-instances |
| `iff~` | an equivalence is an equisatisfiability | NO FIXTURE | - | - | - | - |
| `quant-intro` | rewrites under a binder | UNSUPPORTED | 0/3 | - | - | instance, skolem, two-instances |
| `proof-bind` | a proof abstracted over bound variables | UNSUPPORTED | 0/3 | - | - | instance, skolem, two-instances |
| `quant-inst` | instantiates a universal formula | UNSUPPORTED | 0/3 | - | - | instance, skolem, two-instances |
| `pull-quant` | pulls a quantifier out of a connective | NO FIXTURE | - | - | - | - |
| `push-quant` | pushes a quantifier into a conjunction | NO FIXTURE | - | - | - | - |
| `elim-unused` | drops unused bound variables | UNSUPPORTED | 0/3 | - | - | destructive-equality, tautology, unused-variable |
| `der` | destructive equality resolution | UNSUPPORTED | 0/1 | - | - | destructive-equality |

<details>
<summary>First reason per rule that does not check</summary>

| Rule | Reason |
|---|---|
| `and-elim` | unsupported (quantified-and): quantified formulas: the Lean checker states quantifier-free formulas only |
| `refl` | unsupported (quantified-or): equisatisfiability (~): the Lean checker states equivalences only |
| `nnf-pos` | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `nnf-neg` | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `sk` | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `mp~` | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `quant-intro` | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `proof-bind` | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `quant-inst` | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `elim-unused` | unsupported (destructive-equality): quantified formulas: the Lean checker states quantifier-free formulas only |
| `der` | unsupported (destructive-equality): quantified formulas: the Lean checker states quantifier-free formulas only |

</details>

### Rounds

| Round | Date | Revision | ACCEPT | PARTIAL | FAIL | UNSUPPORTED | NO FIXTURE | UNSOUND | Note |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| 1 | 2026-12-14 | `5571becea` | 20 | 1 | 0 | 10 | 12 | 0 | first measurement: 43 rules, 29 fixtures |

<!-- lean-rules:end -->
