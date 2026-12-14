# Lean Arena: Z3 proof rules checked one step at a time

This report tracks which rules of Z3's proofs can be checked in Lean, one proof
step at a time. It complements
[`ArenaCertified.md`](https://github.com/Z3Prover/z3/blob/arena/ArenaCertified.md)
on the `arena` branch, which has one row per rewrite of Z3's rewriter (the
`rewrite` rule below, in detail). Three checkers appear in that report:

- **F\*** (Pulse): the checker of the arena work, written and proved in F\*.
- **Carcara**: an independent proof checker for the Alethe proof format, the
  format of the SMT solvers cvc5 and veriT; it is written in Rust at the
  Federal University of Minas Gerais (UFMG), <https://github.com/ufmg-smite/carcara>.
  The arena adapter translates Z3's rewrite proofs into Alethe and lets Carcara
  check them.
- **sea-arena-lean**: a Lean checker for arena proofs from the SeaHorn project,
  <https://github.com/seahorn/sea-arena-lean>.

The `ArenaCertified.md` column "Z3 Lean" is the Lean checker of this
repository. This report has one row per proof rule and checks it on two routes:

- **Scripts**: `lean/python/proof_to_lean.py` turns a certificate into a Lean
  proof with tactics, and Lean's kernel checks it. It reads both of Z3's proof
  formats: the legacy proof object of the smt core and the `sat.smt` clause log.
- **Verified checker**: `z3check` (`lean/Z3Checker`) is a checker proved sound
  in Lean and compiled; `lean/checker/z3cert.py` (not trusted) turns a clause
  log into its certificate. It reads clause logs only, over Booleans, integer
  difference logic, and linear real arithmetic, so it does not apply to the
  rules of the legacy proof object.

## How a rule is tested

A Z3 proof is a graph of steps, and every step is an instance of one rule.
For each rule, small SMT inputs (the fixtures in `lean/python/lean_arena.py`)
make Z3 write proofs that use it. A unit test takes one step out of such a
proof:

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

A step of the clause log is cut out the same way, as a small clause log: the
input asserts the complements of the step's literals, the log assumes them,
keeps the step with its own justification, and ends with the empty clause. A
theory lemma also assumes the literals of its hint that the log leaves out of
the clause (they are true before the search starts); a `rup` step assumes the
fewest earlier clauses from which it still follows by unit propagation; an
input clause (`assume`) keeps the one assertion that implies it. Both routes
read the same small input and clause log.

Up to three steps per rule are tested, from different fixtures where
possible. The steps are real output of Z3, not hand-written proofs. A rule is
only as well tested as its fixtures: one ACCEPT does not mean that every
instance of the rule checks.

## Reproduce

From `lean/python`, with the Python bindings of a Z3 build on `PYTHONPATH`, the
z3 executable on `PATH` or in `Z3_EXE`, and `z3check` built (`lake build
z3check` in `lean/`):

```text
python3 lean_arena.py run --round "<name>" --note "<what changed>"
python3 -m unittest test_proof_to_lean_arena
```

`run` checks every row, writes `lean/arena/results.json`, appends the round to
`lean/arena/rounds.json`, and regenerates the part of this file between the
`lean-rules` markers, `doc/lean-arena/progress.svg`, and
`doc/lean-arena/progress.html`. `python3 lean_arena.py
report` regenerates them from the checked-in results. The unit test fails when
a rule checks worse than in `results.json` on either route, or when any mutant
is accepted.

## Rules

<!-- lean-rules:start -->

Measured 2026-12-14 21:28 UTC on revision `7d7806360` with Z3 5.5.0 and Lean 4.34.0.

[![Z3 proof rules checked in Lean](doc/lean-arena/progress.svg)](doc/lean-arena/progress.html)

One core per proof rule, clustered by group. The left half of a core is the scripts route, the right half the verified checker (dark gray where it does not apply); the small satellites on each side are the rule's unit tests on that route. [`doc/lean-arena/progress.html`](doc/lean-arena/progress.html) is the same figure with hover details: a rule's unit tests, their fixtures and outcomes on both routes, and the reason a step does not check. GitHub shows HTML files as source and SVG files as plain images, so download the HTML file and open it in a browser. It is self-contained and makes no network requests.

| Status | Scripts | Verified checker |
|---|---:|---:|
| ACCEPT | 28 | 4 |
| PARTIAL | 1 | 2 |
| FAIL | 0 | 0 |
| UNSUPPORTED | 10 | 2 |
| NO FIXTURE | 14 | 2 |
| UNSOUND | 0 | 0 |
| not applicable | 0 | 43 |

Status: **ACCEPT**: every unit test of the rule checks and every mutant is rejected. **PARTIAL**: some unit tests check. **FAIL**: the route rejects them. **UNSUPPORTED**: the route does not handle the formulas or the rule yet (for example quantifiers, or uninterpreted functions in the verified checker). **NO FIXTURE**: no fixture makes Z3 use the rule yet. **UNSOUND**: a mutant was accepted. The verified checker reads clause logs only, so it does not apply to the rules of the legacy proof object.

### Assertions and lemmas

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `asserted` | an assertion of the input | ACCEPT | N/A | 3/3 (mutants rejected 2/2) | - | bounds, clauses, contradiction |
| `hypothesis` | a local hypothesis; checked inside the subproofs of the lemma row | ACCEPT | N/A | 3/3 (mutants rejected 2/2) | - | ite-term, xor |
| `lemma` | discharges the hypotheses of a refutation; the unit test keeps its subproof | ACCEPT | N/A | 3/3 (mutants rejected 2/2) | - | ite-term, xor |
| `true-axiom` | proves true | ACCEPT | N/A | 1/1 (mutants rejected 1/1) | - | division |
| `goal` | a goal of a tactic | NO FIXTURE | N/A | - | - | - |

### Propositional reasoning

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `mp` | from p and p = q (or p => q), q | ACCEPT | N/A | 3/3 (mutants rejected 2/2) | - | clauses, contradiction, denied-or |
| `unit-resolution` | resolves a clause with unit literals | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | bounds, clauses, denied-or |
| `and-elim` | a conjunct of a proved conjunction | PARTIAL | N/A | 2/3 (mutants rejected 2/2) | - | existential, quantified-and |
| `not-or-elim` | a negated disjunct of a denied disjunction | ACCEPT | N/A | 2/2 (mutants rejected 2/2) | - | denied-or |
| `def-axiom` | a Tseitin clause of a Boolean connective | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | equivalence, ite-formula, ite-term |
| `iff-true` | from p, p = true | NO FIXTURE | N/A | - | - | - |
| `iff-false` | from not p, p = false | NO FIXTURE | N/A | - | - | - |
| `commutativity` | swaps the arguments of a commutative operator | ACCEPT | N/A | 1/1 (mutants rejected 1/1) | - | doubled |
| `distributivity` | distributes one operator over another | NO FIXTURE | N/A | - | - | - |
| `intro-def` | introduces a name for a term | NO FIXTURE | N/A | - | - | - |
| `apply-def` | replaces a term by its introduced name | NO FIXTURE | N/A | - | - | - |
| `hyper-res` | hyper-resolution (Horn clause solving) | NO FIXTURE | N/A | - | - | - |

### Equality

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `refl` | t = t | UNSUPPORTED | N/A | 0/1 (mutants rejected 0/0) | - | quantified-or |
| `symm` | from s = t, t = s | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | chain, doubled, opposite-bounds |
| `trans` | from s = t and t = u, s = u | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | clauses, ite-formula, ite-term |
| `trans*` | transitivity along a chain of equalities | ACCEPT | N/A | 1/1 (mutants rejected 1/1) | - | chain |
| `monotonicity` | congruence: equal arguments give equal applications | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | chain, clauses, congruence |

### Rewriting

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `rewrite` | one rewriter step; ArenaCertified.md breaks it down by rewrite (1,145 rows) | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | clauses, contradiction, denied-or |
| `rewrite*` | several rewriter steps at once | NO FIXTURE | N/A | - | - | - |

### Theory lemmas

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `th-lemma arith farkas` | linear arithmetic conflict with Farkas coefficients | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | bounds, clauses, ite-term |
| `th-lemma arith bound` | a bound implied by other bounds | NO FIXTURE | N/A | - | - | - |
| `th-lemma arith triangle-eq` | x = y from x <= y and x >= y | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | division, doubled, ite-term |
| `th-lemma arith implied-eq` | an equality implied by arithmetic, for congruence | ACCEPT | N/A | 1/1 (mutants rejected 1/1) | - | opposite-bounds |
| `th-lemma arith` | an arithmetic lemma without a hint | ACCEPT | N/A | 2/2 (mutants rejected 2/2) | - | division |
| `th-lemma arith lp-input` | an input bound of the LP solver's explanation | ACCEPT | N/A | 3/3 (mutants rejected 3/3) | - | clauses, division, ite-term |
| `th-lemma arith lp-linear` | a linear combination of the LP solver's explanation | ACCEPT | N/A | 3/3 (mutants rejected 2/2) | - | clauses, division, ite-term |

### Quantifiers

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `nnf-pos` | negation normal form of a formula | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | instance, skolem, two-instances |
| `nnf-neg` | negation normal form of a negated formula | UNSUPPORTED | N/A | 0/1 (mutants rejected 0/0) | - | skolem |
| `sk` | Skolemization: an existential becomes a fresh function | UNSUPPORTED | N/A | 0/2 (mutants rejected 0/0) | - | existential, skolem |
| `mp~` | modus ponens over equisatisfiability (~) | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | instance, skolem, two-instances |
| `iff~` | an equivalence is an equisatisfiability | NO FIXTURE | N/A | - | - | - |
| `quant-intro` | rewrites under a binder | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | instance, skolem, two-instances |
| `proof-bind` | a proof abstracted over bound variables | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | instance, skolem, two-instances |
| `quant-inst` | instantiates a universal formula | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | instance, skolem, two-instances |
| `pull-quant` | pulls a quantifier out of a connective | NO FIXTURE | N/A | - | - | - |
| `push-quant` | pushes a quantifier into a conjunction | NO FIXTURE | N/A | - | - | - |
| `elim-unused` | drops unused bound variables | UNSUPPORTED | N/A | 0/3 (mutants rejected 0/0) | - | destructive-equality, tautology, unused-variable |
| `der` | destructive equality resolution | UNSUPPORTED | N/A | 0/1 (mutants rejected 0/0) | - | destructive-equality |

### Clause log (sat.smt)

| Rule | What it proves | Scripts | Verified checker | Unit tests, scripts | Unit tests, verified | Fixtures |
|---|---|---|---|---|---|---|
| `log assume` | an input clause, implied by an assertion | ACCEPT | ACCEPT | 3/3 (mutants rejected 3/3) | 3/3 (mutants rejected 3/3) | bounds, clauses, denied-or |
| `log rup` | a clause that follows by unit propagation from earlier clauses | ACCEPT | PARTIAL | 3/3 (mutants rejected 3/3) | 2/3 (mutants rejected 3/3) | clauses, congruence, denied-or |
| `log farkas` | a linear arithmetic lemma with Farkas coefficients | ACCEPT | ACCEPT | 3/3 (mutants rejected 3/3) | 3/3 (mutants rejected 3/3) | clauses, ite-formula, ite-term |
| `log bound` | a bound implied by other bounds | ACCEPT | ACCEPT | 1/1 (mutants rejected 1/1) | 1/1 (mutants rejected 1/1) | doubled |
| `log implied-eq` | an equality implied by arithmetic | ACCEPT | PARTIAL | 3/3 (mutants rejected 3/3) | 2/3 (mutants rejected 3/3) | doubled, opposite-bounds |
| `log cut` | an integer cut | NO FIXTURE | NO FIXTURE | - | - | - |
| `log arith` | an arithmetic lemma without a named hint | ACCEPT | UNSUPPORTED | 3/3 (mutants rejected 3/3) | 0/3 (mutants rejected 3/3) | division |
| `log euf` | an equality (congruence) lemma | ACCEPT | UNSUPPORTED | 3/3 (mutants rejected 3/3) | 0/3 (mutants rejected 3/3) | binary-congruence, chain, congruence |
| `log tseitin` | a Tseitin clause of a Boolean connective or ite | ACCEPT | ACCEPT | 2/2 (mutants rejected 0/0) | 2/2 (mutants rejected 0/0) | ite-term |
| `log cnf` | a clause of the input's CNF conversion | NO FIXTURE | NO FIXTURE | - | - | - |

<details>
<summary>First reason per rule and route that does not check</summary>

| Rule | Route | Reason |
|---|---|---|
| `and-elim` | scripts | unsupported (quantified-and): quantified formulas: the Lean checker states quantifier-free formulas only |
| `refl` | scripts | unsupported (quantified-or): equisatisfiability (~): the Lean checker states equivalences only |
| `nnf-pos` | scripts | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `nnf-neg` | scripts | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `sk` | scripts | unsupported (skolem): equisatisfiability (~): the Lean checker states equivalences only |
| `mp~` | scripts | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `quant-intro` | scripts | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `proof-bind` | scripts | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `quant-inst` | scripts | unsupported (skolem): quantified formulas: the Lean checker states quantifier-free formulas only |
| `elim-unused` | scripts | unsupported (destructive-equality): quantified formulas: the Lean checker states quantifier-free formulas only |
| `der` | scripts | unsupported (destructive-equality): quantified formulas: the Lean checker states quantifier-free formulas only |
| `log rup` | verified | unsupported (congruence): unsupported operator: f |
| `log implied-eq` | verified | unsupported (opposite-bounds): unsupported operator: f |
| `log arith` | verified | unsupported (division): unsupported operator: % |
| `log euf` | verified | unsupported (congruence): unsupported operator: f |

</details>

### Rounds

| Round | Date | Revision | Scripts: ACCEPT | PARTIAL | FAIL | UNSUPPORTED | NO FIXTURE | Verified: ACCEPT | UNSOUND | Note |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 2026-12-14 | `7d7806360` | 28 | 1 | 0 | 10 | 14 | 4 | 0 | first measurement: 53 rules on two routes, 29 fixtures |

<!-- lean-rules:end -->
