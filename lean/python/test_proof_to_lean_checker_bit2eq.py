"""Check a native bit2eq clause without contradictory cut-out premises."""

import unittest

import z3

import lean_arena as arena


class CheckerBit2eqTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        arena.build_z3check()

    def test_two_bit_equality_and_its_single_bit_mutant(self):
        fixture = arena.TEST_DIR / "log-bit2eq" / "bitwise-equal-pair" / "input.smt2"
        source = fixture.read_text(encoding="utf-8")
        entries, definitions, by_rule, _ = arena._log_steps(source)
        _, index = next(step for step in by_rule["log bit2eq"] if step[0] == "Bool, wide")
        unit, log, _ = arena.isolate_log(source, entries, definitions, index)
        declarations = arena._declarations_of(unit)
        header = [line for line in log.splitlines() if line.startswith(("(declare-", "(define-"))]
        _, *literals, hint = entries[index]

        def expand(term):
            if isinstance(term, list):
                return [expand(part) for part in term]
            return expand(definitions[term]) if term in definitions else term

        # The hint repeats the clause literals, not additional premises. Assume only
        # the complements of the clause under test, including for the mutant.
        for mutant, satisfiability, outcome in [
            (False, z3.unsat, "ACCEPTED"),
            (True, z3.sat, "REJECTED"),
        ]:
            with self.subTest(mutant=mutant):
                clause = list(literals)
                if mutant:
                    clause[0] = arena._negate(clause[0])
                assumptions = [arena._negate(literal) for literal in clause]
                unit_source = "\n".join([
                    declarations,
                    *["(assert %s)" % arena._sexpr_text(expand(term)) for term in assumptions],
                    "(check-sat)",
                ])
                unit_log = "\n".join([
                    *header,
                    *[arena._sexpr_text(["assume", term]) for term in assumptions],
                    arena._sexpr_text(["infer", *clause, hint]),
                    "(infer rup)",
                ])
                context = z3.Context()
                solver = z3.Solver(ctx=context)
                solver.set("timeout", 10000)
                solver.from_string(unit_source)
                self.assertEqual(solver.check(), satisfiability, unit_source)
                result = arena.check(("log-verified", unit_source, unit_log, mutant))
                self.assertEqual(result["outcome"], outcome, result)
