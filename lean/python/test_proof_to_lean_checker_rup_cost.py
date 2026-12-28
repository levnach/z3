"""Scale regression for normalizing RUP steps with native dependency pools."""

import unittest

import lean_arena
from test_proof_to_lean_checker_case_search_cost import normalized
from test_proof_to_lean_checker_farkas_cost import z3check


def chain_with_dependencies(length):
    """An implication chain whose dependency order is not a propagation order."""
    declarations = ["(declare-fun p%d () Bool)" % i for i in range(length + 1)]
    clauses = ["p0"]
    clauses.extend("(not p%d) p%d" % (i, i + 1) for i in range(length))
    clauses.append("(not p%d)" % length)
    source = declarations + ["(assert %s)" % clauses[0]]
    source += ["(assert (or %s))" % clause for clause in clauses[1:-1]]
    source.append("(assert %s)" % clauses[-1])
    log = declarations + ["(declare-fun rup () Proof)"]
    for cid, clause in enumerate(clauses, 1):
        log.extend(["(define-const d%d Proof (deps %d))" % (cid, cid),
                    "(assume %s d%d)" % (clause, cid)])
    # Alternating links are in different blocks, so sweeping in either direction
    # can traverse only a constant number of consecutive links per pass.
    links = list(range(2, length + 2))
    deps = [1, *links[::2], *links[1::2], length + 2]
    log.extend(["(define-const end Proof (deps %d %s))" %
                (length + 3, " ".join(map(str, deps))), "(infer rup end)"])
    return "\n".join(source + ["(check-sat)"]) + "\n", "\n".join(log) + "\n"


class RupDependencyCostTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_arena.build_z3check()

    def test_dependency_pool_propagation_scales_with_chain_length(self):
        small, large = 96, 768
        growth = 16  # Eight times the links; allow twice the growth of linear work.
        baseline = None
        for length in (small, large):
            source, log = chain_with_dependencies(length)
            limit = None if baseline is None else growth * baseline
            result = normalized(source, log, limit)
            if result["over"]:
                self.fail(f"{small} links took {baseline:,} checker Python lines; "
                          f"{large} links exceeded {limit:,} "
                          f"({growth}x the work for {large // small}x the links)")
            self.assertTrue(result["done"], result["stats"])
            derived, failed, obligations, summary = z3check(result["certificate"])
            self.assertTrue(derived and failed == 0 and obligations == 0, summary)
            baseline = result["lines"]
