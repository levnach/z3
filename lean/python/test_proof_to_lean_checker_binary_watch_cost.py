"""Scale regression for binary implications in compiled-route CDCL."""

import sys
import unittest
from unittest import mock

import lean_proof_checker
from test_proof_to_lean_checker_case_search_cost import clause_search_certificate
from test_proof_to_lean_checker_farkas_cost import checker_modules, z3check


class BinaryWatchCostTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lean_proof_checker.build_z3check()

    def test_binary_implications_do_not_search_for_replacement_watches(self):
        z3cert, _ = checker_modules()
        graph = z3cert.Graph()
        root = graph.constant("root", "Bool") + 1
        clauses = []
        ends = []
        for arm in ("a", "b"):
            prev = root
            for i in range(256):
                lit = graph.constant(f"{arm}{i}", "Bool") + 1
                clauses.extend(([-prev, lit], [prev, -lit]))
                prev = lit
            ends.append(prev)
        # Both chains copy the root but their ends must disagree. One
        # polarity gives a conflict; after backjump the other gives another.
        a, b = ends
        clauses.extend(([a, b], [-a, -b]))
        empty_scans = 0

        def counted_range(*args):
            nonlocal empty_scans
            if args == (0,) and sys._getframe(1).f_code.co_name == "propagate_local":
                empty_scans += 1
            return range(*args)

        # Binary clauses have no third literal. Count entries into the
        # replacement scan (range(clause width - 2)), not its iterations.
        with mock.patch.object(z3cert, "range", counted_range, create=True):
            result, _, certificate = clause_search_certificate(z3cert, graph, clauses)

        self.assertIsNotNone(result, "CDCL did not finish the refutation")
        derived, failed, obligations, summary = z3check(certificate)
        self.assertEqual((derived, failed, obligations), (True, 0, 0), summary)
        self.assertEqual(empty_scans, 0, f"binary propagation started {empty_scans:,} empty scans")
