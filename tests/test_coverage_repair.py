"""Compare the vectorized shortlist search to direct enumeration."""
import sys
import unittest
from itertools import combinations
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from run_coverage_repair import search_repairs


class CoverageRepairTest(unittest.TestCase):
    def test_every_budget_matches_direct_search(self):
        rng = np.random.default_rng(15)
        base = (0, 1, 2, 3, 4)
        for _ in range(10):
            scores = rng.random((9, 4))
            distance = rng.random((9, 9))
            distance = np.triu(distance, 1) + np.triu(distance, 1).T
            reliable = (distance <= .65) & (distance > 0)
            close = reliable & (distance < .25)
            tolerances = np.array([.08, .08, 0., .08])
            base_mean = scores[list(base)].mean(axis=0)
            original_close = sum(close[i, j] for i, j in combinations(base, 2))
            actual = search_repairs(base, scores, reliable, close, tolerances)
            for budget, record in enumerate(actual):
                options = []
                for members in combinations(range(9), len(base)):
                    removed = tuple(sorted(set(base) - set(members)))
                    added = tuple(sorted(set(members) - set(base)))
                    if len(added) > budget:
                        continue
                    near_count = sum(close[i, j] for i, j in combinations(members, 2))
                    if near_count > original_close or np.any(
                        scores[list(members)].mean(axis=0) < base_mean - tolerances - 1e-12
                    ):
                        continue
                    count = sum(reliable[i, j] for i, j in combinations(members, 2))
                    options.append((-count, len(added), near_count, removed, added))
                self.assertEqual(record["key"], min(options))
                self.assertEqual(record["feasible"], len(options))
                self.assertEqual(record["examined"], sum(
                    len(set(members) - set(base)) <= budget for members in combinations(range(9), len(base))
                ))


if __name__ == "__main__":
    unittest.main()
