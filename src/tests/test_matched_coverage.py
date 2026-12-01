"""Compare the analytical mean with complete enumeration on a small graph."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'experiments'))
from check_matched_coverage import exact_matched_mean, run


class MatchedCoverageTests(unittest.TestCase):
    def test_all_bin_quotas_match_enumeration(self):
        bins = np.array([0, 0, 0, 1, 1, 2])
        resolved = np.ones((6, 6), dtype=bool)
        for i, j in [(0, 1), (0, 3), (0, 5), (2, 3), (2, 4), (3, 4)]:
            resolved[i, j] = resolved[j, i] = False
        for k in range(2, 7):
            strata = defaultdict(list)
            for members in combinations(range(6), k):
                quota = tuple(sorted(bins[list(members)]))
                strata[quota].append(list(members))
            for quota, lists in strata.items():
                with self.subTest(k=k, quota=quota):
                    count = sum(int(resolved[i, j]) for members in lists for i, j in combinations(members, 2))
                    self.assertEqual(exact_matched_mean(resolved, bins, lists[0]),
                                     Fraction(count, len(lists) * comb(k, 2)))

    def test_existing_output_is_preserved(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / 'exact_matched.tsv'
            path.write_text('existing result', encoding='utf-8')
            with self.assertRaises(FileExistsError):
                run(path)
            self.assertEqual(path.read_text(encoding='utf-8'), 'existing result')
