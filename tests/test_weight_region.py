"""Cross-check the reported geometry by ranking the four decimal scores directly."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
import run_weight_region as region


class TestWeightRegion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        vertices, cls.boundaries, _, cls.single_metric, _ = region.analyze()
        cls.vertices = [(F(row["weight_novelty_exact"]), F(row["weight_uniqueness_exact"])) for row in vertices]
        cls.vertex_flags = [row["vertex_included"] for row in vertices]
        cls.edge_flags = [row["edge_to_next_interior_included"] for row in vertices]
        with (region.RELEASE / "ranking_pool_scores.tsv").open() as source:
            cls.scores = {row["sequence_id"]: [F(row[m]) for m in region.METRICS]
                          for row in csv.DictReader(source, delimiter="\t")}
        with (region.RELEASE / "weighted_sum_top20.tsv").open() as source:
            cls.baseline = {row["sequence_id"] for row in csv.DictReader(source, delimiter="\t")}

    def select(self, x, y):
        w = ((1 - x - y) / 2, (1 - x - y) / 2, x, y)
        return set(sorted(self.scores,
                          key=lambda k: (-sum(v * u for v, u in zip(self.scores[k], w)), k))[:20])

    def test_polygon_matches_direct_selection(self):
        edges = list(zip(self.vertices, self.vertices[1:] + self.vertices[:1]))
        for i, ((x, y), (nx, ny)) in enumerate(edges):
            self.assertEqual(self.select(x, y) == self.baseline, self.vertex_flags[i])
            self.assertEqual(self.select((x + nx) / 2, (y + ny) / 2) == self.baseline, self.edge_flags[i])
        # Offset grid points avoid coinciding with the triangle edges.
        for a in range(21):
            for b in range(21 - a):
                x, y = F(4 * a + 1, 100), F(4 * b + 1, 100)
                inside = all((u - p) * (y - q) - (v - q) * (x - p) > 0
                             for (p, q), (u, v) in edges)
                self.assertEqual(self.select(x, y) == self.baseline, inside)

    def test_boundary_exchanges(self):
        for row in self.boundaries:
            t = F(row["moved_mass_exact"])
            dx, dy = region.PATHS[row["direction"]]
            for offset in (F(-1, 10**8), 0, F(1, 10**8)):
                chosen = self.select(F(1, 4) + (t + offset) * dx, F(1, 4) + (t + offset) * dy)
                if offset <= 0:
                    self.assertEqual(chosen, self.baseline)
                else:
                    self.assertEqual(chosen - self.baseline, set(row["enters_beyond"].split(",")))
                    self.assertEqual(self.baseline - chosen, set(row["exits_beyond"].split(",")))

    def test_zero_weight_axes(self):
        novelty, uniqueness = self.single_metric
        low = F(novelty["min_weight_exact"])
        high = F(novelty["max_weight_exact"])
        eps = F(1, 10**8)
        for weight in (low, F(45, 100), high - eps):
            self.assertEqual(self.select(weight, F(0)), self.baseline)
        for weight in (low - eps, high):
            self.assertNotEqual(self.select(weight, F(0)), self.baseline)
        self.assertFalse(uniqueness["matches_possible"])
        self.assertTrue(all(x > 0 for x, _ in self.vertices))
        self.assertEqual(len(self.select(F(0), F(45, 100)) & self.baseline), 16)
