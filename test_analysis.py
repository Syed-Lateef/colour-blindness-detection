import unittest, csv
from analyse import ROOT, compare, deviance


class Fit(unittest.TestCase):
    def test_exact(self):
        self.assertAlmostEqual(deviance(3, 6, 50), 0)
        self.assertIsNone(deviance(1, 6, 0))
        self.assertEqual(deviance(0, 6, 0), 0)

    def test_sensitivity(self):
        with (ROOT / "data/counts.csv").open() as f:
            rows = [{k: int(v) for k, v in r.items()} for r in csv.DictReader(f)]
        scenarios = compare(rows)["scenarios"]
        self.assertEqual([r["winner"] for r in scenarios], [2, 2, 2, 0, 0])
        self.assertAlmostEqual(scenarios[0]["scores"][2], 105.799484, places=5)
        self.assertTrue(all(r["scores"][1] is None for r in scenarios))
