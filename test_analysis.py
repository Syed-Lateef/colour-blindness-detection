"""Check the input, each comparison, and the leave-one-exon-out results."""

import math
import unittest
from analyse import compare, deviance, read_counts


class Fit(unittest.TestCase):
    def setUp(self):
        self.rows = read_counts()
        self.report = compare(self.rows)

    def test_exact_and_impossible(self):
        self.assertAlmostEqual(deviance(3, 6, 50), 0)
        self.assertIsNone(deviance(1, 6, 0))
        self.assertEqual(deviance(0, 6, 0), 0)

    def test_report_transcription(self):
        self.assertEqual([r["red"] for r in self.rows], [188, 177, 110, 190, 334, 422])
        self.assertEqual(
            [r["green"] for r in self.rows], [206, 227, 168, 162, 396, 422]
        )
        self.assertEqual([r["region"] for r in self.rows if r["scored"]], [2, 3, 4, 5])
        self.assertEqual(sum(r["total"] for r in self.rows if r["scored"]), 1764)
        # Altering an unscored exon must have no effect on the ranking.
        self.assertEqual(
            compare(self.rows[1:-1])["scenarios"], self.report["scenarios"]
        )

    def test_intermediate_values(self):
        for m in self.report["models"]:
            for row, fit, ratio in zip(
                self.rows[1:-1], m["fits"], m["ratios"], strict=True
            ):
                self.assertEqual(row["region"], fit["exon"])
                self.assertAlmostEqual(
                    fit["expected_red"] + fit["expected_green"], row["total"]
                )
                self.assertAlmostEqual(
                    fit["expected_red"] / fit["expected_green"], ratio / 100
                )
                if ratio == 0:
                    self.assertIsNone(fit["score"])
                    continue

                # Independently check deviance as twice the log-likelihood difference.
                def log_likelihood(p):
                    return row["red"] * math.log(p) + row["green"] * math.log1p(-p)

                self.assertAlmostEqual(
                    fit["score"],
                    2 * (log_likelihood(row["share"]) - log_likelihood(fit["share"])),
                )
        self.assertEqual(self.report["models"][3]["ratios"], [33, 33, 33, 100])
        fit = self.report["models"][2]["fits"][2]
        self.assertEqual(
            (fit["expected_red"], fit["expected_green"], fit["gap"]), (176, 176, 14)
        )
        self.assertAlmostEqual(fit["score"], 2.2296275294)

    def test_sensitivity(self):
        scenarios = self.report["scenarios"]
        self.assertEqual([r["winner"] for r in scenarios], [2, 2, 2, 0, 0])
        self.assertEqual(
            [round(r["margin"], 2) for r in scenarios],
            [29.44, 79.34, 53.97, 31.43, 13.57],
        )
        self.assertAlmostEqual(scenarios[0]["scores"][2], 105.799484, places=5)
        self.assertTrue(all(r["scores"][1] is None for r in scenarios))
        self.assertEqual(scenarios[3]["scores"][2], scenarios[3]["scores"][3])
