"""Check the input, each comparison, and the leave-one-exon-out results."""

import math
import unittest
from analyse import compare, deviance, read_counts


class Fit(unittest.TestCase):
    def setUp(self):
        self.rows = read_counts()
        self.report = compare(self.rows)

    def test_exact_and_impossible(self):
        self.assertAlmostEqual(deviance(3, 3, 50), 0)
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
                self.assertAlmostEqual(fit["expected_red"] / row["total"], ratio / 100)
                if ratio in (0, 100):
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
        fit = self.report["models"][0]["fits"][2]
        self.assertEqual(
            (fit["expected_red"], fit["expected_green"], fit["gap"]), (176, 176, 14)
        )
        self.assertAlmostEqual(fit["score"], 2.2296275294)

    def test_sensitivity(self):
        scenarios = self.report["scenarios"]
        self.assertEqual([r["winner"] for r in scenarios], [0] * 5)
        self.assertEqual([r["compatible"] for r in scenarios], [1, 1, 1, 1, 2])
        self.assertAlmostEqual(scenarios[0]["scores"][0], 25.89581442)
        self.assertAlmostEqual(scenarios[4]["scores"][3], 90.99149561)
        self.assertIsNone(deviance(3, 1, 100))
        self.assertEqual(deviance(3, 0, 100), 0)
