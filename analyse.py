"""Audit saved exon counts and compare four proposed red-to-green ratios."""

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
# Each row states red matches per 100 green matches for exons 2, 3, 4, 5.
# C3 follows the submitted assignment code. Its report had a different last entry.
RATIOS = {
    "C0": [50, 50, 50, 50],
    "C1": [100, 100, 0, 0],
    "C2": [33, 33, 100, 100],
    "C3": [33, 33, 33, 100],
}


def read_counts():
    with (ROOT / "data/counts.csv").open() as f:
        rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
    if [r["region"] for r in rows] != list(range(1, 7)):
        raise ValueError("Expected one row per exon, ordered 1 to 6")
    for row in rows:
        a, b = row["red"], row["green"]
        if min(a, b) < 0 or a + b == 0:
            raise ValueError("Counts must be non-negative with a positive total")
        row.update(total=a + b, share=a / (a + b), scored=2 <= row["region"] <= 5)
    return rows


def deviance(red, green, ratio):
    # A positive count with a zero expectation has infinite deviance.
    # JSON null denotes that case. A zero observed count contributes zero.
    p = ratio / (100 + ratio)
    if p == 0 and red:
        return None
    total = red + green
    return 2 * sum(
        v * math.log(v / expected)
        for v, expected in [(red, total * p), (green, total * (1 - p))]
        if v
    )


def compare(rows):
    # Exons 1 and 6 provide context only. The four hypotheses have no ratios for them.
    scored = [r for r in rows if 2 <= r["region"] <= 5]
    if [r["region"] for r in scored] != [2, 3, 4, 5]:
        raise ValueError("Missing or out-of-order scored exons")
    models = []
    for name, ratios in RATIOS.items():
        fits = []
        for r, ratio in zip(scored, ratios, strict=True):
            share = ratio / (100 + ratio)
            red, green = r["red"], r["green"]
            expected = (red + green) * share
            fits.append(
                dict(
                    exon=r["region"],
                    share=share,
                    expected_red=expected,
                    expected_green=red + green - expected,
                    gap=red - expected,
                    score=deviance(red, green, ratio),
                )
            )
        models.append(dict(name=name, ratios=ratios, fits=fits))

    # Compare every candidate on the same set of exons in each scenario.
    scenarios = []
    for skip in [None, 2, 3, 4, 5]:
        totals = []
        for model in models:
            parts = [f["score"] for f in model["fits"] if f["exon"] != skip]
            totals.append(None if None in parts else sum(parts))
        ranked = sorted((v, i) for i, v in enumerate(totals) if v is not None)
        scenarios.append(
            dict(
                omit=skip,
                scores=totals,
                winner=ranked[0][1],
                margin=ranked[1][0] - ranked[0][0],
            )
        )
    return dict(counts=rows, models=models, scenarios=scenarios)


def main():
    report = compare(read_counts())
    OUT.mkdir(exist_ok=True)
    (OUT / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    # Publish each intermediate quantity alongside its inputs, without early rounding.
    with (OUT / "comparisons.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "pattern",
                "exon",
                "observed_red",
                "observed_green",
                "red_per_100_green",
                "expected_red_share",
                "expected_red",
                "expected_green",
                "red_minus_expected",
                "deviance",
            ]
        )
        for m in report["models"]:
            for ratio, fit in zip(m["ratios"], m["fits"], strict=True):
                row = report["counts"][fit["exon"] - 1]
                w.writerow(
                    [
                        m["name"],
                        fit["exon"],
                        row["red"],
                        row["green"],
                        ratio,
                        fit["share"],
                        fit["expected_red"],
                        fit["expected_green"],
                        fit["gap"],
                        fit["score"] if fit["score"] is not None else "incompatible",
                    ]
                )
    for s in report["scenarios"]:
        print(
            "Omitted",
            s["omit"],
            "Closest",
            report["models"][s["winner"]]["name"],
            "Scores",
            s["scores"],
        )


if __name__ == "__main__":
    main()
