"""Compare four stated count ratios using binomial deviance in log space."""

from pathlib import Path
import csv, json, math

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
RATIOS = {
    "C0": [50, 50, 50, 50],
    "C1": [100, 100, 0, 0],
    "C2": [33, 33, 100, 100],
    "C3": [33, 33, 33, 100],
}


def deviance(red, green, ratio):
    # Ratio means red counts per 100 green counts, NOT a percentage of both.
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
    scores = []
    for name, ratios in RATIOS.items():
        parts = [
            deviance(r["red"], r["green"], ratio) for r, ratio in zip(rows, ratios)
        ]
        scores.append(dict(name=name, ratios=ratios, parts=parts))
    scenarios = []
    for skip in [None, 0, 1, 2, 3]:
        totals = []
        for model in scores:
            used = [v for i, v in enumerate(model["parts"]) if i != skip]
            totals.append(None if None in used else sum(used))
        winner = min((v, i) for i, v in enumerate(totals) if v is not None)[1]
        scenarios.append(
            dict(
                omit=None if skip is None else rows[skip]["region"],
                scores=totals,
                winner=winner,
            )
        )
    return dict(counts=rows, models=scores, scenarios=scenarios)


def main():
    with (ROOT / "data/counts.csv").open() as f:
        rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
    assert [r["region"] for r in rows] == [2, 3, 4, 5]
    report = compare(rows)
    OUT.mkdir(exist_ok=True)
    (OUT / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(report["scenarios"])


if __name__ == "__main__":
    main()
