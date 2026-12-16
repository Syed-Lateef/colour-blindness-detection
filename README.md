# Colour blindness detection · how stable is a pattern match?

Four proposed arrangements predict different balances of red and green counts. Which one best matches the recorded totals? Would the answer change if one region were removed?

## Data and scope

The [input table](data/counts.csv) contains the four pairs of totals for regions 2–5 saved by my original IISc coursework notebook. The new code starts with **aggregate counts**. It does not repeat read alignment or use individual sequences. Counts are not independent clinical observations. This compares hypotheses and cannot diagnose colour blindness.

| Region | Red | Green | Observed red share |
|---|---:|---:|---:|
| 2 | 177 | 227 | 43.8% |
| 3 | 110 | 168 | 39.6% |
| 4 | 190 | 162 | 54.0% |
| 5 | 334 | 396 | 45.8% |

## How the comparison works

The original hypotheses specify red counts **per 100 green**, not per 100 total. For example, 50 per 100 green means 50 / 150 = 33.3% red.

| Pattern | Region 2 | Region 3 | Region 4 | Region 5 |
|---|---:|---:|---:|---:|
| C0 | 50 | 50 | 50 | 50 |
| C1 | 100 | 100 | 0 | 0 |
| C2 | 33 | 33 | 100 | 100 |
| C3 | 33 | 33 | 33 | 100 |

[analyse.py](analyse.py) turns each ratio into an expected share, then sums binomial deviance, `2 × Σ observed × log(observed / expected)`, over both colours and all included regions. Smaller is closer. An exact match scores zero. A positive observation where the model expects zero makes that pattern incompatible, stored as JSON null. This replaces the notebook's subset-counting calculation with a fresh scoring method.

![Measured and expected red shares](results/chart.png)

## Results

C2 scores **105.80**, ahead of C0 (135.24) and C3 (239.88). C1 cannot explain the positive red counts in regions 4 and 5. The scores are neither percentages nor probabilities of a condition.

| Region omitted | Closest pattern |
|---|---|
| None | C2 |
| 2 or 3 | C2 |
| 4 or 5 | C0 |

The first-place result depends on both later regions. In particular, a relative winner can still fit poorly. This small comparison has no independent test set or labelled clinical outcomes. [Full scores and sensitivity runs](results/report.json).

## Reproduce the analysis

From this repository with Python 3.11 or newer, use a fresh virtual environment.

```sh
python -m pip install -r requirements.txt
python analyse.py
python -m unittest -v
python plot.py
```

The analysis writes the numbers to `results/`. The plotting script reads those numbers and redraws the figure.
