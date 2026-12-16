# Colour Blindness Detection · What can DNA counts tell us?

Two genes involved in red–green vision are so similar that a short piece of DNA can match both. My IISc coursework counted how often pieces matched sections of each gene. **Which of four proposed patterns comes closest to those counts? Would the answer change if we left one section out?**

This repository compares recorded counts. It cannot tell us whether a person has colour vision deficiency.

## From DNA to colour vision

![Schematic of a DNA double helix with A paired to T and C paired to G](results/dna.svg)

DNA has two strands. Think of them as the sides of a twisted ladder. The rungs pair **A** (adenine) with **T** (thymine) and **C** (cytosine) with **G** (guanine). The picture explains [base pairing](https://medlineplus.gov/genetics/understanding/basics/dna/). The letters are a schematic, separate from the measured data.

A gene is a stretch of DNA that carries instructions. Two neighbouring genes on the X chromosome provide instructions for light-sensitive proteins in retinal cells called cones.

| Gene | Label in the coursework | What it helps cones respond to |
|---|---|---|
| [OPN1LW](https://medlineplus.gov/genetics/gene/opn1lw/) | L or “red” | Longer wavelengths of light |
| [OPN1MW](https://medlineplus.gov/genetics/gene/opn1mw/) | M or “green” | Medium wavelengths of light |

The brain compares cone signals to distinguish colours. Changes affecting these genes can make certain reds and greens difficult to tell apart. [MedlinePlus explains the broader range of colour vision deficiencies](https://medlineplus.gov/genetics/condition/color-vision-deficiency/).

## What was counted?

Imagine identifying two similar books from short quotes. Some quotes point clearly to one book. Others appear in both. Here, a short piece of DNA is called a **read**. The sections being compared are **[exons](https://www.genome.gov/genetics-glossary/Exon)**, parts of a gene retained in the processed RNA copy.

The original assignment gave a clear match one count and split an ambiguous match between the two genes, half each. So 190 under L means 190 match counts assigned to that exon. It does not mean 190 people, 190 individual DNA letters or 190 red objects seen.

The [input table](data/counts.csv) transcribes all twelve totals from page 15 of my October 2024 IISc Data Analytics Assignment 5 report. The Python analysis starts from these totals and does not require or distribute individual DNA reads.

| Exon | L | M | Combined | L share | Used for scoring? |
|---:|---:|---:|---:|---:|---|
| 1 | 188 | 206 | 394 | 47.7% | Context only |
| 2 | 177 | 227 | 404 | 43.8% | Yes |
| 3 | 110 | 168 | 278 | 39.6% | Yes |
| 4 | 190 | 162 | 352 | 54.0% | Yes |
| 5 | 334 | 396 | 730 | 45.8% | Yes |
| 6 | 422 | 422 | 844 | 50.0% | Context only |

All four patterns specify predictions for **exons 2 through 5**. Those exons contribute 811 L and 953 M counts, for a total of 1,764. Pooling the counts would hide the fact that only exon 4 has more L than M matches.

## How I compared the patterns

### 1. Translate each prediction into a share

Each number below represents L matches **per 100 M matches**. For example, 50 L plus 100 M gives 150 matches, of which 50 ÷ 150 = 33.3% are L.

| Pattern | Exon 2 | Exon 3 | Exon 4 | Exon 5 |
|---|---:|---:|---:|---:|
| C0 | 50 | 50 | 50 | 50 |
| C1 | 100 | 100 | 0 | 0 |
| C2 | 33 | 33 | 100 | 100 |
| C3 | 33 | 33 | 33 | 100 |

**Source discrepancy.** The submitted Python code and notebook specify 100 for the last C3 entry. The written report lists 33 there. This analysis follows the code. It also uses the literal ratio 33 per 100, giving 33 ÷ 133 ≈ 24.8%.

![Observed L shares and the four predicted patterns](results/chart.png)

Read the bottom-left panel first. C2 predicts 50% L in exons 4 and 5, close to the recorded 54.0% and 45.8%. Its predictions for exons 2 and 3 fall well short.

### 2. Keep the total fixed

For exon 4, the recorded split is 190 L and 162 M. C2 predicts 100 L per 100 M, an even split.

| Calculation | Result |
|---|---:|
| Recorded total | 190 + 162 = 352 |
| Predicted L share | 100 ÷ (100 + 100) = 50% |
| Expected L and M counts | 176 each |
| Recorded minus expected | +14 L and −14 M |

Expected counts are averages, so they can include decimals. [All 16 comparisons](results/comparisons.csv) show observed counts, predicted shares, expected counts, gaps and scores.

### 3. Give every mismatch a score

I used **binomial deviance**. It gives zero for an exact match. A gap of ten percentage points matters more across hundreds of matches than across ten. Lower scores are better.

For each gene, multiply its observed count by the natural logarithm of observed divided by expected. Add the two terms and double the sum. For C2 on exon 4 this gives

```text
2 × [190 × ln(190 / 176) + 162 × ln(162 / 176)] ≈ 2.23
```

An observed zero contributes zero. A positive observation with an expected zero makes a pattern incompatible. This happens for C1 in both exons 4 and 5. The JSON uses `null` for these scores.

### 4. Add the four scores and check the winner

| Pattern | Exon 2 | Exon 3 | Exon 4 | Exon 5 | Total |
|---|---:|---:|---:|---:|---:|
| C0 | 19.13 | 4.73 | 63.10 | 48.28 | 135.24 |
| C1 | 6.20 | 12.19 | Impossible | Impossible | Impossible |
| **C2** | 69.03 | 29.27 | 2.23 | 5.27 | **105.80** |
| C3 | 69.03 | 29.27 | 136.31 | 5.27 | 239.88 |

Totals use unrounded values. **C2 leads C0 by 29.44 points.** C0 fits the first two scored exons better. C2 more than makes up that difference on exons 4 and 5.

## Does one exon change the answer?

![Contributions from each exon and changes in the lead when an exon is removed](results/sensitivity.png)

On the left, each bar compares C0 and C2 on one exon. On the right, each bar compares their totals after the indicated omission. Positive differences favour C2 because they mean C0 accumulated more mismatch points.

| Omitted exon | C0 | C2 | C3 | Closest | Lead |
|---|---:|---:|---:|---|---:|
| None | 135.24 | 105.80 | 239.88 | C2 | 29.44 |
| 2 | 116.11 | 36.77 | 170.85 | C2 | 79.34 |
| 3 | 130.51 | 76.53 | 210.62 | C2 | 53.97 |
| 4 | 72.14 | 103.57 | 103.57 | C0 | 31.43 |
| 5 | 86.96 | 100.53 | 234.61 | C0 | 13.57 |

C1 remains incompatible in every run. Removing exon 4 makes C2 and C3 identical on the remaining exons. **Removing either exon 4 or exon 5 puts C0 first.** This is a sensitivity check on the same observations, with no independent test set.

### Limits of the conclusion

The original coursework used a different subset-counting calculation. This reanalysis uses deviance as a descriptive comparison. Counting shared matches complicates the assumption that observations are independent. Even the winning pattern misses exon 2 by about 19 percentage points. Scores do not represent disease probabilities. The dataset contains no clinical labels against which to measure diagnostic accuracy.

## Reproduce the results

Use Python 3.11 or newer. Only the figures require Matplotlib.

```sh
python -m pip install -r requirements.txt
python analyse.py
python -m unittest -v
python plot.py
```

[analyse.py](analyse.py) validates the six rows, calculates every prediction and reruns the ranking with each scored exon removed. [test_analysis.py](test_analysis.py) checks the transcription, intermediate calculations, impossible predictions and all five rankings. [plot.py](plot.py) draws the DNA schematic and both figures. The portfolio uses the same [full-precision report](results/report.json).
