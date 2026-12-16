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

## A percentage of what?

The course’s Module 5, part 1, slide 22 defines each percentage as the **fraction of all matches assigned to L**. The earlier version of this project divided by the M count alone. That changed the winner. The slide also resolves a discrepancy in the submitted report about C3’s last entry.

| Pattern | Exon 2 | Exon 3 | Exon 4 | Exon 5 |
|---|---:|---:|---:|---:|
| Observed | 43.8% | 39.6% | 54.0% | 45.8% |
| C0 | 50% | 50% | 50% | 50% |
| C1 | 100% | 100% | 0% | 0% |
| C2 | 33% | 33% | 100% | 100% |
| C3 | 33% | 33% | 33% | 100% |

![Recorded and predicted proportions](results/chart.png)

Exon 4 has 190 L and 162 M matches. C0 expects half of 352, or 176 of each. C2 expects all 352 to be L. Even one M match conflicts with that exact prediction.

## How I checked the fit

For each exon, multiply its total by the predicted share to get the expected L count. The remainder goes to M. I measure the mismatch with binomial deviance, twice the sum of observed × ln(observed / expected) for the two counts. A perfect match scores zero. A positive count where a model expects zero rules it out under the literal model. The [calculation table](results/comparisons.csv) shows all 16 comparisons.

**C0 is the only compatible pattern across all four exons.** Its mismatch score is 25.90. All the others predict 100% or 0% somewhere both counts are positive. Exon 3 contributes the largest mismatch for C0. Leaving out any one exon still favours C0. Without exon 5, C3 also becomes possible but scores 90.99 versus 20.62 for C0.

![Robustness to leaving out one exon](results/sensitivity.png)

These are strict predictions with no allowance for misassignment. Shared matches may also violate independence. The course folder has the reference and transformed sequence, but lacks the original reads and index map. I verified the transcription against the report and could not independently recount the matches. There are no clinical labels. The scores are descriptive and cannot establish diagnostic accuracy.

## Reproduce the results

Use Python 3.11 or newer. Only the figures require Matplotlib.

```sh
python -m pip install -r requirements.txt
python analyse.py
python -m unittest -v
python plot.py
```

[analyse.py](analyse.py) validates the six rows, calculates every prediction and reruns the ranking with each scored exon removed. [test_analysis.py](test_analysis.py) checks the transcription, intermediate calculations, impossible predictions and all five rankings. [plot.py](plot.py) draws the DNA schematic and both figures. The portfolio uses the same [full-precision report](results/report.json).
