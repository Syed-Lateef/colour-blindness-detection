"""Redraw the README figure from the saved full-precision analysis."""

import json
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

out = Path(__file__).resolve().parent / "results"
r = json.loads((out / "report.json").read_text())
fig, ax = plt.subplots(figsize=(10.4, 5.7), layout="constrained")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", alpha=0.17)
ax.set_axisbelow(True)
x = [2, 3, 4, 5]
ax.plot(
    x,
    [100 * a["red"] / (a["red"] + a["green"]) for a in r["counts"]],
    "o-",
    lw=3,
    color="#182e60",
    label="Observed",
)
for m, c in zip(r["models"], ["#08957b", "#bf4f52", "#6456d4", "#dd902e"]):
    ax.plot(
        x,
        [100 * v / (100 + v) for v in m["ratios"]],
        "o--",
        alpha=0.8,
        c=c,
        label=m["name"],
    )
ax.set(
    xticks=x,
    xlabel="Region",
    ylabel="Red share of combined counts (%)",
    ylim=(-2, 55),
    title="How closely do the four patterns follow the counts?",
)
ax.legend(ncol=5, loc="lower left")
fig.savefig(out / "chart.png", dpi=160, bbox_inches="tight")
