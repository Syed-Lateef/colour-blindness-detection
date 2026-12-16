"""Draw a schematic DNA primer and the measured results from report.json."""

import json
from pathlib import Path
from math import sin, cos, pi
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent / "results"
INK, BLUE, GOLD, SLATE = "#132d50", "#2355ce", "#bd6519", "#4e6683"


def dna():
    """The four letter pairs explain base pairing. No sample sequence is shown."""
    svg = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 840 260" role="img" aria-label="DNA schematic. Adenine pairs with thymine. Cytosine pairs with guanine.">
    <defs>
    <linearGradient id="cv-backbone"><stop stop-color="#1b42b6"/><stop offset=".46" stop-color="#4c83ff"/><stop offset="1" stop-color="#1a42ab"/></linearGradient>
    <linearGradient id="cv-second"><stop stop-color="#056883"/><stop offset=".5" stop-color="#1cbbbc"/><stop offset="1" stop-color="#047087"/></linearGradient>
    </defs>"""
    ]

    def point(t, side):
        # Two tracks switch depth at each turn.
        return (24 + 792 * t, 130 - side * 88 * sin(t * 4 * pi))

    for front in (False, True):
        if front:
            for i in range(1, 48):
                a, b = point(i / 48, 1), point(i / 48, -1)
                for (x, y), col in [(a, "#84a9ed"), (b, "#56babc")]:
                    svg.append(
                        f'<path d="M{x} {y:.1f}V130" stroke="{col}" stroke-width="7" stroke-linecap="round" opacity=".75"/>'
                    )
        for side, paint in [(1, "cv-backbone"), (-1, "cv-second")]:
            for half in range(4):
                # Within each half-turn the foreground switches at the widest point.
                for part in range(2):
                    start = 2 * half + part
                    if (side * cos((start + 0.5) * pi / 2) > 0) != front:
                        continue
                    pts = [point((start + k / 18) / 8, side) for k in range(19)]
                    line = "M" + " L".join(f"{x:.1f} {y:.1f}" for x, y in pts)
                    stroke = (
                        f"url(#{paint})"
                        if front
                        else ("#89aaf3" if side == 1 else "#77cdce")
                    )
                    svg.append(
                        f'<path d="{line}" fill="none" stroke="#f5f9ff" stroke-width="22" stroke-linecap="round"/>'
                    )
                    svg.append(
                        f'<path d="{line}" fill="none" stroke="{stroke}" stroke-width="16" stroke-linecap="round"/>'
                    )
                    svg.append(
                        f'<path d="{line}" transform="translate(0,-3)" fill="none" stroke="#fff" stroke-opacity=".32" stroke-width="3" stroke-linecap="round"/>'
                    )
    for k, pair in enumerate(["AT", "CG", "TA", "GC"]):
        x = 123 + 198 * k
        svg.append(
            f'<g data-pair="{pair[0]}"><rect class="cv-pair-halo" x="{x-34}" y="59" width="68" height="142" rx="30" fill="#fff" stroke="#4972bf" opacity="0"/>'
        )
        for y, base in zip([98, 162], pair):
            colour = {"A": "#1845b9", "T": "#7140b6", "C": "#076875", "G": "#a85112"}[
                base
            ]
            svg.append(
                f'<circle cx="{x}" cy="{y}" r="26" fill="{colour}" stroke="white" stroke-width="4"/><text x="{x}" y="{y+10}" font-family="Arial,sans-serif" font-size="30" font-weight="bold" text-anchor="middle" fill="white">{base}</text>'
            )
        svg.append("</g>")
    (OUT / "dna.svg").write_text("\n".join(svg + ["</svg>"]) + "\n")


def style(ax):
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color="#dee7f2")
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelcolor=SLATE, pad=6)


def plots(r):
    # A common scale and separate labels keep the figure usable without colour.
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), facecolor="#f7faff")
    fig.subplots_adjust(
        hspace=0.59, wspace=0.38, left=0.09, right=0.96, top=0.79, bottom=0.1
    )
    fig.text(
        0.045,
        0.915,
        "How much of each exon’s count came from the red gene?",
        fontsize=18,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.045,
        0.86,
        "Bars show the recorded share. Vertical ticks mark each pattern’s prediction. All panels use the same scale.",
        color=SLATE,
        fontsize=12,
    )
    for m, ax in zip(r["models"], axes.flat):
        style(ax)
        ax.set_title(m["name"], loc="left", color=INK, weight="bold")
        ax.set(
            xlim=(-0.02, 0.69),
            ylim=(3.6, -0.6),
            yticks=range(4),
            yticklabels=[f"Exon {i}" for i in range(2, 6)],
        )
        ax.set_xticks([0, 0.25, 0.5], ["0%", "25%", "50%"])
        for i, fit in enumerate(m["fits"]):
            obs = r["counts"][i + 1]["share"]
            ax.barh(i, obs, color="#93b9fa", height=0.52)
            ax.vlines(fit["share"], i - 0.36, i + 0.36, color=INK, lw=3)
            ax.text(
                max(obs, fit["share"]) + 0.022, i, f"{obs:.1%}", color=INK, va="center"
            )
    fig.savefig(OUT / "chart.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.1), facecolor="#f7faff")
    fig.subplots_adjust(left=0.085, right=0.97, wspace=0.46, top=0.75, bottom=0.16)
    fig.text(
        0.04,
        0.9,
        "Why the closest pattern changes",
        color=INK,
        fontsize=21,
        weight="bold",
    )
    for ax in axes:
        style(ax)
        ax.set_facecolor("none")
        ax.axvline(0, color=INK, lw=0.9)
    for ax, title, labels, gaps in [
        (
            axes[0],
            "Contribution from each exon",
            [f"Exon {i}" for i in range(2, 6)],
            [
                a["score"] - b["score"]
                for a, b in zip(r["models"][0]["fits"], r["models"][2]["fits"])
            ],
        ),
        (
            axes[1],
            "Lead after leaving one exon out",
            ["All four", "Omit 2", "Omit 3", "Omit 4", "Omit 5"],
            [s["scores"][0] - s["scores"][2] for s in r["scenarios"]],
        ),
    ]:
        ax.set_title(title, loc="left", color=INK, weight="bold", pad=13)
        ax.set(yticks=range(len(labels)), yticklabels=labels, xlim=(-100, 120))
        ax.invert_yaxis()
        for i, gap in enumerate(gaps):
            col = BLUE if gap > 0 else GOLD
            ax.barh(i, gap, color=col, height=0.55)
            ax.text(
                gap + (4 if gap > 0 else -4),
                i,
                f"C{2 if gap>0 else 0} · {abs(gap):.2f}",
                va="center",
                ha="left" if gap > 0 else "right",
                color=INK,
                fontsize=10,
            )
        ax.set_xticks([-50, 0, 50, 100])
        ax.set_xlabel(
            "← C0 closer      Score difference      C2 closer →",
            color=SLATE,
            labelpad=10,
        )
    fig.savefig(OUT / "sensitivity.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    dna()
    plots(json.loads((OUT / "report.json").read_text()))
