"""Rebuild Figures 1–6 from saved results. Run from any working directory."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import simulations
from matplotlib.ticker import FormatStrFormatter
from paired import N, sample

BASE = Path(__file__).resolve().parents[1]


def profiles(results, out):
    """Figure 1. The four example maps share one configuration of cells."""
    with open(results / "paired.csv") as f:
        rows = list(csv.DictReader(f))
    r = np.arange(1, 6) * 0.05

    def means(s):
        a = np.array(
            [
                [float(d[f"mean_Z{i:02d}"]) for i in (5, 10, 15, 20, 25)]
                for d in rows
                if d["setting"] == s
            ]
        )
        assert a.shape == (5, 5)
        return a.mean(axis=0)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "legend.frameon": False,
        }
    )
    fig = plt.figure(figsize=(6.46, 4.98))
    gs = fig.add_gridspec(
        2,
        3,
        left=0.036,
        bottom=0.102,
        right=0.982,
        top=0.92,
        wspace=0.48,
        hspace=0.31,
        width_ratios=(1, 1, 1.3),
    )
    rng = np.random.default_rng(91354)
    x = rng.random((N, 2))
    # Use the same coordinates in all four illustrations. No selection by Q.
    for j, (eta, label) in enumerate([(0, "Inhibition"), (0.95, "Mixed")]):
        for k, kappa in enumerate([0.70, 0.90]):
            ax = fig.add_subplot(gs[j, k])
            ids = sample(x, rng, eta, kappa, reps=1)[0]
            other = np.ones(N, dtype=bool)
            other[ids] = False
            ax.scatter(*x[other].T, s=1.3, c="#c5ccd0", linewidths=0)
            ax.scatter(*x[ids].T, s=5.7, c="#162833", linewidths=0)
            ax.set(xlim=(-0.01, 1.01), ylim=(-0.01, 1.01), aspect="equal", xticks=[], yticks=[])
            ax.spines[:].set_visible(True)
            ax.spines[:].set_edgecolor("#9da9ae")
            ax.set_title(f"{label}, " + r"$\kappa=$" + f"{kappa:.2f}", pad=6, fontsize=9)
        ax = fig.add_subplot(gs[j, 2])
        ax.axhline(0, color="#6d7479", lw=0.8, ls=":")
        for suffix, color, ls, marker in [("70", "#12678c", "-", "o"), ("90", "#a34217", "--", "s")]:
            ax.plot(
                r,
                means(label + suffix),
                label=r"$\kappa=0.$" + suffix,
                c=color,
                ls=ls,
                lw=1.5,
                marker=marker,
                ms=4.2,
            )
        ax.set(
            xticks=r,
            xticklabels=[f".{i:02d}" for i in [5, 10, 15, 20, 25]],
            xlim=(0.038, 0.262),
            ylim=(-4.6, 5.2),
            yticks=np.arange(-4, 5, 2),
        )
        ax.tick_params(labelsize=8)
        ax.set_title("Mean standardized deviation", fontsize=9, pad=7)
        if j == 0:
            ax.legend(loc="upper left", fontsize=8.4, handlelength=2.6, borderaxespad=0.15)
        if j == 1:
            ax.set_xlabel("Radius", fontsize=9)
    fig.savefig(
        out / "profiles.pdf",
        metadata={"Title": "Inhibition and mixed patterns across radii", "CreationDate": None},
    )
    plt.close(fig)
    print("profiles.pdf")


def survival(results, out):
    """Figure 6. The left and right panels have different vertical scales."""
    with (results / "HGSOC_pvalues.csv").open() as f:
        archive = list(csv.DictReader(f))
    with (results / "HGSOC_Cox_results.csv").open() as f:
        tests = {row["method"]: float(row["p_value"]) for row in csv.DictReader(f)}
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#69757d",
            "axes.linewidth": 0.7,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.frameon": False,
            "axes.axisbelow": True,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.25, 3.32), gridspec_kw={"width_ratios": [1.65, 1]})
    fig.subplots_adjust(left=0.103, right=0.989, top=0.873, bottom=0.255, wspace=0.274)
    navy = "#172e3b"
    for ax, title, end in zip(
        [a, b], ["A    Separate models by radius", "B    Multiscale tests"], [0.20, 0.40]
    ):
        ax.set_title(title, fontsize=10.25, loc="left", pad=10, fontweight="medium")
        ax.set_ylim(0, end)
        ax.set_yticks(np.linspace(0, end, 5))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.grid(axis="y", lw=0.55, color="#d3dade")
        ax.axhline(0.05, color="#30383b", lw=1.15, ls=":", zorder=2)
    for method, name, color, style in (
        ("Single-KAMP", "Signed KAMP", "#12678c", "-"),
        ("K", "Conventional $K$", "#b74912", "--"),
    ):
        x, y = zip(
            *[
                (float(row["radius"]), float(row["p_value"]))
                for row in archive
                if row["method"] == method
            ]
        )
        assert len(x) == 195 and np.allclose(x, np.linspace(0, 200, 200)[5:])
        a.plot(x, y, color=color, ls=style, lw=1.5, label=name)
    a.set(
        xlim=(0, 201),
        xticks=[0, 40, 80, 120, 160, 200],
        ylabel="Survival association $p$-value",
        xlabel="Radius",
    )
    a.legend(
        loc="upper center",
        ncol=2,
        fontsize=8.8,
        bbox_to_anchor=(0.5, -0.255),
        columnspacing=1.3,
        borderaxespad=0,
        handlelength=2.2,
    )
    # Keep panel A at the same size and position as in the original figure.
    # Use a little of the inter-panel space for the fourth label in B.
    pos = b.get_position()
    b.set_position([0.656, pos.y0, pos.x1 - 0.656, pos.height])
    b.tick_params(axis="x", length=0, pad=5.5, labelsize=8.6)
    xs = [0.125, 0.347, 0.662, 0.905]
    keys = ["Q", "log1pQ", "KAMP-CCT", "SPOT"]
    for j, (x, key) in enumerate(zip(xs, keys)):
        y = tests[key]
        b.plot(x, y, marker=["o", "o", "s", "s"][j], markeredgecolor=navy,
               markerfacecolor=["white", navy, "white", navy][j],
               mew=1.1, ms=5.5, zorder=4)
        b.text(x, y + [0.018, 0.018, 0.018, 0.055][j],
               f"{y:.4f}" if j != 3 else f"{y:.5f}",
               ha="center", va="bottom", fontsize=8.6, color=navy, zorder=5)
    b.set(xlim=(0, 1), xticks=xs,
          xticklabels=["$Q$", r"$\log(1+Q)$", "KAMP–CCT", "SPOT"])
    for start, end, caption in [(0.024, 0.48, "Multi-KAMP"),
                                (0.516, 0.993, "Combined $p$-values")]:
        b.plot([start, end], [-0.148, -0.148], lw=0.7, color="#788996",
               transform=b.get_xaxis_transform(), clip_on=False)
        b.text((start + end) / 2, -0.206, caption, ha="center", va="center",
               fontsize=8.85, transform=b.get_xaxis_transform())
    fig.savefig(
        out / "survival.pdf",
        metadata={
            "Title": "Immune-cell organization and overall survival in HGSOC",
            "CreationDate": None,
        },
    )
    plt.close(fig)
    print("survival.pdf")


def qqplot(results, out):
    """Figure 2. Use new quantiles if supplied, otherwise the original R plotting windows."""
    quantiles = results / "qq_quantiles.csv"
    if quantiles.exists():
        with quantiles.open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
    else:
        # Only the original PNG was retained. These are the three window
        # positions used in the manuscript's QQplot.tex, in source pixels.
        image = plt.imread(results / "original_QQplot.png")
        if image.shape[:2] != (900, 2610):
            raise ValueError("Expected the original 2610 by 900 image or qq_quantiles.csv.")
    ink = "#172330"
    axis = "#374956"
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": axis,
            "axes.linewidth": 0.6,
            "axes.labelcolor": ink,
        }
    )
    fig = plt.figure(figsize=(465.756 / 72, 185.728 / 72))
    for j, (kind, title) in enumerate(simulations.BG):
        # The manuscript uses square panels with unequal axis ranges.
        ax = fig.add_axes(
            [(32.04 + j * 146.45) / 465.756, 34.90 / 185.728, 131.51 / 465.756, 131.51 / 185.728]
        )
        if quantiles.exists():
            panel = [r for r in rows if r["type"] == kind]
            q = np.array(
                [[float(r[k]) for k in ("theoretical", "lower", "upper", "empirical")] for r in panel]
            )
            if q.shape != (1000, 4) or not np.isfinite(q).all():
                raise ValueError(f"Expected 1000 Q-Q ranks for {kind}.")
            x, lo, hi, y = q.T
            ax.fill_between(x, lo, hi, facecolor="#D8E8F4", edgecolor="none")
            ax.plot([0, 20], [0, 20], color="#586777", linestyle="--", lw=0.75)
            ax.scatter(x, y, s=2.6, c="#7033A1", linewidths=0)
        else:
            left = (141, 1007, 1873)[j]
            # Place the panel exactly as in the manuscript, clipping the
            # archived horizontal and vertical labels at the plot boundaries.
            ax.imshow(
                image[320:717, left : left + 707],
                extent=(0, 20, 0, 25 * 397 / 396.5),
                origin="upper",
                aspect="auto",
                interpolation="none",
            )
        ax.set(xlim=(0, 20), ylim=(0, 25), xticks=np.arange(0, 21, 5), yticks=np.arange(0, 26, 5))
        ax.tick_params(
            length=2.7, width=0.58, labelsize=8.9, color=axis, labelcolor=ink, labelleft=j == 0, pad=2.2
        )
        ax.set_title(title, color=ink, fontsize=9.6, fontweight="bold", pad=7)
        if j == 0:
            fig.text(
                0.021,
                0.542,
                "Permutation quantiles of $Q$",
                ha="center",
                va="center",
                rotation="vertical",
                fontsize=10.2,
                color=ink,
            )
        if j == 1:
            fig.text(
                0.52,
                0.057,
                r"Theoretical $\chi^2_5$ quantiles",
                fontsize=10.2,
                ha="center",
                va="center",
                color=ink,
            )
    fig.savefig(
        out / "QQplot.pdf",
        metadata={"Title": "Permutation quantiles under random labeling", "CreationDate": None},
    )
    plt.close(fig)
    print("QQplot.pdf")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results", type=Path, default=BASE / "results", help="Directory containing the inputs"
    )
    parser.add_argument("--out", type=Path, default=BASE.parent / "output" / "figures", help="Destination for PDFs")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for fn in (profiles, qqplot, simulations.plot, survival):
        with mpl.rc_context():
            fn(args.results, args.out)


if __name__ == "__main__":
    main()
