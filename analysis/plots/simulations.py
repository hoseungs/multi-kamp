"""Figures 3–5. Plot empirical rejection rates on the archived simulation grid."""

import csv
from collections import defaultdict

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BG = (
    ("hom", "Homogeneous"),
    ("inhomx2", r"Inhomogeneous ($x^2$)"),
    ("inhomholes", "Inhomogeneous (holes)"),
)
PAIRS = ((2000, 0.10), (5000, 0.05))
ABUNDANCE = (0.01, 0.05, 0.10)
NVAL = list(range(1000, 5001, 1000))
KAPPA = np.arange(21) / 20
GRIDS = (0.05, 0.15, 0.25)
KERNELS = ((0.03, 50), (0.105, 25), (0.18, 25))
Q, BONF, CCT = "Multi-KAMP", "KAMP-minP w/ Bonferroni", "CCT"
JOINT = (Q, BONF, CCT)
ALL = JOINT + GRIDS
# Colour, dash pattern, symbol and width remain fixed across panels.
STYLE = {
    Q: ("#045c88", "-", "o", 1.95),
    BONF: ("#c75a12", (0, (4.0, 2.1)), "s", 1.47),
    CCT: ("#272936", (0, (0.75, 1.95)), "^", 1.32),
    0.05: ("#00866a", (0, (6.8, 1.95)), "D", 1.18),
    0.15: ("#8053a4", (0, (4, 1.8, 1, 1.8)), "v", 1.25),
    0.25: ("#cc5177", (0, (1.8, 1.8)), ">", 1.16),
}
INK = "#202830"
PLOT_STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#89959b",
    "axes.linewidth": 0.55,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
    "xtick.major.size": 2.3,
    "ytick.major.size": 2.3,
    "xtick.color": "#354048",
    "ytick.color": "#354048",
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "lines.dash_capstyle": "round",
    "legend.frameon": False,
    "axes.unicode_minus": False,
}


def read(results):
    data = defaultdict(dict)
    for filename, measure, denom in [
        ("type1error_summary", "type1_error", 3000),
        ("power_summary", "power", 1000),
    ]:
        with (results / f"{filename}.csv").open(encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                exp = row.get("experiment", "null")
                n, pi, bg = int(row["lambda_n"]), float(row["abundance"]), row["type"]
                method = row["method"]
                if method.startswith("single-KAMP"):
                    r = float(row["radius"])
                    if r not in GRIDS:
                        continue  # The paper displays three of five radii.
                    method = r
                else:
                    assert method in JOINT and row["radius"] == "NA"
                key = (exp, bg, n, pi)
                if exp == "clustered":
                    key += (float(row["sd"]), int(row["k"]))
                elif exp in ("inhib", "mixed"):
                    assert (n, pi) in PAIRS and float(row["eta"]) == (0.95 if exp == "mixed" else 0)
                    assert int(row["k"]) == 20 and float(row["sd"]) == 0.05
                    key += (float(row["kappa"]),)
                else:
                    assert exp == "null"
                value = int(row["n_reject"]) / denom
                assert int(row["n_total"]) == denom and abs(value - float(row[measure])) < 1e-12
                assert method not in data[key] and 0 <= value <= 1
                data[key][method] = value
    expected = set()
    for bg, _ in BG:
        for n in NVAL:
            for pi in ABUNDANCE:
                expected.add(("null", bg, n, pi))
                for s, k in KERNELS:
                    expected.add(("clustered", bg, n, pi, s, k))
        for n, pi in PAIRS:
            for exp in ["inhib", "mixed"]:
                for u in KAPPA:
                    expected.add((exp, bg, n, pi, u))
    assert len(data) == 432 and set(data) == expected
    assert all(set(v) == set(ALL) for v in data.values())
    return data


def label(m, short=False):
    if m in JOINT:
        return {Q: Q, BONF: "Bonferroni", CCT: CCT}[m]
    return ("" if short else "KAMP, ") + rf"$r={m:.2f}$"


def handles(mm, small=False):
    result = []
    for m in mm:
        c, ls, s, w = STYLE[m]
        result.append(
            Line2D(
                [],
                [],
                label=label(m, small),
                color=c,
                lw=w,
                ls=ls,
                marker=s,
                ms=3.6 if not small else 3.1,
                mfc=c if m == Q else "white",
                mec=c,
                mew=0.83,
            )
        )
    return result


def legend(fig, y=0.0, small=False):
    order = [v for pair in zip(JOINT, GRIDS) for v in pair]
    fig.legend(
        handles=handles(order),
        loc="lower center",
        bbox_to_anchor=(0.514, y),
        fontsize=8.6 if not small else 8.3,
        ncol=3,
        borderaxespad=0,
        columnspacing=2.2,
        handlelength=2.65,
        handletextpad=0.57,
        labelspacing=0.55,
    )


def save(fig, name, title):
    fig.savefig(name, format="pdf", metadata={"Title": title, "CreationDate": None})
    plt.close(fig)
    print(name.name)


def curves(data, out):
    pairs = PAIRS
    mm = ALL
    fig, axes = plt.subplots(2 * len(pairs), 3, figsize=(6.8, 7.96), sharex=True, sharey=True)
    left, right = 0.091, 0.949
    bottom, top = (0.142, 0.888)
    fig.subplots_adjust(left=left, right=right, top=top, bottom=bottom, wspace=0.115, hspace=0.18)
    ticks = np.arange(6) / 5
    for rownum, row in enumerate(axes):
        n, pi = pairs[rownum // 2]
        exp, title = (("inhib", "Inhibition"), ("mixed", "Mixed"))[rownum % 2]
        for col, (ax, (bg, bgname)) in enumerate(zip(row, BG)):
            if rownum < 2:
                box = ax.get_position()
                ax.set_position([box.x0, box.y0 + 0.040, box.width, box.height])
            ax.set(xlim=(-0.022, 1.022), ylim=(-0.033, 1.034))
            ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
            ax.set_yticks(ticks, [f"{v:g}" for v in ticks])
            ax.tick_params(axis="x", bottom=rownum % 2 == 1, labelbottom=rownum % 2 == 1, pad=2)
            ax.tick_params(axis="y", left=col == 0, pad=3)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#dce3e6", lw=0.5)
            if rownum == 0:
                ax.set_title(bgname, pad=7, fontsize=8.8, fontweight="medium")
            if col == 2:
                ax.text(
                    1.086,
                    0.5,
                    title,
                    rotation=-90,
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                    fontsize=9.3,
                )
            for h, m in enumerate(mm):
                vals = np.array([data[(exp, bg, n, pi, k)][m] for k in KAPPA])
                c, ls, mk, w = STYLE[m]
                # Stagger markers along the original unsmoothed 0.05 grid.
                z = 3 if m == Q else (4 if m in JOINT else 2)
                ax.plot(KAPPA, vals, ls=ls, color=c, lw=w * 0.91, zorder=z, solid_capstyle="round")
                phase = h
                step = 6
                idx = np.arange(phase, len(KAPPA), step)
                ax.plot(
                    KAPPA[idx],
                    vals[idx],
                    ls="none",
                    color=c,
                    marker=mk,
                    ms=3.0,
                    mfc=c if m == Q else "white",
                    mec=c,
                    mew=0.8,
                    zorder=5,
                    clip_on=False,
                )
    for i, (n, pi) in enumerate(pairs):
        fig.text(
            0.518,
            axes[i * 2, 0].get_position().y1 + (0.053 if i == 0 else 0.023),
            rf"$\lambda_n={n}$,   $\pi_0={pi:.2f}$",
            ha="center",
            va="center",
            fontsize=9.1,
        )
    fig.text(0.015, 0.54, "Rejection probability", rotation=90, va="center", ha="center", fontsize=9.45)
    fig.text(0.52, 0.085, r"Inhibition strength $\kappa$", va="center", ha="center", fontsize=9.45)
    legend(fig, 0.002)
    save(
        fig, out / "sweeps.pdf", "Inhibition and mixed patterns at two intensity and abundance settings"
    )


def null_error(data, out):
    rows = ABUNDANCE
    fig, axes = plt.subplots(3, 3, figsize=(6.86, 5.97), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.104, right=0.941, top=0.943, bottom=0.19, wspace=0.132, hspace=0.175)
    for i, row in enumerate(rows):
        for j, (ax, (bg, name)) in enumerate(zip(axes[i], BG)):
            if not i:
                ax.set_title(name, pad=6, fontsize=8.6)
            if j == 2:
                txt = rf"$\pi_0={row:.2f}$"
                ax.text(
                    1.098,
                    0.5,
                    txt,
                    transform=ax.transAxes,
                    rotation=-90,
                    ha="center",
                    va="center",
                    fontsize=8.75,
                )
            ax.tick_params(left=j == 0, bottom=i == 2, pad=3)
            ax.grid(axis="y", color="#dce3e6", lw=0.53)
            ax.set_axisbelow(True)
            ax.set(
                xlim=(0.86, 5.14),
                ylim=(0, 0.10),
                xticks=[1, 2, 3, 4, 5],
                yticks=[0, 0.02, 0.04, 0.06, 0.08, 0.10],
            )
            # Equal-tailed pointwise reference limits for independent images
            # under exact size 0.05: qbinom(c(.025,.975), 3000, .05).
            ax.axhspan(
                127 / 3000, 174 / 3000, facecolor="#dbe2e8", alpha=0.76, edgecolor="none", zorder=0
            )
            ax.axhline(0.05, color="#50606d", lw=0.86, ls=(0, (4, 3)), zorder=1)
            x = np.arange(1, 6)
            for z, m in enumerate(ALL):
                y = [data[("null", bg, n, row)][m] for n in NVAL]
                c, ls, mk, w = STYLE[m]
                ax.plot(
                    x,
                    y,
                    ls=ls,
                    color=c,
                    lw=w * 0.78,
                    marker=mk,
                    markersize=3.25,
                    mfc=c if m == Q else "white",
                    mec=c,
                    mew=0.75,
                    zorder=2 if z >= 3 else 3 + z,
                )
    legend(fig, 0.001, True)
    fig.text(0.017, 0.57, "Type I error", rotation=90, va="center", ha="center", fontsize=9.3)
    fig.text(
        0.515,
        0.116,
        r"Expected cell count before deletion ($\lambda_n$ in thousands)",
        va="center",
        ha="center",
        fontsize=9.15,
    )
    save(fig, out / "null.pdf", "Empirical type I error rates under random labeling")


def clustering(data, out):
    """Figure 4 shows two kernel configurations at each of 1% and 5%."""
    rows = [(sig, k, pi) for sig, k in ((0.03, 50), (0.105, 25)) for pi in (0.01, 0.05)]
    fname = out / "cluster.pdf"
    title = "Clustering power under 60 settings"
    # Each group consists of the same two method panels, with matching y scales.
    n_rows = len(rows)
    width = 6.50
    panel_h = 0.935
    top_gap, bottom_gap, dy, block = 0.55, 0.94, 0.128, 0.177
    height = (
        top_gap
        + bottom_gap
        + n_rows * panel_h
        + (n_rows - 1) * dy
        + (len({(s, k) for s, k, p in rows}) - 1) * block
    )
    fig = plt.figure(figsize=(width, height))
    left, right = 0.69, width - 0.371
    gap, between = 0.078, 0.169
    pw = (right - left - 3 * gap - 2 * between) / 6
    gw = 2 * pw + gap
    x = np.array(NVAL) / 1000
    seen = set()
    depth = top_gap
    for index, (sig, k, pi) in enumerate(rows):
        if index and rows[index - 1][:2] != (sig, k):
            sep = height - depth + dy / 2 - block / 2
            fig.add_artist(
                Line2D(
                    [0.154 / width, 1 - 0.024 / width],
                    [sep / height] * 2,
                    transform=fig.transFigure,
                    color="#91a6b7",
                    lw=0.56,
                )
            )
            depth += block
        if not index or rows[index - 1][:2] != (sig, k):
            count = sum((ss, kk) == (sig, k) for ss, kk, pp in rows)
            label = rf"$\sigma={sig},\ k={k}$"
            fig.text(
                0.261 / width,
                1 - (depth + (count * panel_h + (count - 1) * dy) / 2) / height,
                label,
                fontsize=8.35,
                rotation=90,
                ha="center",
                va="center",
            )
        fig.text(
            1 - 0.172 / width,
            1 - (depth + panel_h / 2) / height,
            f"{pi * 100:g}%",
            fontsize=8.7,
            ha="center",
            va="center",
        )
        for j, (bg, name) in enumerate(BG):
            x0 = left + j * (gw + between)
            if not index:
                fig.text(
                    (x0 + gw / 2) / width,
                    1 - 0.125 / height,
                    name,
                    ha="center",
                    va="center",
                    fontsize=8.65,
                    fontweight="medium",
                )
            for a, methods in enumerate((JOINT, GRIDS)):
                ax = fig.add_axes(
                    [
                        (x0 + a * (pw + gap)) / width,
                        1 - (depth + panel_h) / height,
                        pw / width,
                        panel_h / height,
                    ]
                )
                if not index:
                    ax.set_title(["Multiscale", "Single radius"][a], fontsize=7.9, pad=5.5)
                ax.set(
                    ylim=(-0.058, 1.058),
                    xlim=(0.74, 5.26),
                    xticks=x,
                    yticks=[0, 0.25, 0.5, 0.75, 1],
                    yticklabels=["0", "0.25", "0.50", "0.75", "1"],
                )
                ax.tick_params(axis="y", labelleft=(j == a == 0), left=False, pad=3, labelsize=7.4)
                ax.tick_params(
                    axis="x", labelbottom=(index == n_rows - 1), bottom=False, pad=2.7, labelsize=7.85
                )
                ax.spines[:].set_visible(False)
                ax.set_axisbelow(True)
                ax.set_facecolor("#f4f8fb" if not a else "#faf8f6")
                ax.grid(axis="y", color="#c8d4dd", lw=0.52)
                ax.grid(axis="x", color="#e4e9ec", lw=0.48)
                for z, m in enumerate(methods):
                    keys = [("clustered", bg, n, pi, sig, k) for n in NVAL]
                    y = np.array([data[key][m] for key in keys])
                    c, ls, mk, w = STYLE[m]
                    (line,) = ax.plot(x, y, ls=ls, color=c, lw=w * 0.73, zorder=3 + z)
                    for ii, (xx, yy) in enumerate(line.get_xydata()):
                        key = keys[ii]
                        assert xx == key[2] / 1000 and yy == data[key][m] and (key, m) not in seen
                        seen.add((key, m))
                    idx = ([1, 4], [0, 3], [2])[z]
                    ax.plot(
                        x[idx],
                        y[idx],
                        ls="none",
                        marker=mk,
                        ms=3.63,
                        color=c,
                        mfc=c if m == Q else "white",
                        mec=c,
                        mew=0.8,
                        zorder=10,
                    )
        depth += panel_h + dy
    assert abs(height - depth + dy - bottom_gap) < 1e-4
    assert len(seen) == len(rows) * 3 * 5 * 6
    fig.text(
        0.107 / width,
        0.5 + (bottom_gap - top_gap) / (2 * height),
        "Power",
        rotation=90,
        fontsize=9.1,
        ha="center",
        va="center",
    )
    fig.text(1 - 0.172 / width, 1 - 0.362 / height, r"$\pi_0$", ha="center", va="center", fontsize=9.6)
    fig.text(
        0.5 + 0.116 / width,
        0.585 / height,
        r"Expected cell count before deletion ($\lambda_n$ in thousands)",
        va="center",
        ha="center",
        fontsize=9.05,
    )
    legend(fig, 0.005, True)
    save(fig, fname, title)
    assert len(seen) == 360


def plot(results, out):
    data = read(results)
    with mpl.rc_context(PLOT_STYLE):
        null_error(data, out)
        clustering(data, out)
        curves(data, out)
