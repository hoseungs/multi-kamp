"""Reproduce Section 4.2 summaries and Tables S1 and S2 from saved rejection counts."""

import argparse
import csv
from collections import defaultdict
from contextlib import redirect_stdout
from math import sqrt
from pathlib import Path


def section4(results):
    def read_rows(file):
        with (results / file).open(encoding="utf-8-sig") as stream:
            yield from csv.DictReader(stream)

    def rejection_rate(row):
        return 100 * int(row["n_reject"]) / int(row["n_total"])

    def method(row):
        return row["method"] if row["radius"] == "NA" else f"KAMP {float(row['radius']):.2f}"

    methods = ["Multi-KAMP", "KAMP-minP w/ Bonferroni", "CCT", "KAMP 0.05", "KAMP 0.15", "KAMP 0.25"]

    def print_row(title, values):
        print(title.ljust(28), " ".join(f"{v:>8}" for v in values))

    print(
        "Empirical type I error rates (%) averaged over 15 equally weighted settings per target proportion"
    )
    print_row("Nominal target proportion", ["Multi", "Bonf.", "CCT", "r=.05", "r=.15", "r=.25"])
    null = defaultdict(dict)
    for row in read_rows("type1error_summary.csv"):
        assert int(row["n_total"]) == 3000
        null[float(row["abundance"]), method(row)][row["type"], int(row["lambda_n"])] = rejection_rate(
            row
        )
    for prop in (0.01, 0.05, 0.1):
        rates = [list(null[prop, m].values()) for m in methods]
        assert all(len(v) == 15 for v in rates)
        print_row(f"{prop:.2f}", [f"{sum(v) / 15:.2f}" for v in rates])

    print("\nLowest estimated mixed-pattern power (%) across 21 inhibition strengths for each method")
    print_row("Background, lambda_n, pi_0", ["Multi", "Bonf.", "CCT", "r=.05", "r=.15", "r=.25"])
    mixed = defaultdict(dict)
    for row in read_rows("power_summary.csv"):
        if row["experiment"] != "mixed":
            continue
        assert int(row["n_total"]) == 1000
        key = (row["type"], int(row["lambda_n"]), float(row["abundance"]))
        mixed[key, method(row)][float(row["kappa"])] = rejection_rate(row)
    for bg in ("hom", "inhomx2", "inhomholes"):
        for n, prop in ((2000, 0.1), (5000, 0.05)):
            curves = [mixed[(bg, n, prop), m] for m in methods]
            assert all(set(v) == {i / 20 for i in range(21)} for v in curves)
            minima = [min(v.values()) for v in curves]
            print_row(f"{bg}, {n}, {prop:.2f}", [f"{v:.1f}" for v in minima])

    if (results / "target_counts.csv").exists():
        print("\nNull scenarios with lambda_n=1000 and nominal target proportion 1%")
        for row in read_rows("target_counts.csv"):
            if (
                row["experiment"] == "null"
                and int(row["lambda_n"]) == 1000
                and float(row["abundance"]) == 0.01
            ):
                rate = null[0.01, "Multi-KAMP"][row["type"], 1000]
                print(
                    f"{row['type']:12}  median targets {row['target_median']:>2}    type I error rate {rate:.2f}%"
                )

    print("\nClustering power at intensity 2000 on the homogeneous background (%)")
    print_row("Target proportion, sigma, k", ["Multi", "Bonf.", "CCT", "r=.05", "r=.15", "r=.25"])
    clusters = defaultdict(dict)
    for row in read_rows("power_summary.csv"):
        if row["experiment"] != "clustered":
            continue
        assert int(row["n_total"]) == 1000
        key = (
            float(row["sd"]),
            int(row["k"]),
            float(row["abundance"]),
            row["type"],
            int(row["lambda_n"]),
        )
        clusters[key][method(row)] = rejection_rate(row)
    assert len(clusters) == 135 and all(set(methods).issubset(c) for c in clusters.values())
    figure, extra10, extra18 = [], [], []
    for key, rates in sorted(clusters.items()):
        sd, k, pi, bg, n = key
        if (sd, k) == (0.18, 25):
            extra18.append(rates)
        elif pi == 0.10:
            extra10.append(rates)
        else:
            figure.append(rates)
            if n == 2000 and bg == "hom":
                print_row(f"{pi:.2f}, {sd:g}, {k}", [f"{rates[m]:.1f}" for m in methods])
    assert [len(v) for v in (figure, extra10, extra18)] == [60, 30, 45]
    print("\nMean clustering power (%) with equal weight for each setting")
    print_row("Conditions", ["Multi", "Bonf.", "CCT", "r=.05", "r=.15", "r=.25"])
    for name, subset in [
        ("Figure 4 (60)", figure),
        ("Additional 10% (30)", extra10),
        ("Additional sd=0.18 (45)", extra18),
    ]:
        print_row(name, [f"{sum(r[m] for r in subset) / len(subset):.1f}" for m in methods])

    # A setting is a combination of background, intensity, abundance
    # and kernel configuration. Each estimate uses all 1000 images.
    # Compare estimated powers within settings, never p-values within images.
    print("\nSingle-radius comparisons in Figure 4")
    singles = methods[3:]
    for sd, k in [(0.03, 50), (0.105, 25)]:
        subset = [
            v for (a, b, p, _, _), v in clusters.items() if (a, b) == (sd, k) and p in (0.01, 0.05)
        ]
        assert len(subset) == 30
        wins = [sum(all(v[m] > v[j] for j in singles if j != m) for v in subset) for m in singles]

        print(f"sigma={sd}, k={k}, highest estimated power at each radius:", dict(zip(singles, wins)))
    best = [max(v[m] for m in singles) for v in figure]
    multi = [v[methods[0]] for v in figure]
    if all("KAMP 0.10" in v and "KAMP 0.20" in v for v in figure):
        best5 = [max(v[m] for m in singles + ["KAMP 0.10", "KAMP 0.20"]) for v in figure]
        print(
            f"Average of the 60 setting-specific maxima over all five radii (%): {sum(best5) / len(best5):.4f}"
        )
    print(
        f"Average of the 60 setting-specific maxima over the three displayed radii (%): {sum(best) / len(best):.4f}"
    )
    print(f"Average for Multi-KAMP (%): {sum(multi) / len(multi):.4f}")
    print(
        "Mean absolute difference (percentage points):",
        round(sum(abs(a - b) for a, b in zip(best, multi)) / len(best), 4),
    )
    for prop in (0.01, 0.05):
        subset = [
            v
            for (a, b, p, _, _), v in clusters.items()
            if (a, b) in [(0.03, 50), (0.105, 25)] and p == prop
        ]
        print_row(
            f"Figure 4, pi_0={prop:.2f}",
            [f"{sum(v[m] for v in subset) / len(subset):.1f}" for m in methods],
        )

    print("\nMixed patterns: difference between Multi-KAMP and the next highest minimum")
    print("Each test is minimized separately over the same 21 values of kappa.")
    gaps = []
    for key in sorted({key for key, _ in mixed}):
        mins = {m: min(mixed[key, m].values()) for m in methods}
        other = max(methods[1:], key=mins.get)
        gaps.append(mins[methods[0]] - mins[other])
        print(
            f"{key}: {mins[methods[0]]:.1f} minus {mins[other]:.1f} ({other}) = {gaps[-1]:.1f} percentage points"
        )
    print(f"Range: {min(gaps):.1f} to {max(gaps):.1f} percentage points")

    print("\nFigure 5, inhibition alone and selected mixed patterns on the homogeneous background")
    print_row("Pattern, kappa", ["Multi", "Bonf.", "CCT", "r=.05", "r=.15", "r=.25"])
    inhib = defaultdict(dict)
    for row in read_rows("power_summary.csv"):
        if row["experiment"] == "inhib" and float(row["kappa"]) == 0.70:
            key = (row["type"], int(row["lambda_n"]), float(row["abundance"]))
            inhib[key][method(row)] = rejection_rate(row)
    assert len(inhib) == 6

    example = ("hom", 2000, 0.10)
    print_row("Inhibition, 0.70", [f"{inhib[example][m]:.1f}" for m in methods])
    for kappa in (0, 0.70, 0.85, 0.90, 1):
        print_row(f"Mixed, {kappa:.2f}", [f"{mixed[example, m][kappa]:.1f}" for m in methods])

    if (results / "target_counts.csv").exists():
        print("\nImages with fewer than two targets at nominal 1% in Figures 3 and 4")
        for exp in ("null", "clustered"):
            rows = [
                r
                for r in read_rows("target_counts.csv")
                if r["experiment"] == exp
                and float(r["abundance"]) == 0.01
                and (exp == "null" or float(r["sd"]) in (0.03, 0.105))
            ]
            counts = (sum(int(r["n_untestable"]) for r in rows), sum(int(r["n_sim"]) for r in rows))

            print(exp, *counts)


def tables(results, out):
    """Compute paired rejection rates and conditional Monte Carlo standard errors."""
    groups = defaultdict(list)
    with (results / "paired.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            groups[row["setting"]].append(row)
    cases = [
        ("Null", "Random", "0"),
        ("Inhibition70", "Inhibition", "0.70"),
        ("Inhibition90", "Inhibition", "0.90"),
        ("Mixed70", "Mixed", "0.70"),
        ("Mixed90", "Mixed", "0.90"),
    ]
    J, L = 5, 1000
    s1 = [["Labeling", "kappa", "KAMP_0.05", "KAMP_0.15", "KAMP_0.25", "Bonferroni", "CCT"]]
    s2 = [["Labeling", "kappa", "Q_chisq", "Q_perm", "M_perm", "Difference_pp", "SE_pp"]]
    for key, label, kappa in cases:
        rows = groups[key]
        assert len(rows) == J and len({r["pattern"] for r in rows}) == J

        def percent(method, rows=rows):
            return f"{100 * sum(int(row[method]) for row in rows) / (J * L):.2f}"

        s1.append([label, kappa] + [percent(m) for m in ("K05", "K15", "K25", "Bonferroni", "Cauchy")])
        # In each configuration the paired difference takes values -1, 0 or 1.
        total, variance = 0, 0
        for row in rows:
            plus, minus = int(row["only_Q_perm"]), int(row["only_max_perm"])
            d = plus - minus
            assert d == int(row["Q_perm"]) - int(row["max_perm"])
            total += d
            variance += (plus + minus - d * d / L) / (L - 1)
        delta = 100 * total / (J * L)
        se = 100 / J * sqrt(variance / L)
        s2.append(
            [
                label,
                kappa,
                percent("Q_chisq"),
                percent("Q_perm"),
                percent("max_perm"),
                f"{delta:.2f}",
                f"{se:.2f}",
            ]
        )
    for name, values in (("Table_S1.csv", s1), ("Table_S2.csv", s2)):
        with (out / name).open("w", newline="", encoding="utf-8") as stream:
            csv.writer(stream, lineterminator="\n").writerows(values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).resolve().parents[1] / "results")
    parser.add_argument("--out", type=Path, help="Output directory, defaults to output/")
    args = parser.parse_args()
    out = args.out or Path(__file__).resolve().parents[2] / "output"
    out.mkdir(parents=True, exist_ok=True)
    with (out / "section4.txt").open("w", encoding="utf-8") as stream, redirect_stdout(stream):
        section4(args.results)
    tables(args.results, out)
    print(f"Wrote section4.txt, Table_S1.csv and Table_S2.csv in {out}")
