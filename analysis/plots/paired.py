"""Fixed locations in Figure 1 and Tables S1–S2. Reuse one permutation bank per configuration."""

import argparse
import csv
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import chi2, norm

N, M, D, B, L = 2000, 200, 5, 9999, 1000

SEED = 123625
CASES = [
    ("Null", 0, 0),
    ("Inhibition70", 0, 0.70),
    ("Inhibition90", 0, 0.90),
    ("Mixed70", 0.95, 0.70),
    ("Mixed90", 0.95, 0.90),
]
NAMES = ["Q_chisq", "Q_perm", "max_perm", "Bonferroni", "Cauchy", "K05", "K10", "K15", "K20", "K25"]
RADII = np.arange(1, 11) / 40
# Zero-based indices. Keep the maximum radius equal to 0.25.
GRID = [1, 3, 5, 7, 9]


def geometry(x):
    """Summaries for the unscaled pair counts T in a unit square."""
    n = len(x)
    dx = np.abs(x[:, None, 0] - x[None, :, 0])
    dy = np.abs(x[:, None, 1] - x[None, :, 1])
    rings = np.searchsorted(RADII, np.sqrt(dx * dx + dy * dy)).astype(np.uint8)
    np.fill_diagonal(rings, len(RADII))
    w = 1.0 / ((1 - dx) * (1 - dy))
    w[rings == len(RADII)] = 0
    degrees = np.column_stack([(w * (rings == i)).sum(axis=1) for i in range(len(RADII))]).cumsum(axis=1)
    sums = degrees.sum(axis=0)
    same = np.bincount(rings.ravel(), (w * w).ravel(), minlength=len(RADII) + 1)[:-1].cumsum()
    m2 = np.minimum.outer(same, same) - np.outer(sums, sums) / (n * (n - 1))
    g = degrees - sums / n
    return (rings, w), (n, sums, m2, g.T @ g)


def moments(summary, m):
    n, s, m2, m3 = summary
    denom = n * (n - 1) * (n - 2) * (n - 3)
    a = 2 * m * (m - 1) * (n - m) * (n - m - 1) / denom
    b = 4 * m * (m - 1) * (m - 2) * (n - m) / denom
    mu = m * (m - 1) / (n * (n - 1)) * s
    cov = a * m2 + b * m3
    return mu, cov


def pair_counts(geometry_data, subsets):
    """Compute all nested T for each row of target indices in subsets."""
    rings, w = geometry_data
    size, m = subsets.shape
    i, j = np.triu_indices(m, 1)
    n_bins = len(RADII) + 1
    ans = np.empty((size, n_bins - 1))
    for start in range(0, size, 64):
        ids = subsets[start : start + 64]
        left, right = ids[:, i], ids[:, j]
        keys = rings[left, right] + np.arange(len(ids))[:, None] * n_bins
        vals = np.bincount(keys.ravel(), w[left, right].ravel(), minlength=len(ids) * n_bins)
        ans[start : start + len(ids)] = 2 * vals.reshape(len(ids), n_bins)[:, :-1].cumsum(axis=1)
    return ans


def sample(x, rng, eta, kappa, reps=L):
    if kappa == 0:
        return np.array([rng.choice(N, M, replace=False) for _ in range(reps)])
    nb = cKDTree(x).query_ball_tree(cKDTree(x), kappa / (2 * np.sqrt(M)))
    nb = [np.asarray(row) for row in nb]
    result = np.zeros((reps, M), dtype=int)
    for b in range(reps):
        if eta > 0:
            centers = rng.random((20, 2))
            h = np.exp(-cdist(x, centers, metric="sqeuclidean").min(axis=1) / 0.05**2)
            w = 1 - eta + eta * (h - h.min()) / np.ptp(h)
            order = (-np.log(rng.random(N)) / w).argsort()
        else:
            order = rng.permutation(N)
        allowed = np.ones(N, dtype=bool)
        j = 0
        for idx in order:
            if allowed[idx]:
                result[b, j] = idx
                allowed[nb[idx]] = False
                j += 1
                if j == M:
                    break
        if j != M:
            raise RuntimeError("Could not label the requested number of cells")
    return result


def scores(geo, ids, mu, cov):
    diff = pair_counts(geo, ids)[:, GRID] - mu
    z = diff / np.sqrt(cov.diagonal())
    whitened = np.linalg.solve(np.linalg.cholesky(cov), diff.T)
    return (whitened * whitened).sum(axis=0), np.max(abs(z), axis=1), z


def mc_p(reference, obs):
    return (1 + B - np.searchsorted(np.sort(reference), obs, side="left")) / (B + 1)


def decisions(q, mx, z, qref, mxref):
    rawp = 2 * norm.sf(abs(z))
    # Write the small-p tail as a cotangent for numerical stability.
    p = np.clip(rawp, 1e-300, 1 - np.finfo(float).eps)
    cauchy = np.mean(1 / np.tan(np.pi * p), axis=1) >= 1 / np.tan(0.05 * np.pi)
    return np.column_stack(
        (
            q >= chi2.isf(0.05, 5),
            mc_p(qref, q) <= 0.05,
            mc_p(mxref, mx) <= 0.05,
            rawp.min(axis=1) <= 0.05 / 5,
            cauchy,
            rawp <= 0.05,
        )
    ).astype(int)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    rows = []
    for design in range(D):
        x = rng.random((N, 2))
        geo, summary = geometry(x)
        mu, cov = moments(summary, M)
        mu, cov = mu[GRID], cov[np.ix_(GRID, GRID)]
        ref = np.array([rng.choice(N, M, replace=False) for _ in range(B)])
        q0, mx0, _ = scores(geo, ref, mu, cov)
        for name, eta, kappa in CASES:
            ids = sample(x, rng, eta, kappa)
            q, mx, z = scores(geo, ids, mu, cov)
            res = decisions(q, mx, z, q0, mx0)
            diff = res[:, 1] - res[:, 2]
            rows.append(
                [
                    design + 1,
                    name,
                    *res.sum(axis=0),
                    (diff == 1).sum(),
                    (diff == -1).sum(),
                    *z.mean(axis=0),
                ]
            )
            print(design + 1, name, res.sum(axis=0), np.round(z.mean(axis=0), 3), flush=True)
    with open((out / "paired.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(
            [
                "pattern",
                "setting",
                *NAMES,
                "only_Q_perm",
                "only_max_perm",
                "mean_Z05",
                "mean_Z10",
                "mean_Z15",
                "mean_Z20",
                "mean_Z25",
            ]
        )
        wr.writerows(rows)
    for name, _, _ in CASES:
        a = np.array([r[2:] for r in rows if r[1] == name])
        d = a[:, 10] - a[:, 11]
        # Conditional on the five configurations and their reference banks.
        se = sqrt(((a[:, 10] + a[:, 11] - d * d / L) / (L - 1)).sum() / (L * D * D))
        print(
            name,
            "power (%)",
            a[:, :10].mean(axis=0) * 100 / L,
            "z",
            a[:, 12:].mean(axis=0),
            "delta (%)",
            d.mean() * 100 / L,
            "conditional SE (%)",
            se * 100,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "output",
        help="Folder for paired.csv",
    )
    main(parser.parse_args().out)
