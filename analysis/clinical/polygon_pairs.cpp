// Low-memory pair sums for Multi-KAMP on a polygon, passed through R's .C.
// The caller sorts points by x and passes a finite translation-weight raster.
// Each unordered pair is assigned once to its first closed disk. The cumulative
// sums then give the ordered-pair statistics at each radius.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace {
inline int pixel(double v, double origin, double step, int size) {
    // nearest.valid.pixel() in spatstat.geom uses fround on zero-based indices.
    const int k = static_cast<int>(std::nearbyint((v - origin) / step));
    return std::min(std::max(0, k), size - 1);
}
}

extern "C" void mk_survival_pairs(const double *x, const double *y,
                                    const int *target, const int *n_,
                                    const double *r, const int *p_,
                                    const double *weights, const int *dims,
                                    const double *geom,
                                    double *rows, double *squared,
                                    double *observed, double *counts,
                                    const double *grid, const int *ng_,
                                    double *all_grid, double *target_grid) {
    const int n = *n_, p = *p_;
    const int nr = dims[0], nc = dims[1];
    const double x0 = geom[0], y0 = geom[1], sx = geom[2], sy = geom[3];
    const auto wt = [&](double dx, double dy) {
        const int c = pixel(dx, x0, sx, nc), rr = pixel(dy, y0, sy, nr);
        return weights[rr + static_cast<std::size_t>(nr) * c];
    };
    std::vector<long double> square_sum(p, 0.0L), immune_sum(p, 0.0L);
    const int ng = *ng_;
    const double limit = r[p-1];
    const double invstep = 1.0 / grid[1];
    std::vector<long double> all_sum(ng, 0.0L), target_sum(ng, 0.0L);
    for (int i = 0; i < n; ++i) {
        for (int j = i+1; j < n; ++j) {
            const double dx = x[j] - x[i];
            if (dx > limit) break;
            const double dy = y[j] - y[i];
            if (std::abs(dy) > limit) continue;
            const double d = std::sqrt(dx*dx + dy*dy);
            if (d > limit) continue;
            int b = 0;
            while (d > r[b]) ++b;
            const double weight = (wt(dx,dy) + wt(-dx,-dy)) / 2.0;
            const std::size_t k = static_cast<std::size_t>(n) * b;
            rows[k+i] += weight;
            rows[k+j] += weight;
            square_sum[b] += weight*weight;
            if (target[i] && target[j]) immune_sum[b] += weight;
            counts[b] += 2.0;

            // Figure 6A uses the same translation weights. Match Kest's
            // histogram convention [r_i, r_{i+1}), closed at the final radius.
            int t = std::min(ng-1, 1+static_cast<int>(d*invstep));
            while (t > 0 && d < grid[t-1]) --t;
            while (t < ng-1 && d >= grid[t]) ++t;
            all_sum[t] += weight;
            if (target[i] && target[j]) target_sum[t] += weight;
        }
    }
    for (int t=0; t<ng; ++t) {
        all_grid[t] = static_cast<double>(2.0L*all_sum[t]);
        target_grid[t] = static_cast<double>(2.0L*target_sum[t]);
    }
    for (int b=0; b<p; ++b) {
        squared[b] = static_cast<double>(2.0L*square_sum[b]);
        observed[b] = static_cast<double>(2.0L*immune_sum[b]);
        if (b == 0) continue;
        const std::size_t k = static_cast<std::size_t>(n) * b;
        for (int i=0; i<n; ++i) rows[k+i] += rows[k-n+i];
        squared[b] += squared[b-1];
        observed[b] += observed[b-1];
        counts[b] += counts[b-1];
    }
}
