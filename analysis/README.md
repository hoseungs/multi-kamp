# Run the analyses

Run commands from the repository root. The [original figures](../figures) and [saved results](results) are separate from new runs in `output/`.

## Analyze one image

Use a `spatstat.geom` point pattern with marks `immune` and `background`. Specify radii in the coordinate units of the image. Set `B = 0` to use only the chi-square approximation.

```r
source("analysis/multi_kamp.R")
set.seed(123)
fit <- multi_kamp(pp, radii = c(.05, .10, .15, .20, .25), B = 999)
fit$Q
fit$p_perm
```

Run `Rscript analysis/check.R` to verify the mean and covariance against all 56 ways to label three of eight cells as targets.

## Rerun individual experiments

The simulations use R 4.5.0, Rcpp 1.0.14, scSpatialSIM 0.1.4, spatstat.geom 3.3-6, spatstat.random 3.3-3, spatstat.explore 3.3-4 and survival 3.8-3. Install the R packages and a C++ compiler for R. Python dependencies are in [requirements.txt](requirements.txt).

```r
install.packages(c("Rcpp", "scSpatialSIM", "spatstat.geom", "spatstat.random",
                   "spatstat.explore", "survival"))
```

| Analysis | Command |
| --- | --- |
| Fixed locations, Figure 1 and Tables S1–S2 | `python3 analysis/plots/paired.py` |
| Conditional Q–Q plots, Figure 2 | `Rscript --vanilla analysis/qq.R` |
| Spatial simulations, Figures 3–5 | `Rscript --vanilla analysis/spatial.R both 4` |
| Table S3 from saved simulated scores | `Rscript --vanilla analysis/cox.R refit 4` |
| Table S3 from new images with the original seeds | `Rscript --vanilla analysis/cox.R simulate 4` |
| Ovarian cancer, Figure 6 and Table S4 | `Rscript --vanilla analysis/hgsoc.R` |

Use either Table S3 command. After all analyses finish, run `python3 analysis/reproduce.py --fresh`. The spatial grid contains 522,000 images. The Cox simulation uses 1,000 cohorts of 100 patients. For a two-cohort check, run `Rscript analysis/cox.R simulate 1 2`.

## Data and reproducibility

- Figure 2 uses the [original plot](results/original_QQplot.png). [QQplot.tex](plots/QQplot.tex) preserves the paper's exact layout. The fresh run draws the quantiles directly. The panel with holes differs from the archived image even with the original R script and seed.
- The ovarian analysis downloads [ovarian.RDA](https://github.com/julia-wrobel/MI_tutorial/blob/15e91f0ecb8d5be1e5747c91aaac358dbfdd6cc0/Data/ovarian.RDA) from Julia Wrobel’s tutorial into a temporary directory. A local file can be supplied as the first argument. Only aggregate clinical estimates are included.
- In Figure 6A the largest absolute difference between archived and refitted p-values was below 0.000007. All decisions at the 5% level agreed. Figure 6B and Table S4 use the [refitted estimates](results/HGSOC_Cox_results.csv). Both survival analyses use isotropic `spatstat.explore::Lest` for SPOT.
