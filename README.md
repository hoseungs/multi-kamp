# A multiscale test for spatial organization in multiplexed tissue images

Sanghun Jung and Hoseung Song

Multi-KAMP tests whether target cells (objects) are randomly distributed among the observed cell locations. It combines deviations of Ripley’s K across radii using their joint covariance under random labeling.

## Find a result

| In the paper | Result | Files |
| --- | --- | --- |
| Figure 1 | Inhibition and mixed patterns | [Figure](figures/profiles.pdf) · [Profiles](analysis/results/paired.csv) |
| Figure 2 | Chi-square approximation | [Figure](figures/QQplot.pdf) · [Code](analysis/qq.R) |
| Figure 3 | Type I error | [Figure](figures/null.pdf) · [Rates](analysis/results/type1error_summary.csv) |
| Figures 4–5 | Power under clustering, inhibition and mixed patterns | [Figure 4](figures/cluster.pdf) · [Figure 5](figures/sweeps.pdf) · [Power](analysis/results/power_summary.csv) |
| Tables S1–S2 | Tests on the same labelings | [S1](analysis/results/Table_S1.csv) · [S2](analysis/results/Table_S2.csv) |
| Table S3 | Survival simulation | [S3](analysis/results/Table_S3.csv) · [Code](analysis/cox.R) |
| Figure 6 and Table S4 | Overall survival in ovarian cancer | [Figure](figures/survival.pdf) · [S4](analysis/results/Table_S4.csv) · [Code](analysis/hgsoc.R) |

## Try Multi-KAMP

From the repository root, install the two R packages once and run the example.

```sh
Rscript -e 'install.packages(c("spatstat.geom", "spatstat.random"), repos="https://cloud.r-project.org")'
Rscript analysis/example.R
```

The [example](analysis/example.R) computes the test statistic and both chi-square and permutation p-values for one image.

## Reproduce the figures and tables

Use Python 3 and R to rebuild the results from the saved files in [analysis/results](analysis/results).

```sh
python3 -m pip install -r analysis/requirements.txt
python3 analysis/reproduce.py
```

Outputs go to `output/`. See [analysis instructions](analysis/README.md) to rerun the simulations or refit the survival models.
