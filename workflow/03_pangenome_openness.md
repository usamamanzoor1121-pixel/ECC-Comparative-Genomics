# Stage 3 - pan-genome openness

## Purpose

Establish whether the gene pool of this collection is exhausted at 148
genomes, and quantify how fast it is still growing.

## Inputs

| Input | Source |
|---|---|
| `gene_presence_absence.Rtab` - the 23,657 x 148 family presence matrix | stage 2 |

## Software

| Tool | Version | Role |
|---|---|---|
| Python | 3.14.7 | rarefaction and curve fitting |
| numpy | 2.5.3 | resampling |
| scipy | 1.18.1 | non-linear least squares |
| statsmodels | 0.15.0 | log-log regression |

## Parameters

| Parameter | Value |
|---|---|
| sample sizes | every n from 1 to 148 |
| permutations per sample size | 500 |
| sampling | without replacement |
| seed | 42 |
| Heaps' law model | pan(n) = kappa * n^gamma |
| new-gene model | new(n) = A * n^(-alpha) |

Three fits are computed so that the method dependence is visible rather than
hidden: non-linear least squares on the per-permutation observations, ordinary
least squares on the log-log transform, and non-linear least squares on the
per-sample-size means.

## Commands

```bash
python scripts/genomics/03_pangenome_openness.py
```

## Outputs

| Output | Contents |
|---|---|
| `results/pan_genome/heaps_law.json` | all three fits with intervals, goodness of fit, the small-n sensitivity analysis and the new-gene decay |
| `data/processed/pangenome_rarefaction.csv` | the rarefaction curve itself |

## Quality control

| Quantity | Value |
|---|---|
| Heaps' exponent gamma | 0.386 (bootstrap 95% CI 0.384-0.388) |
| gamma, fitted on the log-log scale | 0.370 |
| new-gene decay exponent alpha | 0.540 (95% CI 0.533-0.547) |
| mean new families contributed by the 148th genome | 60 |

Goodness of fit, residual structure and a sensitivity analysis excluding the
small-n region - where the power law is known to behave badly - are all
recorded in the output.

## Interpretation

Gene-family accumulation does not saturate at 148 genomes, and the new-gene
curve agrees: alpha below 1 implies the cumulative count diverges. Both say
the same thing from different directions, which is the point of computing
both.

Two caveats travel with gamma and should travel with any quotation of it.

The confidence interval is **narrow because it measures the wrong thing**. It
reflects uncertainty from the order in which these 148 genomes are added, not
uncertainty about which genomes were sampled. A different 148 genomes would
give a different gamma, and that variation is not in the interval.

Gamma is **method-dependent**: 0.386 on the per-permutation observations and
0.370 on the log-log transform. Both are reported; neither is the true value.
Comparisons with published gamma values are therefore only meaningful when the
fitting method matches, which in the literature it often does not.
