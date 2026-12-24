# Compute effect size (Cohen's d / Hedges g)

Calculates a standardized mean difference and a pointwise interval for
the population effect. For independent groups with common variance, and
for one-sample or paired differences, the interval inverts a non-central
t distribution under normality. Repeated trials from the same person
should first be aggregated for participant-level inference.

## Usage

``` r
effectSize(
  x,
  condition1 = NULL,
  condition2 = NULL,
  pooled = TRUE,
  correction = c("none", "hedges"),
  conf_level = 0.95,
  paired = FALSE
)
```

## Arguments

- x:

  An epoched PhysioExperiment object (4D data).

- condition1:

  Indices or logical mask for first condition epochs.

- condition2:

  Indices or logical mask for second condition epochs. If NULL, computes
  d against zero. The two selections must be disjoint.

- pooled:

  If TRUE, use the pooled SD for independent groups. FALSE uses the
  control (second group) SD and the approximate generalized pivotal
  interval for Glass's delta from
  [`cohensD()`](https://rdrr.io/pkg/PhysioExperiment/man/cohensD.html).

- correction:

  `"none"` for Cohen's d (default), or `"hedges"` for the exact
  gamma-ratio correction to the point estimate. The target of the
  interval is unchanged. The correction requires more than one residual
  degree of freedom.

- conf_level:

  Confidence level for the interval (default 0.95).

- paired:

  If TRUE, match epochs in selection order, discard incomplete pairs
  pointwise and standardize by the SD of the within-pair differences.

## Value

A list containing:

- d:

  Matrix of standardized mean differences (time x channel), missing if
  there are too few observations or the denominator is zero.

- ci_lower, ci_upper:

  Confidence limits for the population effect.

- correction:

  The bias correction applied to the point estimate.

- paired:

  Whether the effect was calculated from paired differences.

## References

Cumming, G. (2014). The New Statistics. Psychol Sci 25(1):7-29. Hedges,
L.V. (1981). J Educ Stat 6(2):107-128.

## See also

[`tTestEpochs()`](https://x-biosignal.github.io/PhysioAnalysis/reference/tTestEpochs.md)
for significance testing,
[`bootstrapCI()`](https://x-biosignal.github.io/PhysioAnalysis/reference/bootstrapCI.md)
for bootstrap confidence intervals,
[`rankBiserial()`](https://x-biosignal.github.io/PhysioAnalysis/reference/rankBiserial.md)
and
[`cliffsDelta()`](https://x-biosignal.github.io/PhysioAnalysis/reference/cliffsDelta.md)
for rank-based effect sizes.

## Examples

``` r
# Create example epoched data
set.seed(123)
epochs <- array(rnorm(100 * 4 * 20 * 1), dim = c(100, 4, 20, 1))
pe <- PhysioExperiment(
  assays = list(epoched = epochs),
  samplingRate = 100
)
# Effect size for one-sample
result <- effectSize(pe, condition1 = 1:10)
# Hedges g between conditions
result2 <- effectSize(pe, condition1 = 1:10, condition2 = 11:20,
                      correction = "hedges")
```
