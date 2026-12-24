# Pointwise t-test across epochs

Performs t-tests at each time point and channel, comparing epochs
against a baseline or between two conditions. Each epoch is an
independent observation, or one member of an ordered pair. For
population inference, aggregate repeated trials within participant
first. Intervals are pointwise. With zero standard error the test uses
the limiting direction (and p = 1 for a tie), and returns missing
interval limits.

## Usage

``` r
tTestEpochs(
  x,
  condition1 = NULL,
  condition2 = NULL,
  mu = 0,
  paired = FALSE,
  alternative = c("two.sided", "less", "greater"),
  var.equal = FALSE,
  conf_level = 0.95
)
```

## Arguments

- x:

  An epoched PhysioExperiment object (4D data).

- condition1:

  Indices or logical vector for first condition epochs.

- condition2:

  Indices or logical vector for second condition epochs. If NULL,
  performs one-sample t-test against mu.

- mu:

  Null value for the mean or first minus second mean (default 0).

- paired:

  Logical; if TRUE, performs paired t-test.

- alternative:

  Alternative hypothesis: "two.sided", "less", or "greater".

- var.equal:

  Logical; if TRUE, assumes equal variances.

- conf_level:

  Confidence level for the pointwise mean or difference.

## Value

A list containing:

- t_values:

  Matrix of t-statistics (time x channel)

- p_values:

  Matrix of p-values (time x channel)

- df:

  Nominal degrees of freedom before exclusions, NA for Welch.

- n1, n2:

  Selected epoch counts before exclusions.

- n1_used, n2_used, df_used:

  Pointwise counts and degrees of freedom after excluding missing
  observations or incomplete pairs.

- estimate, std_error:

  Pointwise mean or mean difference and standard error.

- ci_lower, ci_upper:

  Pointwise t interval, one-sided for a one-sided test.

## References

Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical testing of
EEG- and MEG-data." *Journal of Neuroscience Methods*, 164(1), 177-190.
[doi:10.1016/j.jneumeth.2007.03.024](https://doi.org/10.1016/j.jneumeth.2007.03.024)

## See also

[`anovaEpochs()`](https://x-biosignal.github.io/PhysioAnalysis/reference/anovaEpochs.md)
for multi-group comparisons,
[`clusterPermutationTest()`](https://x-biosignal.github.io/PhysioAnalysis/reference/clusterPermutationTest.md)
for multiple comparison correction,
[`effectSize()`](https://x-biosignal.github.io/PhysioAnalysis/reference/effectSize.md)
for Cohen's d effect size,
[`correctPValues()`](https://x-biosignal.github.io/PhysioAnalysis/reference/correctPValues.md)
for p-value correction methods.

## Examples

``` r
# Create example epoched data
set.seed(123)
epochs <- array(rnorm(100 * 4 * 20 * 1), dim = c(100, 4, 20, 1))
pe <- PhysioExperiment(
  assays = list(epoched = epochs),
  samplingRate = 100
)
# One-sample t-test against zero
result <- tTestEpochs(pe)
# Two-sample t-test comparing conditions
result2 <- tTestEpochs(pe, condition1 = 1:10, condition2 = 11:20)
```
