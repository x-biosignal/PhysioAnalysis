# Average the fourth dimension without dropping singleton time or channel axes.
.inference_epochs <- function(x) {
  z <- SummarizedExperiment::assay(x, defaultAssay(x))
  dims <- dim(z)
  if (length(dims) != 4L) {
    stop("Data must be 4D (epoched). Use epochData() first.", call. = FALSE)
  }
  if (dims[4L] > 1L) {
    z <- apply(z, 1:3, mean, na.rm = TRUE)
  } else {
    z <- z[, , , 1L, drop = FALSE]
  }
  dim(z) <- dims[1:3]
  if (any(is.infinite(z))) stop("Measurements must be finite or missing.", call. = FALSE)
  z
}

.epoch_indices <- function(idx, n) {
  if (is.null(idx)) return(seq_len(n))
  if (is.logical(idx)) {
    if (length(idx) != n || anyNA(idx)) {
      stop("A logical condition must have one non-missing entry per epoch.", call. = FALSE)
    }
    idx <- which(idx)
  }
  if (!is.numeric(idx) || !length(idx) || any(!is.finite(idx)) ||
      any(idx != trunc(idx)) || any(idx < 1 | idx > n) || anyDuplicated(idx)) {
    stop("Use unique, positive epoch indices within the data.", call. = FALSE)
  }
  as.integer(idx)
}

.epoch_conditions <- function(a, b, n, paired = FALSE) {
  a <- .epoch_indices(a, n)
  if (!is.null(b)) {
    b <- .epoch_indices(b, n)
    if (length(intersect(a, b))) {
      stop("The conditions must use disjoint epochs.", call. = FALSE)
    }
  }
  if (paired && (is.null(b) || length(a) != length(b))) {
    stop("Paired conditions require equal sample sizes in two groups.", call. = FALSE)
  }
  list(first = a, second = b)
}

#' Pointwise t-test across epochs
#'
#' Performs t-tests at each time point and channel, comparing epochs
#' against a baseline or between two conditions. Each epoch is an independent
#' observation, or one member of an ordered pair. For population inference,
#' aggregate repeated trials within participant first. Intervals are pointwise.
#' With zero standard error the test uses the limiting direction (and p = 1
#' for a tie), and returns missing interval limits.
#'
#' @param x An epoched PhysioExperiment object (4D data).
#' @param condition1 Indices or logical vector for first condition epochs.
#' @param condition2 Indices or logical vector for second condition epochs.
#'   If NULL, performs one-sample t-test against mu.
#' @param mu Null value for the mean or first minus second mean (default 0).
#' @param conf_level Confidence level for the pointwise mean or difference.
#' @param paired Logical; if TRUE, performs paired t-test.
#' @param alternative Alternative hypothesis: "two.sided", "less", or "greater".
#' @param var.equal Logical; if TRUE, assumes equal variances.
#' @return A list containing:
#'   \item{t_values}{Matrix of t-statistics (time x channel)}
#'   \item{p_values}{Matrix of p-values (time x channel)}
#'   \item{df}{Nominal degrees of freedom before exclusions, NA for Welch.}
#'   \item{n1, n2}{Selected epoch counts before exclusions.}
#'   \item{n1_used, n2_used, df_used}{Pointwise counts and degrees of freedom
#'     after excluding missing observations or incomplete pairs.}
#'   \item{estimate, std_error}{Pointwise mean or mean difference and standard error.}
#'   \item{ci_lower, ci_upper}{Pointwise t interval, one-sided for a one-sided test.}
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [anovaEpochs()] for multi-group comparisons,
#'   [clusterPermutationTest()] for multiple comparison correction,
#'   [effectSize()] for Cohen's d effect size, [correctPValues()] for
#'   p-value correction methods.
#' @export
#' @examples
#' # Create example epoched data
#' set.seed(123)
#' epochs <- array(rnorm(100 * 4 * 20 * 1), dim = c(100, 4, 20, 1))
#' pe <- PhysioExperiment(
#'   assays = list(epoched = epochs),
#'   samplingRate = 100
#' )
#' # One-sample t-test against zero
#' result <- tTestEpochs(pe)
#' # Two-sample t-test comparing conditions
#' result2 <- tTestEpochs(pe, condition1 = 1:10, condition2 = 11:20)
tTestEpochs <- function(x, condition1 = NULL, condition2 = NULL,
                        mu = 0, paired = FALSE,
                        alternative = c("two.sided", "less", "greater"),
                        var.equal = FALSE, conf_level = 0.95) {
  stopifnot(inherits(x, "PhysioExperiment"),
            is.numeric(conf_level), length(conf_level) == 1L,
            conf_level > 0, conf_level < 1,
            is.numeric(mu), length(mu) == 1L, is.finite(mu))
  alternative <- match.arg(alternative)
  data <- .inference_epochs(x)
  n_time <- dim(data)[1L]
  n_channels <- dim(data)[2L]
  idx <- .epoch_conditions(condition1, condition2, dim(data)[3L], paired)
  two <- !is.null(idx$second)
  n1 <- length(idx$first)
  n2 <- if (two) length(idx$second) else NA_integer_
  as_map <- function(z) matrix(z, n_time, n_channels)
  select <- function(i) matrix(data[, , i, drop = FALSE], ncol = length(i))
  moments <- function(z) {
    n <- rowSums(!is.na(z))
    m <- rowMeans(z, na.rm = TRUE)
    m[n == 0] <- NA_real_
    ss <- rowSums((z - m)^2, na.rm = TRUE)
    list(n = n, m = m, v = ss / ifelse(n >= 2, n - 1, NA_real_))
  }
  if (!two || paired) {
    # Subtract before excluding NAs so the unit of analysis is a complete pair.
    z <- select(idx$first)
    if (paired) z <- z - select(idx$second)
    a <- moments(z)
    n2_used <- if (paired) a$n else NA_integer_
    estimate <- a$m
    se <- sqrt(a$v / a$n)
    df <- n1 - 1
    df_used <- a$n - 1
    valid <- a$n >= 2
  } else {
    a <- moments(select(idx$first))
    b <- moments(select(idx$second))
    n2_used <- b$n
    estimate <- a$m - b$m
    valid <- a$n >= 2 & b$n >= 2
    if (var.equal) {
      df <- n1 + n2 - 2
      df_used <- a$n + b$n - 2
      pooled <- ((a$n - 1) * a$v + (b$n - 1) * b$v) / df_used
      se <- sqrt(pooled * (1 / a$n + 1 / b$n))
    } else {
      df <- NA_real_
      v1 <- a$v / a$n
      v2 <- b$v / b$n
      se <- sqrt(v1 + v2)
      df_used <- (v1 + v2)^2 / (v1^2 / (a$n - 1) + v2^2 / (b$n - 1))
    }
  }
  df_used[!valid | !is.finite(df_used)] <- NA_real_
  estimate[!valid] <- se[!valid] <- NA_real_
  t <- (estimate - mu) / se
  p <- lo <- hi <- rep(NA_real_, length(t))
  ok <- valid & is.finite(se) & se > 0 & !is.na(df_used)
  p[ok] <- switch(alternative,
    two.sided = 2 * stats::pt(-abs(t[ok]), df_used[ok]),
    less = stats::pt(t[ok], df_used[ok]),
    greater = stats::pt(t[ok], df_used[ok], lower.tail = FALSE))
  alpha <- (1 - conf_level) / if (alternative == "two.sided") 2 else 1
  margin <- stats::qt(alpha, df_used[ok], lower.tail = FALSE) * se[ok]
  lo[ok] <- if (alternative == "less") -Inf else estimate[ok] - margin
  hi[ok] <- if (alternative == "greater") Inf else estimate[ok] + margin

  zero <- valid & is.finite(se) & se == 0
  t[zero & estimate == mu] <- 0
  p[zero] <- switch(alternative,
    two.sided = as.numeric(estimate[zero] == mu),
    less = as.numeric(estimate[zero] >= mu),
    greater = as.numeric(estimate[zero] <= mu))

  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))
  list(t_values = as_map(t), p_values = as_map(p), df = df, n1 = n1, n2 = n2,
       times = times, alternative = alternative, paired = paired,
       estimate = as_map(estimate), std_error = as_map(se), conf_level = conf_level,
       ci_lower = as_map(lo), ci_upper = as_map(hi), df_used = as_map(df_used),
       n1_used = as_map(a$n), n2_used = as_map(n2_used))
}

#' ANOVA across conditions
#'
#' Performs one-way ANOVA at each time point and channel across multiple conditions.
#'
#' @param x An epoched PhysioExperiment object (4D data).
#' @param groups Factor or character vector indicating group membership for each epoch.
#'   Can also be a column name from epoch_info metadata.
#' @return A list containing:
#'   \item{f_values}{Matrix of F-statistics (time x channel)}
#'   \item{p_values}{Matrix of p-values (time x channel)}
#'   \item{df_between}{Between-group degrees of freedom}
#'   \item{df_within}{Nominal within-group degrees of freedom.}
#'   \item{df_within_used}{Pointwise within-group degrees of freedom after
#'     exclusions. Tests are missing if a group has no observations at that point.}
#'   \item{group_means}{Array of group means (time x channel x group)}
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [tTestEpochs()] for pairwise comparisons,
#'   [clusterPermutationTest()] for multiple comparison correction,
#'   [effectSize()] for Cohen's d effect size.
#' @export
#' @examples
#' # Create example epoched data with conditions
#' set.seed(123)
#' epochs <- array(rnorm(100 * 4 * 30 * 1), dim = c(100, 4, 30, 1))
#' pe <- PhysioExperiment(
#'   assays = list(epoched = epochs),
#'   samplingRate = 100,
#'   metadata = list(
#'     epoch_info = S4Vectors::DataFrame(
#'       condition = rep(c("A", "B", "C"), each = 10)
#'     )
#'   )
#' )
#' # ANOVA across conditions
#' result <- anovaEpochs(pe, groups = "condition")
anovaEpochs <- function(x, groups) {
  stopifnot(inherits(x, "PhysioExperiment"))

  data <- .inference_epochs(x)
  n_time <- dim(data)[1]
  n_channels <- dim(data)[2]
  n_epochs <- dim(data)[3]

  # Get groups
  if (is.character(groups) && length(groups) == 1) {
    # Try to get from epoch_info
    epoch_info <- S4Vectors::metadata(x)$epoch_info
    if (is.null(epoch_info) || !groups %in% names(epoch_info)) {
      stop(sprintf("Column '%s' not found in epoch_info", groups), call. = FALSE)
    }
    groups <- epoch_info[[groups]]
  }

  if (length(groups) != n_epochs) {
    stop(sprintf("Length of groups (%d) must match number of epochs (%d)",
                 length(groups), n_epochs), call. = FALSE)
  }

  if (anyNA(groups)) stop("Group labels must be non-missing.", call. = FALSE)
  groups <- droplevels(as.factor(groups))
  group_levels <- levels(groups)
  n_groups <- length(group_levels)

  if (n_groups < 2) {
    stop("At least 2 groups required for ANOVA", call. = FALSE)
  }

  # Initialize results
  f_values <- matrix(NA_real_, nrow = n_time, ncol = n_channels)
  p_values <- matrix(NA_real_, nrow = n_time, ncol = n_channels)
  group_means <- array(NA_real_, dim = c(n_time, n_channels, n_groups))

  df_between <- n_groups - 1
  df_within <- n_epochs - n_groups
  df_within_used <- matrix(NA_real_, n_time, n_channels)

  for (t_idx in seq_len(n_time)) {
    for (ch in seq_len(n_channels)) {
      vals <- data[t_idx, ch, ]

      # Compute group means
      for (g in seq_len(n_groups)) {
        group_vals <- vals[groups == group_levels[g]]
        group_means[t_idx, ch, g] <- mean(group_vals, na.rm = TRUE)
      }

      # Remove NA values
      valid_idx <- !is.na(vals)
      # Never change the set of groups in the omnibus comparison at a point.
      if (sum(valid_idx) <= n_groups || any(tabulate(as.integer(groups[valid_idx]),
                                                     nbins = n_groups) == 0L)) next
      df_within_used[t_idx, ch] <- sum(valid_idx) - n_groups

      vals_valid <- vals[valid_idx]
      groups_valid <- groups[valid_idx]

      # Compute ANOVA
      grand_mean <- mean(vals_valid)

      # Between-group sum of squares
      ss_between <- 0
      for (g in seq_len(n_groups)) {
        group_vals <- vals_valid[groups_valid == group_levels[g]]
        n_g <- length(group_vals)
        if (n_g > 0) {
          ss_between <- ss_between + n_g * (mean(group_vals) - grand_mean)^2
        }
      }

      # Within-group sum of squares
      ss_within <- 0
      for (g in seq_len(n_groups)) {
        group_vals <- vals_valid[groups_valid == group_levels[g]]
        if (length(group_vals) > 0) {
          ss_within <- ss_within + sum((group_vals - mean(group_vals))^2)
        }
      }

      # F-statistic
      df_b <- n_groups - 1
      df_w <- length(vals_valid) - n_groups

      if (df_w > 0 && ss_within > 0) {
        ms_between <- ss_between / df_b
        ms_within <- ss_within / df_w
        f_stat <- ms_between / ms_within
        f_values[t_idx, ch] <- f_stat
        p_values[t_idx, ch] <- stats::pf(f_stat, df_b, df_w, lower.tail = FALSE)
      }
    }
  }

  # Get time vector
  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))

  dimnames(group_means)[[3]] <- group_levels

  list(
    f_values = f_values,
    p_values = p_values,
    df_between = df_between,
    df_within = df_within,
    df_within_used = df_within_used,
    group_means = group_means,
    groups = group_levels,
    times = times
  )
}

#' Cluster-based permutation test
#'
#' Performs cluster-based permutation testing for multiple comparison correction.
#' Identifies clusters of significant effects and computes cluster-level p-values.
#' Two-sided clusters connect only points with the same sign. The largest
#' absolute cluster mass across both directions defines the reference statistic.
#' With B random draws and b values at least as extreme as the observation,
#' the Monte Carlo p-value is (b + 1) / (B + 1). The mask uses p < 0.05.
#' The unit of inference is the cluster. Its extent does not establish the
#' exact onset or location of the effect. Use independent exchangeable epochs
#' for label shuffling, or symmetric observations for one-sample sign flips.
#' Aggregate repeated trials within participants for population inference.
#'
#' @param x An epoched PhysioExperiment object (4D data).
#' @param condition1 Indices for first condition.
#' @param condition2 Indices for second condition. If NULL, tests against zero.
#' @param n_permutations Number of random draws (default: 1000).
#'   At least 20 draws are needed to obtain a p-value strictly below 0.05.
#' @param cluster_threshold Initial threshold for cluster formation (p-value).
#' @param tail Test type: 0 = two-tailed, 1 = right tail, -1 = left tail.
#' @param seed Random seed for reproducibility.
#' @param n_cores Number of cores for cluster mass. Default NULL runs
#'   sequentially. Random draws are generated in the calling process, so a
#'   fixed seed gives identical results across worker counts. TFCE runs serially.
#' @param method \code{"cluster"} (default) for cluster-mass inference, or
#'   \code{"tfce"} for Threshold-Free Cluster Enhancement ([tfce()]) with a
#'   per-point max-statistic FWER correction.
#' @param tfce_E,tfce_H Extent and height exponents for \code{method = "tfce"}
#'   (defaults: 0.5 and 2).
#' @param tfce_dh Threshold step for TFCE (\code{NULL} integrates exactly over
#'   the distinct statistic levels).
#' @param adjacency Optional channel-adjacency matrix for TFCE; \code{NULL} uses
#'   neighbouring-channel adjacency.
#' @return A list containing:
#'   \item{clusters}{List of identified clusters with their statistics}
#'   \item{cluster_p}{P-values for each cluster}
#'   \item{t_obs}{Observed t-values matrix}
#'   \item{cluster_mask}{Logical matrix indicating cluster membership}
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [tTestEpochs()] for pointwise t-tests, [correctPValues()] for
#'   traditional multiple comparison correction, [findSignificantWindows()]
#'   for identifying significant time windows.
#' @export
#' @examples
#' # Create example epoched data
#' set.seed(123)
#' epochs <- array(rnorm(50 * 4 * 20 * 1), dim = c(50, 4, 20, 1))
#' # Add effect to condition 2
#' epochs[20:30, 1:2, 11:20, 1] <- epochs[20:30, 1:2, 11:20, 1] + 1
#' pe <- PhysioExperiment(
#'   assays = list(epoched = epochs),
#'   samplingRate = 100
#' )
#' # Cluster permutation test
#' result <- clusterPermutationTest(pe, 1:10, 11:20, n_permutations = 100)
#'
#' # With parallel processing (faster for large datasets)
#' # result <- clusterPermutationTest(pe, 1:10, 11:20, n_cores = 4)
clusterPermutationTest <- function(x, condition1 = NULL, condition2 = NULL,
                                    n_permutations = 1000L,
                                    cluster_threshold = 0.05,
                                    tail = 0L, seed = NULL, n_cores = NULL,
                                    method = c("cluster", "tfce"),
                                    tfce_E = 0.5, tfce_H = 2, tfce_dh = NULL,
                                    adjacency = NULL) {
  stopifnot(inherits(x, "PhysioExperiment"))
  method <- match.arg(method)

  .permutation_count(n_permutations)
  if (!is.null(n_cores)) .permutation_count(n_cores, "n_cores")
  if (!is.numeric(tail) || length(tail) != 1L || !tail %in% c(-1, 0, 1)) {
    stop("'tail' must be -1, 0, or 1.", call. = FALSE)
  }
  if (method == "cluster" && (!is.numeric(cluster_threshold) ||
      length(cluster_threshold) != 1L || !is.finite(cluster_threshold) ||
      cluster_threshold <= 0 || cluster_threshold >= 1)) {
    stop("'cluster_threshold' must be between 0 and 1.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  data <- .inference_epochs(x)
  n_time <- dim(data)[1]
  n_channels <- dim(data)[2]
  idx <- .epoch_conditions(condition1, condition2, dim(data)[3L])
  condition1 <- idx$first
  condition2 <- idx$second

  two_sample <- !is.null(condition2)

  if (two_sample) {
    n1 <- length(condition1)
    n2 <- length(condition2)
    all_idx <- c(condition1, condition2)
    n_total <- n1 + n2
  } else {
    n1 <- length(condition1)
    n_total <- n1
  }

  if (n1 < 2L || (two_sample && n2 < 2L)) {
    stop("Select at least two epochs per condition.", call. = FALSE)
  }

  # Compute observed t-statistics
  t_obs <- .computeTMatrix(data, condition1, condition2, n_time, n_channels)

  # Threshold-Free Cluster Enhancement path (reuses the permutation machinery
  # below but replaces cluster mass with a per-point TFCE + max-statistic FWER).
  if (method == "tfce") {
    all_idx_tfce <- if (two_sample) c(condition1, condition2) else NULL
    return(.clusterPermTFCE(data, condition1, condition2, all_idx_tfce, n1,
                            n_total, n_time, n_channels, tail, n_permutations,
                            t_obs, tfce_E, tfce_H, tfce_dh, adjacency,
                            two_sample, x))
  }

  # Threshold for cluster formation
  if (two_sample) {
    df_init <- n1 + n2 - 2
  } else {
    df_init <- n1 - 1
  }

  # Use one-sided threshold for one-sided tests, two-sided for two-sided
  if (tail == 0) {
    # Two-sided: use alpha/2
    t_thresh <- stats::qt(1 - cluster_threshold / 2, df_init)
  } else {
    # One-sided: use alpha (more sensitive)
    t_thresh <- stats::qt(1 - cluster_threshold, df_init)
  }

  # Find clusters in observed data
  obs_clusters <- .findClusters(t_obs, t_thresh, tail)
  obs_cluster_stats <- sapply(obs_clusters, function(cl) sum(t_obs[cl]))

  if (length(obs_cluster_stats) == 0) {
    return(list(
      clusters = list(),
      cluster_p = numeric(0),
      t_obs = t_obs,
      cluster_mask = matrix(FALSE, nrow = n_time, ncol = n_channels),
      n_permutations = n_permutations
    ))
  }

  # Draw once on the caller. Workers consume the same sign vectors or
  # label permutations in the same order, independent of scheduling.
  draws <- if (two_sample) {
    lapply(seq_len(n_permutations), function(i) sample(all_idx))
  } else {
    lapply(seq_len(n_permutations), function(i) sample(c(-1, 1), n1, replace = TRUE))
  }
  if (!is.null(n_cores) && n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    max_cluster_stats <- parallel::parSapply(
      cl, draws, .permutation_mass, data = data, condition1 = condition1,
      two_sample = two_sample, t_thresh = t_thresh, tail = tail)
  } else {
    max_cluster_stats <- vapply(
      draws, .permutation_mass, numeric(1), data = data, condition1 = condition1,
      two_sample = two_sample, t_thresh = t_thresh, tail = tail)
  }

  cluster_p <- vapply(obs_cluster_stats, function(stat) {
    (1 + sum(max_cluster_stats >= abs(stat))) / (n_permutations + 1)
  }, numeric(1))

  # Create cluster mask
  cluster_mask <- matrix(FALSE, nrow = n_time, ncol = n_channels)
  for (i in seq_along(obs_clusters)) {
    if (cluster_p[i] < 0.05) {
      cluster_mask[obs_clusters[[i]]] <- TRUE
    }
  }

  # Get times
  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))

  list(
    clusters = obs_clusters,
    cluster_stats = obs_cluster_stats,
    cluster_p = cluster_p,
    t_obs = t_obs,
    cluster_mask = cluster_mask,
    n_permutations = n_permutations,
    times = times,
    permutation_distribution = max_cluster_stats
  )
}

.permutation_count <- function(n, name = "n_permutations") {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 ||
      n != floor(n) || n > .Machine$integer.max) {
    stop(sprintf("'%s' must be an integer >= 1.", name), call. = FALSE)
  }
}

.permutation_mass <- function(draw, data, condition1, two_sample, t_thresh, tail) {
  if (two_sample) {
    first <- seq_along(condition1)
    t_perm <- .computeTMatrix(data, draw[first], draw[-first], dim(data)[1], dim(data)[2])
  } else {
    signed <- sweep(data[, , condition1, drop = FALSE], 3L, draw, "*")
    t_perm <- .computeTMatrix(signed, seq_along(condition1), NULL, dim(data)[1], dim(data)[2])
  }
  clusters <- .findClusters(t_perm, t_thresh, tail)
  if (!length(clusters)) return(0)
  max(vapply(clusters, function(cl) abs(sum(t_perm[cl])), numeric(1)))
}

#' Compute t-statistic matrix
#' @noRd
.computeTMatrix <- function(data, cond1, cond2, n_time, n_channels) {
  t_matrix <- matrix(NA_real_, nrow = n_time, ncol = n_channels)

  data1 <- data[, , cond1, drop = FALSE]

  if (is.null(cond2)) {
    # One-sample t-test against zero
    for (t_idx in seq_len(n_time)) {
      for (ch in seq_len(n_channels)) {
        vals <- data1[t_idx, ch, ]
        vals <- vals[!is.na(vals)]
        if (length(vals) < 2) next

        m <- mean(vals)
        s <- stats::sd(vals)
        if (s > 0) {
          t_matrix[t_idx, ch] <- m / (s / sqrt(length(vals)))
        }
      }
    }
  } else {
    # Two-sample t-test
    data2 <- data[, , cond2, drop = FALSE]

    for (t_idx in seq_len(n_time)) {
      for (ch in seq_len(n_channels)) {
        vals1 <- data1[t_idx, ch, ]
        vals2 <- data2[t_idx, ch, ]
        vals1 <- vals1[!is.na(vals1)]
        vals2 <- vals2[!is.na(vals2)]

        if (length(vals1) < 2 || length(vals2) < 2) next

        m1 <- mean(vals1)
        m2 <- mean(vals2)
        s1 <- stats::sd(vals1)
        s2 <- stats::sd(vals2)
        n1 <- length(vals1)
        n2 <- length(vals2)

        se <- sqrt(s1^2 / n1 + s2^2 / n2)
        if (se > 0) {
          t_matrix[t_idx, ch] <- (m1 - m2) / se
        }
      }
    }
  }

  t_matrix
}

#' Find clusters of significant values
#' @noRd
.findClusters <- function(t_matrix, threshold, tail = 0) {
  n_time <- nrow(t_matrix)
  n_channels <- ncol(t_matrix)

  # Create significance mask
  if (tail == 0) {
    sig_mask <- abs(t_matrix) > threshold
  } else if (tail == 1) {
    sig_mask <- t_matrix > threshold
  } else {
    sig_mask <- t_matrix < -threshold
  }

  sig_mask[is.na(sig_mask)] <- FALSE

  if (!any(sig_mask)) {
    return(list())
  }

  # Find connected components (clusters)
  # Using simple 4-connectivity (time and channel neighbors)
  visited <- matrix(FALSE, nrow = n_time, ncol = n_channels)
  clusters <- list()

  for (t_idx in seq_len(n_time)) {
    for (ch in seq_len(n_channels)) {
      if (sig_mask[t_idx, ch] && !visited[t_idx, ch]) {
        # BFS to find cluster
        cluster <- matrix(FALSE, nrow = n_time, ncol = n_channels)
        queue <- list(c(t_idx, ch))

        while (length(queue) > 0) {
          pos <- queue[[1]]
          queue <- queue[-1]
          t_i <- pos[1]
          ch_i <- pos[2]

          if (t_i < 1 || t_i > n_time || ch_i < 1 || ch_i > n_channels) next
          if (visited[t_i, ch_i] || !sig_mask[t_i, ch_i]) next
          # Opposite tails form separate components in the observation and
          # every draw, even across a shared time or channel boundary.
          if (tail == 0 && sign(t_matrix[t_i, ch_i]) != sign(t_matrix[t_idx, ch])) next

          visited[t_i, ch_i] <- TRUE
          cluster[t_i, ch_i] <- TRUE

          # Add neighbors (4-connectivity: time and channel)
          queue <- c(queue, list(
            c(t_i - 1, ch_i),
            c(t_i + 1, ch_i),
            c(t_i, ch_i - 1),
            c(t_i, ch_i + 1)
          ))
        }

        if (any(cluster)) {
          clusters <- c(clusters, list(which(cluster, arr.ind = FALSE)))
        }
      }
    }
  }

  clusters
}

# ---- Threshold-Free Cluster Enhancement ------------------------------------

# Per-point connected-component extent of a suprathreshold logical matrix,
# using time (t +/- 1) and channel adjacency (c +/- 1, or a channel-adjacency
# matrix when supplied).
.tfce_extent <- function(supra, adjacency = NULL) {
  nt <- nrow(supra); nc <- ncol(supra); N <- nt * nc
  supra_idx <- which(supra)
  ext <- integer(N)
  if (!length(supra_idx)) return(matrix(ext, nt, nc))
  parent <- seq_len(N)
  find <- function(v) { while (parent[v] != v) v <- parent[v]; v }
  for (i in supra_idx) {
    t <- ((i - 1L) %% nt) + 1L; c <- ((i - 1L) %/% nt) + 1L
    if (t < nt && supra[t + 1L, c]) {
      ra <- find(i); rb <- find(i + 1L); if (ra != rb) parent[rb] <- ra
    }
    if (is.null(adjacency)) {
      if (c < nc && supra[t, c + 1L]) {
        ra <- find(i); rb <- find(i + nt); if (ra != rb) parent[rb] <- ra
      }
    } else {
      for (cc in which(adjacency[c, ] != 0)) {
        if (cc > c && supra[t, cc]) {
          j <- (cc - 1L) * nt + t
          ra <- find(i); rb <- find(j); if (ra != rb) parent[rb] <- ra
        }
      }
    }
  }
  roots <- vapply(supra_idx, find, integer(1))
  tb <- tabulate(roots, N)
  ext[supra_idx] <- tb[roots]
  matrix(ext, nt, nc)
}

# One-sided TFCE for a non-negative map: integrate extent^E * h^H over height.
# dh = NULL integrates exactly over the distinct map levels; a numeric dh uses a
# regular grid. Both integrate h analytically within each band.
.tfce_onesided <- function(map, E, H, dh, adjacency) {
  mx <- max(map)
  if (!is.finite(mx) || mx <= 0) return(matrix(0, nrow(map), ncol(map)))
  thresholds <- if (is.null(dh)) {
    sort(unique(map[map > 0]))
  } else if (mx < dh) {
    numeric(0)                                  # negligible height range
  } else {
    unique(c(seq(dh, mx, by = dh), mx))         # include the final partial band
  }
  tfce <- matrix(0, nrow(map), ncol(map)); prev <- 0
  for (u in thresholds) {
    ext <- .tfce_extent(map >= u, adjacency)
    tfce <- tfce + (ext^E) * ((u^(H + 1) - prev^(H + 1)) / (H + 1))
    prev <- u
  }
  tfce
}

#' Threshold-Free Cluster Enhancement (TFCE)
#'
#' Enhances a statistic map by integrating, at every point, the extent of the
#' suprathreshold cluster containing that point raised to the power \code{E}
#' times the threshold height raised to the power \code{H}, over all thresholds
#' (Smith & Nichols 2009). This rewards signal that is either spatially broad or
#' locally high without committing to a single cluster-forming threshold. Works
#' on a time-by-channel (or time-by-frequency) matrix, or a 1-D vector, with
#' time (and channel) adjacency.
#'
#' @param stat_map A numeric matrix (time x channel) or a numeric vector.
#' @param E Extent exponent (default: 0.5).
#' @param H Height exponent (default: 2).
#' @param dh Threshold step. \code{NULL} (default) integrates exactly over the
#'   distinct statistic levels; a numeric value uses a regular grid.
#' @param adjacency Optional channel-adjacency matrix (columns of
#'   \code{stat_map}). \code{NULL} uses neighbouring-column (4-connectivity)
#'   adjacency.
#' @param tail \code{1} for positive effects, \code{-1} for negative, or
#'   \code{0} (default) for a signed two-sided map (positive TFCE minus negative
#'   TFCE).
#' @return A TFCE map with the same shape as \code{stat_map}.
#' @references
#' Smith, S. M., & Nichols, T. E. (2009). Threshold-free cluster enhancement:
#' addressing problems of smoothing, threshold dependence and localisation in
#' cluster inference. NeuroImage, 44(1), 83-98.
#' @seealso [clusterPermutationTest()]
#' @export
#' @examples
#' m <- matrix(0, 100, 1); m[20:80, 1] <- 2; m[90:93, 1] <- 6
#' tf <- tfce(m)
#' c(broad = tf[50, 1], narrow = tf[91, 1])
tfce <- function(stat_map, E = 0.5, H = 2, dh = NULL, adjacency = NULL,
                 tail = 0) {
  m <- if (is.matrix(stat_map)) stat_map else matrix(stat_map, ncol = 1)
  m[is.na(m)] <- 0
  # Symmetrize a supplied channel-adjacency so component extents are correct
  # even if the caller passes a one-sided (asymmetric) adjacency.
  if (!is.null(adjacency)) adjacency <- (adjacency != 0) | t(adjacency != 0)
  pos <- .tfce_onesided(pmax(m, 0), E, H, dh, adjacency)
  if (tail == 1) return(pos)
  neg <- .tfce_onesided(pmax(-m, 0), E, H, dh, adjacency)
  if (tail == -1) return(-neg)
  pos - neg
}

# TFCE permutation test: max-|TFCE| null over label shuffles / sign flips, then
# per-point FWER-corrected p-values.
.clusterPermTFCE <- function(data, condition1, condition2, all_idx, n1, n_total,
                             n_time, n_channels, tail, n_permutations, t_obs,
                             E, H, dh, adjacency, two_sample, x) {
  tfce_obs <- tfce(t_obs, E = E, H = H, dh = dh, adjacency = adjacency, tail = tail)
  abs_obs <- abs(tfce_obs)

  run_perm <- function(i) {
    if (two_sample) {
      shuffled <- sample(all_idx)
      pc1 <- shuffled[seq_len(n1)]; pc2 <- shuffled[(n1 + 1):n_total]
      t_perm <- .computeTMatrix(data, pc1, pc2, n_time, n_channels)
    } else {
      signs <- sample(c(-1, 1), n1, replace = TRUE)
      perm_data <- data
      for (k in seq_along(condition1)) {
        perm_data[, , condition1[k]] <- data[, , condition1[k]] * signs[k]
      }
      t_perm <- .computeTMatrix(perm_data, condition1, NULL, n_time, n_channels)
    }
    max(abs(tfce(t_perm, E = E, H = H, dh = dh, adjacency = adjacency, tail = tail)))
  }
  null_max <- vapply(seq_len(n_permutations), run_perm, numeric(1))

  p_values <- matrix(1, n_time, n_channels)
  p_values[] <- vapply(as.vector(abs_obs),
                       function(v) (sum(null_max >= v) + 1) / (n_permutations + 1),
                       numeric(1))
  sig <- p_values < 0.05

  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))
  list(method = "tfce", tfce = tfce_obs, t_obs = t_obs, p_values = p_values,
       cluster_mask = sig, significant = sig, E = E, H = H,
       n_permutations = n_permutations, permutation_distribution = null_max,
       times = times)
}

#' Exact confidence interval for a standardized mean difference
#'
#' Inverts the non-central t distribution (Cumming 2014; MBESS::ci.smd): the
#' observed standardized mean difference `d` implies an observed t statistic
#' `t = d * sqrt(nfac)` with `df` degrees of freedom, whose non-centrality
#' confidence limits are the `ncp` values placing `t` at the tails; dividing
#' back by `sqrt(nfac)` gives the CI for `d`. This replaces the normal
#' approximation, which under-covers for small samples.
#' @param d Standardized mean difference.
#' @param df Degrees of freedom of the t statistic.
#' @param nfac Design factor: `n` (one-sample) or `n1*n2/(n1+n2)` (two-sample).
#' @param conf Confidence level (default 0.95).
#' @return Numeric `c(lower, upper)` for `d`.
#' @noRd
.ncpCI <- function(d, df, nfac, conf = 0.95) {
  if (!is.finite(d) || !is.finite(df) || df <= 0 || nfac <= 0) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  tval <- d * sqrt(nfac)
  a2 <- (1 - conf) / 2
  solve_ncp <- function(target) {
    f <- function(ncp) stats::pt(tval, df, ncp = ncp) - target
    lo <- tval - 5; hi <- tval + 5; k <- 0L
    while (f(lo) <= 0 && k < 400L) { lo <- lo - 5; k <- k + 1L }
    k <- 0L
    while (f(hi) >= 0 && k < 400L) { hi <- hi + 5; k <- k + 1L }
    if (!is.finite(f(lo)) || !is.finite(f(hi)) || f(lo) * f(hi) > 0) {
      return(NA_real_)                       # no bracket (extreme d) -> NA
    }
    tryCatch(stats::uniroot(f, c(lo, hi), tol = 1e-9)$root,
             error = function(e) NA_real_)
  }
  ncp_u <- solve_ncp(a2)          # high ncp -> upper d limit
  ncp_l <- solve_ncp(1 - a2)      # low ncp  -> lower d limit
  c(lower = ncp_l / sqrt(nfac), upper = ncp_u / sqrt(nfac))
}

#' Compute effect size (Cohen's d / Hedges g)
#'
#' Calculates a standardized mean difference and a pointwise interval for
#' the population effect. For independent groups with common variance, and
#' for one-sample or paired differences, the interval inverts a non-central
#' t distribution under normality. Repeated trials from the same person
#' should first be aggregated for participant-level inference.
#'
#' @param x An epoched PhysioExperiment object (4D data).
#' @param condition1 Indices or logical mask for first condition epochs.
#' @param condition2 Indices or logical mask for second condition epochs.
#'   If NULL, computes d against zero. The two selections must be disjoint.
#' @param pooled If TRUE, use the pooled SD for independent groups. FALSE uses
#'   the control (second group) SD and the approximate generalized pivotal
#'   interval for Glass's delta from [cohensD()].
#' @param correction `"none"` for Cohen's d (default), or `"hedges"` for
#'   the exact gamma-ratio correction to the point estimate. The target of
#'   the interval is unchanged. The correction requires more than one
#'   residual degree of freedom.
#' @param conf_level Confidence level for the interval (default 0.95).
#' @param paired If TRUE, match epochs in selection order, discard incomplete
#'   pairs pointwise and standardize by the SD of the within-pair differences.
#' @return A list containing:
#'   \item{d}{Matrix of standardized mean differences (time x channel),
#'     missing if there are too few observations or the denominator is zero.}
#'   \item{ci_lower, ci_upper}{Confidence limits for the population effect.}
#'   \item{correction}{The bias correction applied to the point estimate.}
#'   \item{paired}{Whether the effect was calculated from paired differences.}
#' @references Cumming, G. (2014). The New Statistics. Psychol Sci 25(1):7-29.
#'   Hedges, L.V. (1981). J Educ Stat 6(2):107-128.
#' @seealso [tTestEpochs()] for significance testing, [bootstrapCI()] for
#'   bootstrap confidence intervals, [rankBiserial()] and [cliffsDelta()] for
#'   rank-based effect sizes.
#' @export
#' @examples
#' # Create example epoched data
#' set.seed(123)
#' epochs <- array(rnorm(100 * 4 * 20 * 1), dim = c(100, 4, 20, 1))
#' pe <- PhysioExperiment(
#'   assays = list(epoched = epochs),
#'   samplingRate = 100
#' )
#' # Effect size for one-sample
#' result <- effectSize(pe, condition1 = 1:10)
#' # Hedges g between conditions
#' result2 <- effectSize(pe, condition1 = 1:10, condition2 = 11:20,
#'                       correction = "hedges")
effectSize <- function(x, condition1 = NULL, condition2 = NULL,
                       pooled = TRUE, correction = c("none", "hedges"),
                       conf_level = 0.95, paired = FALSE) {
  stopifnot(inherits(x, "PhysioExperiment"))
  correction <- match.arg(correction)
  stopifnot(is.numeric(conf_level), length(conf_level) == 1L,
            conf_level > 0, conf_level < 1)

  data <- .inference_epochs(x)
  n_time <- dim(data)[1]
  n_channels <- dim(data)[2]
  idx <- .epoch_conditions(condition1, condition2, dim(data)[3], paired)
  independent <- !paired && !is.null(idx$second)
  glass <- independent && !pooled
  updated <- all(c("conf_level", "correction") %in% names(formals(PhysioExperiment::cohensD)))
  if (glass && !updated) {
    stop("Update PhysioExperiment to use Glass's delta with unequal-variance intervals.",
         call. = FALSE)
  }

  d_matrix <- ci_lower <- ci_upper <- matrix(NA_real_, n_time, n_channels)
  for (t_idx in seq_len(n_time)) {
    for (ch in seq_len(n_channels)) {
      a <- data[t_idx, ch, idx$first]
      if (paired) a <- a - data[t_idx, ch, idx$second]
      a <- a[!is.na(a)]
      n1 <- length(a)
      if (n1 < 2) next
      if (independent) {
        b <- data[t_idx, ch, idx$second]
        b <- b[!is.na(b)]
        n2 <- length(b)
        if (n2 < 2) next
        df <- if (glass) n2 - 1 else n1 + n2 - 2
        nfac <- 1 / (1 / n1 + 1 / n2)
        scale <- if (glass) stats::sd(b) else {
          sqrt(((n1 - 1) * stats::var(a) + (n2 - 1) * stats::var(b)) / df)
        }
        diff <- mean(a) - mean(b)
      } else {
        df <- n1 - 1
        nfac <- n1
        scale <- stats::sd(a)
        diff <- mean(a)
      }
      if (!is.finite(scale) || scale == 0 || !is.finite(diff)) next

      d <- diff / scale
      if (glass || (updated && abs(d * sqrt(nfac)) > 20)) {
        # The core implementation handles unequal variances and extreme t.
        # A one-sample test is a paired test against a vector of zeroes.
        ref <- PhysioExperiment::cohensD(a, if (independent) b else numeric(n1),
                                         paired = !independent, pooled = !glass,
                                         conf_level = conf_level, correction = correction)
        d <- ref$d
        ci <- c(ref$ci_lower, ref$ci_upper)
      } else {
        ci <- .ncpCI(d, df, nfac = nfac, conf = conf_level)
        if (correction == "hedges") {
          # The noncentrality already targets the population SMD. Scaling
          # its limits again shrinks the interval towards zero.
          d <- if (df > 1) {
            d * exp(lgamma(df / 2) - lgamma((df - 1) / 2) - 0.5 * log(df / 2))
          } else NA_real_
        }
      }
      d_matrix[t_idx, ch] <- d
      ci_lower[t_idx, ch] <- ci[1L]
      ci_upper[t_idx, ch] <- ci[2L]
    }
  }

  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))
  list(d = d_matrix, ci_lower = ci_lower, ci_upper = ci_upper,
       correction = correction, conf_level = conf_level, times = times, paired = paired)
}

#' Bootstrap confidence interval for ERP
#'
#' Computes bootstrap confidence intervals for averaged epochs.
#'
#' @param x An epoched PhysioExperiment object (4D data).
#' @param n_bootstrap Number of bootstrap iterations (default: 1000).
#' @param ci_level Confidence interval level (default: 0.95).
#' @param condition Epoch indices or a logical mask with one entry per epoch.
#'   If NULL, uses all epochs. Resampling uses only the selected epochs.
#' @param seed Random seed for reproducibility.
#' @return A list containing:
#'   \item{mean}{Mean across epochs (time x channel)}
#'   \item{ci_lower}{Lower CI bound (time x channel)}
#'   \item{ci_upper}{Upper CI bound (time x channel)}
#'   \item{se}{Standard error (time x channel)}
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [effectSize()] for Cohen's d effect size, [tTestEpochs()] for
#'   parametric significance testing, [plotERP()] for ERP visualization.
#' @export
#' @examples
#' # Create example epoched data
#' set.seed(123)
#' epochs <- array(rnorm(100 * 4 * 20 * 1), dim = c(100, 4, 20, 1))
#' pe <- PhysioExperiment(
#'   assays = list(epoched = epochs),
#'   samplingRate = 100
#' )
#' # Bootstrap CI
#' result <- bootstrapCI(pe, n_bootstrap = 500)
bootstrapCI <- function(x, n_bootstrap = 1000L, ci_level = 0.95,
                        condition = NULL, seed = NULL) {
  stopifnot(inherits(x, "PhysioExperiment"))

  if (!is.null(seed)) set.seed(seed)

  data <- .inference_epochs(x)
  n_time <- dim(data)[1]
  n_channels <- dim(data)[2]
  condition <- .epoch_indices(condition, dim(data)[3L])

  data <- data[, , condition, drop = FALSE]
  n_epochs <- length(condition)

  # Compute observed mean
  mean_obs <- apply(data, c(1, 2), mean, na.rm = TRUE)

  # Bootstrap
  boot_means <- array(NA_real_, dim = c(n_time, n_channels, n_bootstrap))

  for (b in seq_len(n_bootstrap)) {
    boot_idx <- sample(seq_len(n_epochs), n_epochs, replace = TRUE)
    boot_data <- data[, , boot_idx, drop = FALSE]
    boot_means[, , b] <- apply(boot_data, c(1, 2), mean, na.rm = TRUE)
  }

  # Compute CI
  alpha <- 1 - ci_level
  ci_lower <- apply(boot_means, c(1, 2), stats::quantile,
                    probs = alpha / 2, na.rm = TRUE)
  ci_upper <- apply(boot_means, c(1, 2), stats::quantile,
                    probs = 1 - alpha / 2, na.rm = TRUE)
  se <- apply(boot_means, c(1, 2), stats::sd, na.rm = TRUE)

  # Get times
  times <- tryCatch(epochTimes(x), error = function(e) seq_len(n_time))

  list(
    mean = mean_obs,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    se = se,
    times = times,
    n_bootstrap = n_bootstrap,
    ci_level = ci_level
  )
}

#' Multiple comparison correction
#'
#' Applies multiple comparison correction to p-values.
#'
#' @param p_values Matrix or vector of p-values between zero and one inclusive. Missing entries
#'   retain their positions. Names and dimension labels are preserved.
#' @param n Optional family size. Defaults to the number of non-missing
#'   p-values. Specify the full planned family size to count unavailable tests
#'   in the correction. See [stats::p.adjust()].
#' @param method Correction method: "bonferroni", "holm", "fdr" (Benjamini-Hochberg),
#'   "bh" (alias for fdr), or "none".
#' @return Corrected p-values in the same format as input.
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [clusterPermutationTest()] for cluster-based correction,
#'   [tTestEpochs()] for pointwise t-tests, [findSignificantWindows()]
#'   for identifying significant time windows.
#' @export
#' @examples
#' # Example p-values
#' p <- matrix(runif(100), nrow = 10)
#' # Apply FDR correction
#' p_corrected <- correctPValues(p, method = "fdr")
correctPValues <- function(p_values, method = c("fdr", "bonferroni", "holm", "bh", "none"),
                           n = NULL) {
  method <- match.arg(method)
  if ((!is.numeric(p_values) && !(is.logical(p_values) && all(is.na(p_values)))) ||
      any(p_values < 0 | p_values > 1, na.rm = TRUE)) {
    stop("Supply p-values in [0, 1] or missing values.", call. = FALSE)
  }
  valid <- !is.na(p_values)
  count <- sum(valid)
  if (is.null(n)) n <- count
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
      n != floor(n) || n < count) {
    stop("'n' must be an integer at least as large as the number of available tests.",
         call. = FALSE)
  }
  if (!count || method == "none") return(p_values)
  if (method == "bh") method <- "BH"
  p_values[valid] <- stats::p.adjust(p_values[valid], method = method, n = n)
  p_values
}

#' Find significant time windows
#'
#' Identifies contiguous time periods with significant effects.
#'
#' @param p_values Vector of p-values across time.
#' @param times Vector of time points.
#' @param alpha Significance threshold (default: 0.05).
#' @param min_duration Minimum duration of significant window in time units.
#' @return A data.frame with columns: start, end, duration, min_p.
#' @references Maris, E. & Oostenveld, R. (2007). "Nonparametric statistical
#'   testing of EEG- and MEG-data." \emph{Journal of Neuroscience Methods},
#'   164(1), 177-190. \doi{10.1016/j.jneumeth.2007.03.024}
#' @seealso [correctPValues()] for multiple comparison correction,
#'   [clusterPermutationTest()] for cluster-based permutation testing,
#'   [tTestEpochs()] for pointwise t-tests.
#' @export
#' @examples
#' # Example p-values
#' times <- seq(-0.2, 0.8, length.out = 100)
#' p <- c(rep(0.5, 30), rep(0.01, 20), rep(0.5, 50))
#' windows <- findSignificantWindows(p, times)
findSignificantWindows <- function(p_values, times = NULL,
                                   alpha = 0.05, min_duration = 0) {
  if (is.null(times)) {
    times <- seq_along(p_values)
  }

  if (length(p_values) != length(times)) {
    stop("Length of p_values must match length of times", call. = FALSE)
  }

  # Find significant points
  sig <- p_values < alpha
  sig[is.na(sig)] <- FALSE

  if (!any(sig)) {
    return(data.frame(
      start = numeric(0),
      end = numeric(0),
      duration = numeric(0),
      min_p = numeric(0)
    ))
  }

  # Find runs of significant values
  rle_sig <- rle(sig)

  windows <- data.frame(
    start = numeric(0),
    end = numeric(0),
    duration = numeric(0),
    min_p = numeric(0)
  )

  pos <- 1
  for (i in seq_along(rle_sig$lengths)) {
    if (rle_sig$values[i]) {
      start_idx <- pos
      end_idx <- pos + rle_sig$lengths[i] - 1

      start_time <- times[start_idx]
      end_time <- times[end_idx]
      duration <- end_time - start_time
      min_p <- min(p_values[start_idx:end_idx], na.rm = TRUE)

      if (duration >= min_duration) {
        windows <- rbind(windows, data.frame(
          start = start_time,
          end = end_time,
          duration = duration,
          min_p = min_p
        ))
      }
    }
    pos <- pos + rle_sig$lengths[i]
  }

  windows
}
