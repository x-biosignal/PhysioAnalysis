.perm_pe <- function(x) {
  PhysioExperiment(assays = list(raw = array(x, c(nrow(x), 1, ncol(x), 1))),
                   samplingRate = 100)
}

test_that("opposite signs remain separate in observation and randomizations", {
  y <- c(0.8, 1, 1.1, 1.2, 1.3, 0.9, 1.4, 1.25, 0.7, 1.5, 1.2, 0.9)
  pe <- .perm_pe(rbind(y, -y))
  z <- clusterPermutationTest(pe, n_permutations = 99, seed = 31)
  expect_equal(z$clusters, list(1L, 2L))
  expect_equal(z$cluster_stats, c(1, -1) * unname(t.test(y)$statistic))
  set.seed(31)
  ref <- replicate(99, {
    t <- abs(unname(t.test(y * sample(c(-1, 1), length(y), TRUE))$statistic))
    if (t > qt(0.975, length(y) - 1)) t else 0
  })
  expect_true(any(ref > 0))
  expect_equal(z$permutation_distribution, ref)
  expect_equal(z$cluster_p, rep((1 + sum(ref >= abs(z$cluster_stats[1]))) / 100, 2))
  expect_true(all(z$cluster_mask))
  short <- clusterPermutationTest(.perm_pe(rbind(y, y)), n_permutations = 19, seed = 31)
  expect_equal(short$cluster_p, 1 / 20)
  expect_false(any(short$cluster_mask))
  expect_error(clusterPermutationTest(pe, n_permutations = 0), ">= 1")
  expect_error(clusterPermutationTest(pe, n_permutations = 1.5), "integer")
  expect_error(clusterPermutationTest(pe, n_cores = 1.5), "integer")
  expect_error(clusterPermutationTest(pe, tail = 2), "tail")
  expect_error(clusterPermutationTest(pe, cluster_threshold = NA), "threshold")
  expect_error(clusterPermutationTest(pe, 1, 2:12), "at least two")
})

test_that("SnPM group labels select the specified two-group contrast", {
  x <- matrix(c(9, 10, 11, 12, 10, 10, 12, 9, 10, 10, 11, 11), 2)
  g <- factor(rep(c("A", "B"), each = 3), levels = c("B", "unused", "A"))
  z <- spmSnPM(x, groups = g, seed = 12, n_permutations = 99)
  explicit <- spmSnPM(x, group1 = 4:6, group2 = 1:3, seed = 12, n_permutations = 99)
  expect_equal(z$t, apply(x, 1, function(v)
    unname(t.test(v[4:6], v[1:3], var.equal = TRUE)$statistic)))
  expect_equal(z$df, 4)
  expect_identical(z$perm_max, explicit$perm_max)
  expect_identical(z$p_values, explicit$p_values)
  expect_error(spmSnPM(x, groups = g, group1 = 1:3), "either")
  expect_error(spmSnPM(x, groups = g[-1]), "label")
  expect_error(spmSnPM(x, group1 = 1:3, group2 = 3:6), "disjoint")
  expect_error(spmSnPM(x, groups = c(1:5, NA), statistic = "F"), "label")
  expect_error(spmSnPM(x, groups = 1:6, statistic = "F"), "degrees")
  expect_error(spmSnPM(x, n_permutations = 1.5), "integer")
  expect_error(spmSnPM(x, alpha = 0), "alpha")
  expect_error(spmSnPM(x, groups = rep(1, 6)), "two groups")
  x[1, 1] <- NA
  expect_error(spmSnPM(x, groups = g), "finite")
})

test_that("a planned family can include unavailable tests and retains labels", {
  x <- matrix(c(0.018, NA, 0.09, NA), 2, dimnames = list(c("early", "late"), c("Fz", "Cz")))
  for (method in c("bonferroni", "holm", "bh", "fdr")) {
    p <- correctPValues(x, method = method, n = 4)
    expect_identical(dimnames(p), dimnames(x))
    expect_equal(as.numeric(p), p.adjust(as.numeric(x), if (method == "bh") "BH" else method, n = 4))
    expect_gt(p[1, 1], 0.05)
  }
  expect_equal(unname(correctPValues(x)[1, 1]), 0.036)
  expect_named(correctPValues(c(first = 0.01, second = 0.5)), c("first", "second"))
  expect_error(correctPValues(x, n = 1), "available")
  expect_error(correctPValues(c(-0.1, 1)), "p-values")
  expect_error(correctPValues(1.1, "none"), "p-values")
  expect_identical(correctPValues(c(NA_real_, NA_real_)), c(NA_real_, NA_real_))
})
