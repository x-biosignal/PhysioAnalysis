.inference_object <- function(z) {
  PhysioExperiment(assays = list(epoched = array(z, c(nrow(z), 1L, ncol(z), 1L))),
                   samplingRate = 100)
}

test_that("Welch, pooled and paired pointwise inference use the observed units", {
  M <- rbind(c(3, 8, 5, 9, 0, 1, 4, 3), c(3, NA, 5, 9, 0, 1, NA, 3),
             c(3, NA, NA, NA, 0, 1, NA, 3))
  pe <- .inference_object(M)
  for (design in c("welch", "pooled", "paired")) {
    paired <- design == "paired"
    equal <- design == "pooled"
    result <- tTestEpochs(pe, 1:4, 5:8, paired = paired, var.equal = equal,
                          conf_level = 0.9, mu = 1)
    expect_equal(result$n1_used[, 1], c(4, if (paired) 2 else 3, 1))
    expect_equal(result$n2_used[, 1], if (paired) c(4, 2, 1) else c(4, 3, 3))
    expect_true(is.na(result$ci_lower[3, 1]))
    expect_true(is.na(result$p_values[3, 1]))
    for (i in 1:2) {
      ref <- t.test(M[i, 1:4], M[i, 5:8], paired = paired, var.equal = equal,
                    conf.level = 0.9, mu = 1)
      est <- if (paired) ref$estimate else ref$estimate[1] - ref$estimate[2]
      expect_equal(result$estimate[i, 1], unname(est))
      expect_equal(result$df_used[i, 1], unname(ref$parameter))
      expect_equal(result$t_values[i, 1], unname(ref$statistic))
      expect_equal(result$p_values[i, 1], ref$p.value)
      expect_equal(c(result$ci_lower[i, 1], result$ci_upper[i, 1]), as.numeric(ref$conf.int))
    }
  }
  effect <- effectSize(pe, 1:4, 5:8, paired = TRUE)
  # The two surviving differences at the second point are 3 and 6.
  expect_equal(effect$d[2, 1], 4.5 / sqrt(4.5))
  expect_true(is.na(effect$d[3, 1]))
  corrected <- effectSize(pe, 1:4, 5:8, paired = TRUE, correction = "hedges")
  expect_true(is.na(corrected$d[2, 1]))
  expect_equal(corrected$ci_upper[1, 1], effect$ci_upper[1, 1])
})

test_that("noncentral t limits for Hedges g enclose the population effect", {
  x <- c(3, 8, 5, 9)
  y <- c(0, 1, 4, 3)
  pe <- .inference_object(rbind(c(x, y), c(y, x)))
  g <- effectSize(pe, 1:4, 5:8, correction = "hedges")
  d <- (mean(x) - mean(y)) / sqrt((var(x) + var(y)) / 2)
  expect_equal(g$d[1, 1], d * 8 / (3 * sqrt(3 * pi)))
  # Direct chi-square mixture of normals, independent of the pt() inversion.
  tail_prob <- function(limit) {
    f <- function(v) pnorm(d * sqrt(2 * v / 6) - limit * sqrt(2)) * dchisq(v, 6)
    integrate(f, 0, Inf, rel.tol = 1e-10)$value
  }
  expect_equal(tail_prob(g$ci_lower[1, 1]), 0.975, tolerance = 1e-7)
  expect_equal(tail_prob(g$ci_upper[1, 1]), 0.025, tolerance = 1e-7)
  expect_equal(g$ci_upper[1, 1], -g$ci_lower[2, 1], tolerance = 1e-7)
})

test_that("one-sided tests respect direction, including zero standard errors", {
  pe <- .inference_object(rbind(c(0, 0, 1, 1), c(1, 1, 0, 0), c(0, 0, 0, 0)))
  for (paired in c(FALSE, TRUE)) {
    greater <- tTestEpochs(pe, 1:2, 3:4, alternative = "greater", paired = paired)
    expect_equal(greater$p_values[, 1], c(1, 0, 1))
    less <- tTestEpochs(pe, 1:2, 3:4, alternative = "less", paired = paired)
    expect_equal(less$p_values[, 1], c(0, 1, 1))
    expect_true(all(is.na(greater$ci_lower)))
  }
  expect_true(all(is.na(effectSize(pe, 1:2, 3:4)$d)))
  pe <- .inference_object(matrix(c(-1, 0, 3, NA), nrow = 1))
  one <- tTestEpochs(pe, alternative = "less", mu = 2)
  ref <- t.test(c(-1, 0, 3), alternative = "less", mu = 2)
  expect_equal(dim(one$t_values), c(1, 1))
  expect_equal(c(one$ci_lower, one$ci_upper), as.numeric(ref$conf.int))
  expect_equal(one$p_values[1, 1], ref$p.value)
})

test_that("epoch masks select the same bootstrap population as explicit indices", {
  pe <- .inference_object(matrix(1:8, nrow = 1))
  explicit <- bootstrapCI(pe, 200, condition = c(1, 3, 5, 7), seed = 13)
  mask <- bootstrapCI(pe, 200, condition = (1:8) %% 2 == 1, seed = 13)
  expect_equal(mask, explicit)
  set.seed(13)
  means <- replicate(200, mean(c(1, 3, 5, 7)[sample.int(4, 4, replace = TRUE)]))
  expect_equal(mask$ci_lower[1, 1], unname(quantile(means, 0.025)))
  expect_error(tTestEpochs(pe, 1:4, 4:8), "disjoint")
  expect_error(effectSize(pe, c(1, 2, 2)), "unique")
  expect_error(bootstrapCI(pe, 10, condition = c(TRUE, FALSE)), "logical")
  expect_error(clusterPermutationTest(pe, 1:3, 3:8), "disjoint")
})

test_that("ANOVA requires every group at each tested point", {
  m <- rbind(c(1,3,4,5,6,8,9,10), c(1,3,4,5,6,8,NA,NA), c(1,3,4,5,6,8,NA,10))
  groups <- factor(rep(c("A","B","C"), c(3,3,2)), levels = LETTERS[1:4])
  z <- anovaEpochs(.inference_object(m), groups)
  expect_true(is.na(z$p_values[2,1]))
  expect_equal(z$df_within_used[,1], c(5, NA, 4))
  for (i in c(1, 3)) {
    expected <- anova(lm(m[i, ] ~ groups))
    expect_equal(z$p_values[i, 1], expected[["Pr(>F)"]][1])
  }
})
