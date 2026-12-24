library(testthat)
library(PhysioAnalysis)

test_that("full-band Welch power has squared signal units across rates", {
  for (sr in c(256, 512, 1024)) {
    t <- (seq_len(8 * sr) - 1) / sr
    x <- 10 * sin(2 * pi * 16 * t)
    pe <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = sr)
    bp <- bandPower(pe, bands = list(total = c(0, sr / 2)))
    expect_lt(abs(bp$total - mean(x^2)), 0.005)
  }
})

test_that("matched segment durations resolve the same narrow bands", {
  bands <- list(alpha = c(8, 13), beta = c(17, 23))
  for (sr in c(250, 500, 1000)) {
    t <- (seq_len(6 * sr) - 1) / sr
    x <- 10 * sin(2 * pi * 10 * t) + 5 * sin(2 * pi * 20 * t)
    pe <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = sr)
    bp <- bandPower(pe, bands, nperseg = 2 * sr)
    expect_equal(bp$alpha, 50, tolerance = 1e-5)
    expect_equal(bp$beta, 12.5, tolerance = 1e-5)
    rel <- bandPower(pe, bands, "welch", TRUE, nperseg = 2 * sr)
    expect_equal(rel$alpha, 0.8, tolerance = 1e-5)
    expect_equal(rel$beta, 0.2, tolerance = 1e-5)
  }
})

test_that("short Welch inputs satisfy Parseval with actual Hann weights", {
  # One segment. The time-domain answer avoids the PSD and its frequency grid.
  for (n in c(3, 4, 15, 16, 127, 128, 255)) {
    i <- seq_len(n) - 1
    x <- cbind(dc = rep(2, n), high = cos(2 * pi * floor(n / 2) * i / n))
    w <- sin(pi * i / (n - 1))^2
    expected <- colSums((x * w)^2) / sum(w^2)
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = 200)
    bp <- bandPower(pe, list(total = c(0, 100)))
    expect_equal(bp$total, unname(expected), tolerance = 1e-12)
  }
})

test_that("an odd segment places its last positive bin below Nyquist", {
  # With 7 samples at 70 Hz the highest frequency is 30 Hz.
  x <- cos(2 * pi * 3 * (0:6) / 7)
  pe <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = 70)
  bp <- bandPower(pe, list(last = c(29, 31), nyquist = c(34, 35)))
  expect_gt(bp$last, 0)
  expect_equal(bp$nyquist, 0)
})

test_that("Welch rejects undefined windows and sampling rates", {
  pe <- PhysioExperiment(assays = list(raw = matrix(1:20, ncol = 1)), samplingRate = 100)
  for (n in list(0, 2, 3.5, NA_real_, Inf, c(3, 4))) {
    expect_error(bandPower(pe, nperseg = n), "nperseg")
  }
  short <- PhysioExperiment(assays = list(raw = matrix(1:2, ncol = 1)), samplingRate = 100)
  expect_error(bandPower(short), "at least 3")
  samplingRate(pe) <- NA_real_
  expect_error(bandPower(pe), "sampling rate")
})

test_that("both band-power methods use the named assay and keep the first default", {
  x <- sin(2 * pi * 8 * (0:127) / 64)
  raw <- cbind(x)
  pe <- PhysioExperiment(assays = list(raw = raw, scaled = raw / 2), samplingRate = 64)
  bands <- list(tone = c(6, 10))
  for (method in c("welch", "wavelet")) {
    orig <- bandPower(pe, bands, method)
    expect_equal(orig, bandPower(pe, bands, method, assay_name = "raw"))
    scaled <- bandPower(pe, bands, method, assay_name = "scaled")
    expect_gt(orig$tone, 0)
    expect_equal(scaled$tone, orig$tone / 4, tolerance = 1e-12)
    expect_error(bandPower(pe, bands, method, assay_name = "unknown"))
  }
  expect_equal(waveletTransform(pe, 8, assay_name = "scaled")$power,
               waveletTransform(pe, 8)$power / 4, tolerance = 1e-12)
})

test_that("assay selection preserves each method's treatment of sample arrays", {
  x <- sin(2 * pi * 8 * (0:127) / 64)
  pair <- array(c(x, -x), dim = c(128, 1, 2))
  pe <- PhysioExperiment(assays = list(raw = pair * 0, scaled = pair), samplingRate = 64)
  bands <- list(tone = c(6, 10))
  expect_equal(bandPower(pe, bands, assay_name = "scaled")$tone, 0)
  first <- PhysioExperiment(assays = list(raw = cbind(x)), samplingRate = 64)
  expect_equal(bandPower(pe, bands, "wavelet", assay_name = "scaled")$tone,
               bandPower(first, bands, "wavelet")$tone, tolerance = 1e-12)
})
