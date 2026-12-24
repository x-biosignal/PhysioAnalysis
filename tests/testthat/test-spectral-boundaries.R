test_that("Welch partition counts each shared endpoint once in any band order", {
  x <- sin(2 * pi * 8 * (0:511) / 128)
  pe <- PhysioExperiment(assays = list(raw = cbind(x, 0)), samplingRate = 128)
  b <- list(high = c(8, 64), low = c(0, 8))
  both <- bandPower(pe, b, nperseg = 128)
  once <- bandPower(pe, b, nperseg = 128, boundary = "partition")
  total <- bandPower(pe, list(full = c(0, 64)), nperseg = 128)
  expect_equal(once$high, both$high)
  expect_gt(both$low[1], once$low[1])
  expect_equal(once$low + once$high, total$full)
  expect_equal(bandPower(pe, b, relative = TRUE)$low[2], 0)
  expect_error(bandPower(pe, unname(b)), "names")
  expect_error(bandPower(pe, list(channel = c(1, 2))), "names")
  expect_error(bandPower(pe, list(x = c(3, 1))), "bounds")
  expect_error(bandPower(pe, list(x = c(1, 10), y = c(4, 20)),
                         boundary = "partition"), "overlap")
  expect_equal(bandPower(pe, list(bin = c(8, 8)), boundary = "partition")$bin,
               bandPower(pe, list(bin = c(8, 8)))$bin)
})

test_that("tagged odd windows have correct frequencies, time origin and one-sided power", {
  n <- 125L
  x <- matrix(cos(2 * pi * 62 * (0:(n - 1)) / n), ncol = 1)
  pe <- PhysioExperiment(assays = list(raw = x), samplingRate = 250)
  pe <- PhysioExperiment::setAssaySamplingRate(pe, "raw", n)
  s <- spectrogram(pe, window_size = n, window_type = "rectangular")
  expect_equal(s$frequencies, 0:62)
  expect_equal(s$times, 62 / 125)
  expect_equal(s$power[63, 1], 0.5, tolerance = 1e-12)
  expect_equal(sum(s$power), mean(x^2))
  expect_error(spectrogram(pe, 2), "zero energy")
  expect_error(spectrogram(pe, n + 1), "window_size")
  hann <- 0.5 - 0.5 * cos(2 * pi * (0:(n - 1)) / (n - 1))
  expected <- sum(2 * Mod(fft(x[, 1] * hann)[61:63])^2) / (n * sum(hann^2))
  expect_equal(bandPower(pe, list(top = c(60, 63)))$top, expected)
  expect_equal(waveletTransform(pe, frequencies = c(5, 10))$sampling_rate, n)
})

test_that("spectral windows retain integral hops and never join channels", {
  pe <- PhysioExperiment(assays = list(raw = matrix(sin(1:2000), 1000)), samplingRate = 100)
  expect_equal(ncol(spectrogram(pe, 100, 0.8)$power), 46L)
  expect_equal(ncol(spectrogram(pe, 5, 0.8)$power), 996L)
  expect_error(spectrogram(pe, channel = 1:2), "one channel")
  expect_error(waveletTransform(pe, channel = 1:2), "one channel")
  p <- bandPower(pe, list(alpha = c(8, 13), absent = c(50, 60)),
                 method = "wavelet", relative = TRUE)
  expect_equal(p$alpha, c(1, 1))
  expect_true(all(is.na(p$absent)))
})
