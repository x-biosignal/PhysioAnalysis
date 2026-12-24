# A ramp exposes which samples and channel reached the graph.
erp_ramp <- function(onsets = c(1, 3), sr = 100, labels = c("Fz", "Cz")) {
  x <- PhysioExperiment(
    assays = list(raw = cbind(seq_len(500), 2 * seq_len(500))),
    colData = S4Vectors::DataFrame(label = labels), samplingRate = sr
  )
  addEvents(x, onset = onsets, duration = 0, type = "stim")
}

test_that("named ERP uses the channel axis even with one trial", {
  ep <- epochData(erp_ramp(1), tmin = -0.2, tmax = 0.3)
  expect_no_warning(p <- plotERP(ep, "Cz", show_epochs = TRUE))
  expect_equal(p$data$amplitude, 2 * (81:131))
  expect_equal(p$data$time, (-20:30) / 100)
  expect_equal(plotERP(ep, 2)$data, p$data)
  expect_false(any(vapply(p$layers, function(layer) inherits(layer$geom, "GeomRibbon"), logical(1))))
  expect_no_warning(ggplot2::ggplot_build(p))
  for (bad in list("Pz", 1.5, NA, "3", 0L, 3L, c(1, 2), c("Fz", "Cz"))) {
    expect_error(plotERP(ep, bad), "[Cc]hannel")
  }
  dup <- epochData(erp_ramp(labels = c("Cz", "Cz")))
  expect_error(plotERP(dup, "Cz"), "Ambiguous")
})

test_that("off-grid and positive windows align samples, times and baseline", {
  x <- erp_ramp()
  for (bounds in list(c(.1, .3), c(-.106, .207), c(-.2, -.1), c(0, 0))) {
    ep <- epochData(x, tmin = bounds[1], tmax = bounds[2])
    idx <- seq(round(bounds[1] * 100), round(bounds[2] * 100))
    expected <- 2 * (201 + idx)
    expect_equal(epochTimes(ep), idx / 100)
    expect_equal(SummarizedExperiment::rowData(ep)$time, idx / 100)
    expect_equal(epochTimes(averageEpochs(ep)), idx / 100)
    expect_equal(plotERP(ep, "Cz")$data$amplitude, expected)
  }
  ep <- epochData(x, tmin = .106, tmax = .25, baseline = c(.11, .12))
  expect_equal(plotERP(ep, "Cz")$data$amplitude, 2 * ((11:25) - 11.5))
  expect_error(epochData(x, .1, .2, baseline = c(-.2, 0)), "overlap")
  expect_error(epochData(x, .2, .1), "tmax")
})

test_that("CI denominator follows available trials at each time", {
  ep <- epochData(erp_ramp(c(1, 2, 3)), -.2, .3)
  a <- SummarizedExperiment::assay(ep)
  a[1, 2, 3, 1] <- NA_real_
  SummarizedExperiment::assay(ep) <- a
  p <- plotERP(ep, "Cz")
  band <- p$layers[[1L]]$data
  expect_equal(band$upper[1L], mean(c(162, 362)) + stats::qnorm(.975) * 100)
})

test_that("epoch times follow selected rows through plots and averages", {
  ep <- epochData(erp_ramp(), -.2, .2)
  selected <- ep[c(21L, 23L, 41L), , drop = FALSE]
  times <- c(0, .02, .2)
  expect_equal(epochTimes(selected), times)
  expect_equal(plotERP(selected, "Cz")$data$time, times)
  expect_equal(epochTimes(averageEpochs(selected)), times)
  expect_equal(epochTimes(averageEpochs(selected, by = "event_type")), times)

  # A generic zero-based time column on a legacy average is not epoch time.
  legacy <- averageEpochs(ep)
  SummarizedExperiment::rowData(legacy) <- S4Vectors::DataFrame(time = (0:40) / 100)
  expect_equal(epochTimes(legacy), (-20:20) / 100)
})

test_that("variable windows use individual event bounds and an inclusive end", {
  x <- addEvents(erp_ramp(c(1, 2, 4.7)), onset = c(1.2, 3, 4.9), type = "end")
  ep <- epochData(x, .2, "end", event_type = "stim", min_length = .2)
  a <- SummarizedExperiment::assay(ep)
  expect_equal(dim(a), c(81L, 2L, 3L, 1L))
  expect_equal(a[1, 1, , 1], c(121, 221, 491))
  expect_true(all(is.na(a[-1, 1, c(1, 3), 1])))
  expect_equal(epochTimes(ep), (20:100) / 100)
  expect_equal(S4Vectors::metadata(ep)$variable_lengths, c(.2, 1, .2))
  retained <- epochData(x, .2, "end", event_type = "stim", min_length = .201)
  expect_equal(dim(SummarizedExperiment::assay(retained, "epoched"))[3], 1L)
  expect_error(epochData(x, .2, "end", event_type = "stim", min_length = NA_real_),
               "min_length")

  x <- addEvents(erp_ramp(1.004), onset = 1.108, type = "end")
  ep <- epochData(x, .1, "end", event_type = "stim")
  expect_equal(SummarizedExperiment::assay(ep)[, 1, 1, 1], c(111, 112))
})

test_that("variable windows lose padding from out-of-bounds and rejected trials", {
  x <- addEvents(erp_ramp(c(1, 2, 4)), onset = c(1.2, 2.5, 6), type = "end")
  ep <- epochData(x, .2, "end", event_type = "stim")
  expect_equal(epochTimes(ep), (20:50) / 100)
  expect_message(ep <- epochData(x, .2, "end", event_type = "stim", reject = 300),
                 "Rejected 1")
  expect_equal(dim(SummarizedExperiment::assay(ep, "epoched")), c(1L, 2L, 1L, 1L))
  expect_equal(epochTimes(ep), .2)
  expect_equal(S4Vectors::metadata(ep)$epoch_tmax, .2)
})
