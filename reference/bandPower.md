# Compute band power

Extracts power in specified frequency bands.

## Usage

``` r
bandPower(
  x,
  bands = NULL,
  method = c("welch", "wavelet"),
  relative = FALSE,
  assay_name = NULL,
  nperseg = 256L,
  boundary = c("inclusive", "partition")
)
```

## Arguments

- x:

  A PhysioExperiment object.

- bands:

  Named list of frequency bands. Each element should be c(low, high).
  Default includes standard EEG bands.

- method:

  Method: "welch" (PSD) or "wavelet".

- relative:

  If TRUE, divide each band by the sum across the requested bands within
  each channel. Zero total power gives zeros.

- assay_name:

  Name of the input assay. The default uses the first assay. Its
  sampling rate tag takes precedence over the main rate.

- nperseg:

  Welch segment length in samples (default 256, at least 3). Shorter
  recordings use their full length. Ignored for wavelets.

- boundary:

  With "inclusive" both endpoints count. With "partition"
  non-overlapping bands assign a shared endpoint to the band starting
  there. This matches EEG quantitative power for the same bands and
  Welch windows.

## Value

A `data.frame` with one row per channel and columns for the channel name
and power in each frequency band. If `relative = TRUE`, values represent
the proportion of total power.

## Details

Welch power is the sum of the one-sided spectral density in each band
multiplied by the frequency spacing in Hz, giving squared signal units.
Segments use a Hann window with 50 percent overlap rounded down. A bin
on a shared boundary contributes to both bands by default. Use the same
segment duration across sampling rates for comparable frequency
resolution, for example `nperseg = 2 * samplingRate(x)` for two seconds.
Wavelet power is the mean squared magnitude of the Morlet coefficients
over the selected frequencies and times. Empty wavelet bands return NA
and are excluded from the relative power denominator.

For a three-dimensional assay (time by channel by sample), Welch uses
the average waveform across samples and the wavelet method uses the
first sample. To obtain power for each sample, analyze each separately.

## References

Oppenheim, A.V. & Willsky, A.S. (1997). "Signals and Systems." 2nd ed.
Prentice Hall.

## See also

[`spectrogram()`](https://x-biosignal.github.io/PhysioAnalysis/reference/spectrogram.md)
for full time-frequency decomposition,
[`waveletTransform()`](https://x-biosignal.github.io/PhysioAnalysis/reference/waveletTransform.md)
for wavelet-based power,
[`fftSignals()`](https://x-biosignal.github.io/PhysioAnalysis/reference/fftSignals.md)
for raw FFT,
[`plotPSD()`](https://x-biosignal.github.io/PhysioAnalysis/reference/plotPSD.md)
for power spectral density visualization.

## Examples

``` r
pe <- PhysioExperiment(
  assays = list(raw = matrix(rnorm(2560), nrow = 256, ncol = 10)),
  colData = S4Vectors::DataFrame(label = paste0("Ch", 1:10)),
  samplingRate = 256
)

# Compute band power for standard EEG bands
bp <- bandPower(pe)
head(bp)
#>   channel      delta      theta      alpha       beta     gamma
#> 1     Ch1 0.05834715 0.04624460 0.02555233 0.11101998 0.4392125
#> 2     Ch2 0.02116564 0.01409393 0.05685884 0.20376474 0.5593013
#> 3     Ch3 0.04033103 0.01007837 0.01538094 0.18172863 0.6396738
#> 4     Ch4 0.01202950 0.05605040 0.04575043 0.10880683 0.5550231
#> 5     Ch5 0.03958326 0.09531850 0.02874965 0.07207095 0.6544251
#> 6     Ch6 0.06042356 0.07204888 0.14383959 0.17269528 0.4446339

# Compute relative band power
bp_rel <- bandPower(pe, relative = TRUE)

# Name the input explicitly when several assays are present
SummarizedExperiment::assay(pe, "scaled") <- SummarizedExperiment::assay(pe, "raw") / 2
bp_scaled <- bandPower(pe, assay_name = "scaled")
```
