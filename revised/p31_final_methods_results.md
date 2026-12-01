# Methods, Results and figure captions

## Methods

### Data and integrity control
Raw Bruker ³¹P data sets (BYASSINE/1, TE buffer blank; F/3, phosphate-refed yeast extract, 2.5 h; GS/1, Graham's salt; S/1, phosphate-starved yeast extract, 6 h; STMPYASSINE/1, sodium trimetaphosphate; STPYASSINE/1, sodium tripolyphosphate) were acquired on a Bruker Fourier 80 benchtop spectrometer (³¹P, SFO1 = 32.4530 MHz) with the pulse program zgpg30 and WALTZ-16 ¹H decoupling (NS = 200, DS = 4, D1 = 2.0 s, SW = 13 157.9 Hz, AQ = 0.311 s, 4096 complex points, RG = 1 for all spectra). Original files were not modified. Before every analysis the MD5 checksum of each raw FID was compared with the value recorded during the original audit; the pipeline stops on any mismatch. A previously corrupted working copy (¹H data placed in ³¹P folders) was quarantined and the data were re-extracted from the original archive.

### Acquisition metadata interpretation
The Bruker SOLVENT parameter is set to D2O in all data sets. This is a software parameter selected by the operator and is not treated as evidence that D₂O is present in the samples; sample composition is not documented in the data set. The lock nucleus is recorded as ¹⁹F (LOCNUC); this is reported as the instrument lock configuration, and lock stability was not independently verified. The recorded pulse duration (P1 = 12 µs at PLW1 = 6.25 W; P0 = P1/3 nominally corresponding to 30°) is reported as a recorded parameter; no nutation or 90° calibration is present in the data, so the actual flip angle is unverified. The temperature value (298 K) is a set-point, not a calibrated sample temperature.

### Spectral reconstruction
FIDs were read with a NumPy-based Bruker reader (JCAMP-DX parameter parsing and binary FID decoding; byte order and data type taken from acqus), corrected for the digital-filter group delay (GRPDLY), apodized with 1.0 Hz exponential line broadening, zero-filled to 32 768 points and Fourier transformed. Zero- and first-order phases were initialized from the vendor values and refined per spectrum; baseline correction was conservative (low-order polynomial fitted to signal-free regions only). The reconstruction was compared with the vendor-processed TopSpin spectrum (1r): interior-region correlation ≥ 0.9995 for all six spectra and RMS residual ≤ 0.013 of the vendor noise level (Figure S3).

### Chemical-shift scale
Chemical shifts are reported on the instrument-default scale (SR = 0 Hz). No internal or external ³¹P reference (e.g. 85% H₃PO₄) was recorded with these data, so absolute chemical-shift accuracy is not established. Statistical peak-position precision was estimated by Monte Carlo re-sampling of the measured noise and is reported separately from accuracy; the digital resolution after zero-filling is 0.0124 ppm.

### Noise, SNR and peak parameters
The primary noise standard deviation was computed from pooled signal-free regions +60 to +20 ppm and −40 to −80 ppm. SNR was defined as baseline-corrected peak height divided by the noise standard deviation. A TopSpin-style value (height divided by twice the noise SD) is also reported. The MestReNova SNR of 14.11 for F, supplied by the user, is reported separately as a software-derived value; its definition and noise region could not be established from the data, so it was not recomputed. Sensitivity to the choice of noise region was assessed with seven alternative signal-free regions (single, narrow, local −26 to −34 ppm and wide +150 to +20 / −35 to −150 ppm). One additional region (+12 to +6 ppm) was excluded from the figure because it may not be signal-free in F. FWHM was obtained by interpolation at half height; peak area (±0.2 ppm window) is reported only where integration-window dependence was < 5%.

### Matched-filter detection test
Detection in a target region was tested with a matched filter whose kernel is a fixed Lorentzian template of 3.27 Hz FWHM (F-like linewidth, achieved FWHM 3.267 Hz, 81 points). The template is fixed for all tests while the injected linewidth varies in simulations. Null distributions of the regional maximum filter output were built from noise windows of 242 points that do not overlap and are separated by a guard interval of 60 points, which exceeds the kernel half-width (40 points) plus the measured noise autocorrelation length (12–21 points). The lag-1 correlation of successive window maxima was 0.046 (95% CI −0.054 to 0.146; N = 384). Windows are therefore described as non-overlapping with a guard interval; full statistical independence is not claimed. A parallel null was built from 300 synthetic white-noise spectra processed identically (24 000 windows). Empirical p-values are reported with exact (Clopper–Pearson) 95% intervals. They describe spectral detection only and carry no biological meaning.

### Injection–recovery simulations
Synthetic Lorentzian lines were injected into experimental noise windows from the extended null set (all six spectra, N = 384 windows, or S + TE blank only, N = 128) at heights of 0–9 noise SD. Conditions tested: linewidths 3.27, 6.51 and 12.98 Hz (achieved FWHM verified for every template), random, 0° and 90° phase errors, and uniform versus centred positions. Detection probabilities are given with 95% Wilson intervals; 50% and 95% detection heights (A50, A95) with bootstrap intervals. These are simulation-based spectral detection thresholds in noise-SD units, not validated concentration-based limits of detection.

### Software
Python 3.12 with NumPy, SciPy, pandas and Matplotlib; the master script run_p31_audit.py regenerates all tables and figures from the raw data and checks byte-level reproducibility of every output table.

## Results

### Spectral quality and reconstruction
All six ³¹P data sets were acquired with identical parameters and receiver gain, and their raw FIDs matched the audit checksums. The Python reconstruction reproduced the vendor spectra (interior correlation ≥ 0.9995; Figure S3).

### F, S and TE blank in the condensed-phosphate region
F shows a single resolved signal at approximately −22.29 ppm on the instrument-default (unreferenced) chemical-shift scale (Figure 1A,B). Its height corresponds to an SNR of 31.8 (height / noise SD; range 31.2–32.5 across seven alternative signal-free noise regions; Figure 1C), with FWHM 3.27 ± 0.11 Hz. The matched-filter test gave p = 0.0026 (95% CI 0.00007–0.014) against the experimental noise null and p = 4×10⁻⁵ against the synthetic null. The lower experimental p-value is bounded by the number of null windows (N = 384). The MestReNova-reported SNR for this spectrum is 14.11. It is retained as a separately reported software value with a different, unestablished definition and is not directly comparable with the Python value. The signal is consistent with a condensed-phosphate environment. Its chemical identity and chain length cannot be determined from these data. No signal was detected between −20.5 and −23.5 ppm in S (matched-filter p = 0.89) or in the TE buffer blank (p = 0.92); neither spectrum exceeded the ±3σ or ±5σ levels in that region. The TE buffer blank is a buffer-only control, not an extraction blank.

### Detection sensitivity
Injection–recovery simulations into experimental noise gave a 95% detection height of 5.30 noise SD (95% CI 5.03–5.49) for an F-like 3.27 Hz line with random phase and position. For S and TE-blank noise only, the value was 5.06 SD (4.85–5.39). Broader lines required lower heights with the fixed 3.27 Hz template: 4.00 SD (3.88–4.17) at 6.51 Hz and 3.27 SD (3.13–3.35) at 12.98 Hz. Phase errors changed A95 by less than 0.3 SD (4.99–5.19 SD for centred lines). The empirical false-positive rate at the decision threshold was 3.9% (95% CI 2.2–6.4%; 15/384 windows), consistent with the nominal 5%. These values are simulation-based spectral detection thresholds. They do not establish concentration limits for S, and the absence of a detected signal in S does not by itself establish the absence of condensed phosphate in the sample.

### Reference compounds
Graham's salt showed a principal signal at −21.57 ppm (SNR 12.1, FWHM 2.80 Hz), sodium trimetaphosphate at −21.27 ppm (SNR 20.9, FWHM 2.57 Hz), and sodium tripolyphosphate two lines at −5.61 ppm (SNR 6.8) and −6.24 ppm (SNR 5.2) (Figure S1). The tentative STP signal near −14.03 ppm was not detected (local maximum 2.7 noise SD). F additionally contains a minor signal at +1.24 ppm (SNR 6.7).

### Terminal-phosphate region (−4 to −10 ppm)
A targeted analysis of −4 to −10 ppm detected no signal in F (p = 0.72), S (p = 0.76), Graham's salt (p = 0.34) or the TE buffer blank (p = 0.29); local maxima were ≤ 3.3 noise SD (Figure S4). In the positive control STP, the −5.61 ppm line was detected in the same test (p = 0.005). The data therefore do not support a resolved terminal/internal phosphate pair in F, and no chain-length estimate is possible.

### Chemical-shift precision versus accuracy
Monte Carlo position precision for the F main signal was ±0.0016 ppm (±0.05 Hz), below the digital resolution (0.0124 ppm). This precision describes only the reproducibility of the peak position under the measured noise. Absolute accuracy is not established, because no reference was recorded (SR = 0 Hz), and the unknown systematic offset may exceed the statistical precision. Full-precision values are given in Table S-shift.

## Figure captions

**Figure 1.** ³¹P NMR spectra (32.45 MHz, ¹H-decoupled, NS = 200) on the instrument-default chemical-shift scale without independently validated referencing. (A) Stacked spectra of the TE buffer blank, S (phosphate-starved, 6 h), F (phosphate-refed, 2.5 h), Graham's salt and sodium trimetaphosphate, +10 to −30 ppm. Each spectrum is divided by its own noise standard deviation (pooled +60 to +20 and −40 to −80 ppm) and offset by 40 noise SD; scale bar, 10 SD. (B) F, S and TE blank, −18 to −27 ppm, on a common noise-normalized vertical scale. Dashed and dotted lines mark ±3σ and ±5σ. These are pointwise reference levels and not the simulation-derived matched-filter threshold. (C) SNR (baseline-corrected peak height / noise SD) of the principal detected signals. Error bars show sensitivity to noise-region selection (range over seven signal-free noise regions); they are not confidence intervals. The software-reported MestReNova SNR (14.11 for F) uses a different convention and is given in Table S1.

**Figure S1.** Sodium tripolyphosphate. (A) Full spectrum, +10 to −30 ppm, noise-normalized. (B) Expansion of −2 to −17 ppm showing the lines at −5.61 and −6.24 ppm with SNR; 3σ and 5σ levels shown. No signal is detected at the tentative −14.03 ppm position (local maximum 2.7 SD).

**Figure S2.** Simulation-based spectral detection probability from injection–recovery into experimental noise windows that do not overlap and are separated by a guard interval. Shaded bands show 95% Wilson intervals. The matched-filter kernel is fixed (FWHM 3.27 Hz) while the injected linewidth varies; legend values are measured FWHM of the injected templates. (A) Linewidth and noise pool. (B) Phase error (centred lines). These are not concentration-based limits of detection.

**Figure S3.** Reconstruction quality control for F. (A) Vendor-processed TopSpin spectrum (1r, grey) and Python reconstruction (orange), noise-normalized. (B) Residual in noise-SD units.

**Figure S4.** Targeted analysis of the terminal-phosphate region (−4 to −10 ppm, shaded) for F, S, Graham's salt and the TE buffer blank on a common noise-normalized scale with ±3σ and ±5σ levels. Matched-filter p-values describe spectral detection only.
