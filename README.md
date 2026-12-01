# 31P NMR spectral-quality and peak-detection audit (final revision)

Instrument: Bruker Fourier 80, 31P at 32.45 MHz. Samples: BYASSINE (TE buffer blank), F (phosphate-refed yeast extract, 2.5 h),
GS (Graham's salt), S (phosphate-starved yeast extract, 6 h), STMPYASSINE (sodium trimetaphosphate), STPYASSINE (sodium tripolyphosphate).

## Contents
| Path | Description |
|---|---|
| `run_p31_audit.py` | Master script: reruns the complete audit from raw Bruker data and checks reproducibility |
| `p31lib.py` | Custom NumPy Bruker reader (acqus/procs/fid/1r), raw-data extraction and MD5 integrity guard |
| `p31_pipeline.py` | FT, phase correction, conservative baseline correction, peak metrics, noise, SNR |
| `p31_audit_core.py`, `p31_audit_stats.py`, `p31_audit_terminal.py`, `p31_audit_exports.py`, `p31_audit_addenda.py` | Audit layers: non-overlapping noise windows with guard interval, matched-filter nulls, injection-recovery, -4 to -10 ppm region, metadata interpretation, template FWHM, false-positive rates |
| `p31_final_figures.py` | Figure 1 and Figures S1-S4 |
| `revised/*.csv` | 17 final result tables |
| `revised/figures/` | Figure 1, S1-S4 (SVG, PDF, 600 dpi PNG) |
| `revised/p31_final_QC_report.docx` | QC report with tables, figures and limitations |
| `revised/p31_final_methods_results.docx` / `.md` | Methods, Results, figure captions, Table S1 |
| `Uploads/F.zip` | Original raw Bruker data exactly as supplied (unmodified) |
| `requirements.txt` | Pinned package versions |

## Run
```
pip install -r requirements.txt
python run_p31_audit.py            # rerun + compare against existing revised/*.csv
python run_p31_audit.py --no-check # rerun only
```
Run from this folder. If `raw/` is absent, `Uploads/F.zip` is extracted to `raw/` automatically. Raw FIDs are verified
against MD5 checksums before any processing; the run stops if they do not match. Runtime is about 15 s.
The check writes `revised/p31_reproducibility_check.csv` (SHA-256 identity, then numeric tolerance 1e-9).

## Reporting conventions
- SNR (Python) = baseline-corrected peak height / noise SD; the MestReNova value for F (14.11) is reported separately as a software-derived value.
- Chemical shifts use the instrument-default scale (SR = 0 Hz) without independently validated referencing. Monte Carlo
  values describe peak-position precision, not absolute accuracy. Main text: F at approximately -22.29 ppm.
- Noise windows are non-overlapping and separated by a guard interval (not claimed to be fully independent).
- Error bars in Figure 1C show sensitivity to noise-region selection, not confidence intervals.
- Detection thresholds are simulation-based spectral thresholds, not validated concentration-based LODs. P-values are spectral, not biological.
- F is described as consistent with a condensed-phosphate environment. The SOLVENT=D2O parameter and 19F lock describe the instrument configuration, not confirmed sample composition; the pulse angle is not calibrated.
  
  **Solvent metadata clarification:** The phosphate reference standards were prepared in Milli-Q water without the addition of D₂O. The D₂O designation recorded in the Bruker acquisition metadata corresponds to the instrument software configuration and should not be interpreted as the experimentally confirmed sample solvent composition.

## Software note
nmrglue was not available in the analysis environment. The custom reader in `p31lib.py` was validated against the vendor (TopSpin) processed spectra (correlation >= 0.9995; see Figure S3).
