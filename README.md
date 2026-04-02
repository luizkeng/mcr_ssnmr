[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19390351.svg)](https://doi.org/10.5281/zenodo.19390351)


# MCR-ALS for Solid-State NMR Spectroscopy Data

This repository contains an R implementation of **Multivariate Curve Resolution – Alternating Least Squares (MCR-ALS)** applied to solid-state NMR data.  The script resolves a series of mixture spectra into pure-component spectra and their corresponding concentration (kinetic) profiles, enabling quantitative tracking of solid-state transformations such as polymorphic conversions or crystallisation processes.

---

## Method overview

MCR-ALS decomposes an experimental data matrix **D** (time points × spectral points) according to the bilinear model:

```
D  ≈  C · Sᵀ  +  E
```

where **C** (time × components) contains the concentration profiles, **Sᵀ** (components × spectral points) contains the pure-component spectra, and **E** is the matrix of residuals.  The algorithm alternates between two Non-Negative Least Squares (NNLS) steps — one to update **C** and one to update **S** — until convergence.  Non-negativity constraints are applied at every iteration, which is physically appropriate for NMR signal intensities and molar fractions.

Initial spectral estimates are obtained from rows of **D** that correspond to time points where a single component is expected to dominate (pure-variable initialisation).

---

## Requirements

R (≥ 4.0) with the following packages:

```r
install.packages(c("nnls", "mdatools", "minpack.lm", "svDialogs", "readr"))
```

---

## Input data format

A comma-separated (CSV) file with:

- **First column** — chemical shift axis in ppm; column header must be `t (h)`.
- **Subsequent columns** — one NMR spectrum per time point; column headers are the corresponding time values (numeric, in hours).

Example layout:

| t (h) | 0 | 2 | 4 | … |
|-------|---|---|---|---|
| 35.2  | 0.12 | 0.15 | 0.18 | … |
| 35.0  | 0.20 | 0.22 | 0.25 | … |
| …     | …    | …    | …    | … |

---

## Usage

1. Open R or RStudio.
2. Source the script:
   ```r
   source("MCR_ALS.R")
   ```
3. Follow the interactive dialogs:
   | Dialog | Input |
   |---|---|
   | Input file path | Full path to the CSV file |
   | Number of MCR components | Integer (inspect SVD plots to decide) |
   | Initial spectrum index | Row index of a "pure" early-time spectrum |
   | HPDEC scaling factor | Numeric factor from a quantitative HPDEC experiment |
   | Output path – kinetic profiles | Destination for the concentration table |
   | Output path – resolved spectra | Destination for the pure-component spectra table |

---

## Processing pipeline

1. **Import** — CSV file read; chemical shift axis and time-point labels extracted.
2. **Linear baseline correction** — a straight line fitted between the first and last spectral point is subtracted from each spectrum.
3. **Mean-centring** — the column mean is subtracted from each spectrum; a second baseline correction is applied to the mean-centred matrix.
4. **SVD analysis** — Singular Value Decomposition of the processed data matrix; the first few scores and loadings are plotted to guide component selection.
5. **Truncated reconstruction** — the data matrix is reconstructed from the selected number of singular values to suppress noise.
6. **MCR-ALS optimisation** — iterative NNLS updates of **C** and **S** until convergence (ΔSSE < 10⁻⁶ or 50 iterations).
7. **HPDEC scaling** — concentration profiles are scaled by the maximum intensity of the reference spectrum and by a user-supplied HPDEC correction factor.
8. **Quality assessment** — squared cosine similarity (R²) between each MCR-resolved spectrum and the corresponding reference spectrum is reported.
9. **Export** — concentration profiles and resolved spectra are written to tab-delimited text files.

---

## Output files

### Kinetic profiles table
Columns: `time_h`, one column per component (`C_scaled`), one R² column per component.

### Resolved spectra table
Columns: `chem_shift_ppm`, one column per component.

---

## Reference

de Juan, A.; Jaumot, J.; Tauler, R. (2014).
Multivariate Curve Resolution (MCR). Solving the mixture analysis problem.
*Analytical Methods*, **6**, 4964–4976.
https://doi.org/10.1039/c4ay00571f

Felten, J.; Hall, H.; Jaumot, J.; Tauler, R.; de Juan, A.; Gorzsás, A. (2015).
Vibrational spectroscopic image analysis of biological material using multivariate
curve resolution–alternating least squares (MCR-ALS).
*Nature Protocols*, **10**, 217–240.
https://doi.org/10.1038/nprot.2015.008
