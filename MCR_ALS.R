# =============================================================================
# MCR-ALS for Time-Resolved Solid-State NMR Spectroscopy
# =============================================================================
#
# Description:
#   Implements Multivariate Curve Resolution – Alternating Least Squares
#   (MCR-ALS) to decompose a series of solid-state NMR spectra acquired at
#   successive time points into pure-component spectra and their corresponding
#   concentration (intensity) profiles over time.
#
#   The underlying bilinear model is:
#
#       D  ≈  C · S^T   (+  E)
#
#   where D  (n_time × n_freq) is the experimental data matrix,
#         C  (n_time × n_comp) contains the concentration profiles,
#         S^T (n_comp × n_freq) contains the pure-component spectra, and
#         E  is the residual matrix.
#
#   Non-negativity constraints are applied to both C and S at every iteration
#   using Non-Negative Least Squares (NNLS).  Initial spectral estimates are
#   taken from rows of D that correspond to time points where a single
#   component is expected to dominate (pure-variable initialisation).
#
# Input format:
#   A CSV file where the first column (header "t (h)") contains the chemical
#   shift axis (ppm) and each subsequent column contains an NMR spectrum
#   acquired at a specific time point (column header = time value in hours).
#
# Output:
#   - Four-panel diagnostic plots (raw spectra, baseline-corrected spectra,
#     SVD scores and loadings, MCR concentration profiles and resolved spectra)
#   - A tab-delimited text file with the concentration (kinetic) profiles
#   - A tab-delimited text file with the resolved pure-component spectra
#
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Package loading
# -----------------------------------------------------------------------------

library(minpack.lm)   # non-linear least-squares fitting utilities
library(svDialogs)    # cross-platform GUI dialogs for interactive input
library(readr)        # fast CSV import
library(mdatools)     # multivariate data-analysis toolbox
library(nnls)         # Non-Negative Least Squares solver


# -----------------------------------------------------------------------------
# 1. Data import
# -----------------------------------------------------------------------------

# Prompt the user for the input file path (supports .csv, .dat, etc.)
file_dialog  <- dlg_input(message = "Input file path", title = "Select input file")
file_path    <- gsub("\\\\", "//", file_dialog$res)   # normalise Windows separators
raw_data     <- read_csv(file_path)

# Extract the chemical shift axis (first column) and build the numeric matrix
chem_shift   <- raw_data$`t (h)`                      # chemical shift values (ppm)
data_matrix  <- as.matrix(raw_data)                   # full matrix including shift column

# Extract time-point labels from column headers (columns 2 onward)
time_points  <- colnames(data_matrix)[2:ncol(data_matrix)]
time_points  <- as.numeric(time_points)               # convert header strings to numbers


# -----------------------------------------------------------------------------
# 2. Visualisation of raw spectra
# -----------------------------------------------------------------------------

par(mfrow = c(2, 2))

# Panel 1 – raw stacked NMR spectra
plot(
  chem_shift, data_matrix[, 2],
  type = "l",
  ylim = c(min(data_matrix[, 2:ncol(data_matrix)]),
           max(data_matrix[, 2:ncol(data_matrix)])),
  main = "Raw NMR spectra",
  xlab = "Chemical shift (ppm)",
  ylab = "Intensity (a.u.)"
)
for (i in 3:ncol(data_matrix)) {
  lines(chem_shift, data_matrix[, i], col = i)
}


# -----------------------------------------------------------------------------
# 3. Linear baseline correction of the original data matrix
# -----------------------------------------------------------------------------
#
# A straight line is fitted between the first and the last point of each
# spectrum and subtracted.  This corrects for slowly varying, approximately
# linear baseline offsets that are common in solid-state NMR spectra.
#
# The line is defined by the two endpoints:
#   slope      = (y_last – y_first) / (x_last – x_first)
#   intercept  = y_first – slope * x_first
#
# where x represents the chemical shift axis.

x_first <- data_matrix[1,    1]          # first chemical shift value
x_last  <- data_matrix[nrow(data_matrix), 1]   # last  chemical shift value

for (col in 2:ncol(data_matrix)) {
  y_first <- data_matrix[1,    col]
  y_last  <- data_matrix[nrow(data_matrix), col]

  slope     <- (y_last - y_first) / (x_last - x_first)
  intercept <- y_first - slope * x_first

  data_matrix[, col] <- data_matrix[, col] - (slope * data_matrix[, 1] + intercept)
}

# Panel 2 – baseline-corrected stacked spectra
plot(
  chem_shift, data_matrix[, 2],
  type = "l",
  ylim = c(min(data_matrix[, 2:ncol(data_matrix)]),
           max(data_matrix[, 2:ncol(data_matrix)])),
  main = "Baseline-corrected NMR spectra",
  xlab = "Chemical shift (ppm)",
  ylab = "Intensity (a.u.)"
)
for (i in 3:ncol(data_matrix)) {
  lines(chem_shift, data_matrix[, i], col = i)
}
lines(c(-1000, 1000), c(0, 0), lty = 2)   # zero reference line


# -----------------------------------------------------------------------------
# 4. Mean-centring and secondary baseline correction
# -----------------------------------------------------------------------------
#
# Each spectrum is mean-centred (column mean subtracted) to remove systematic
# offsets before SVD analysis.  A second linear baseline correction is then
# applied to the mean-centred matrix using the same endpoint approach.

spectra_raw      <- data_matrix[, 2:ncol(data_matrix)]   # drop shift column
spectra_centered <- matrix(0, nrow(spectra_raw), ncol(spectra_raw))

for (i in 1:ncol(spectra_raw)) {
  spectra_centered[, i] <- spectra_raw[, i] - mean(spectra_raw[, i])
}

# Secondary linear baseline correction on mean-centred spectra
for (col in 1:ncol(spectra_centered)) {
  y_first_c <- spectra_centered[1,    col]
  y_last_c  <- spectra_centered[nrow(spectra_centered), col]

  slope_c     <- (y_last_c - y_first_c) / (x_last - x_first)
  intercept_c <- y_first_c - slope_c * x_first

  spectra_centered[, col] <- spectra_centered[, col] -
                              (slope_c * chem_shift + intercept_c)
}

# Panel 3 – mean-centred, baseline-corrected spectra
plot(
  chem_shift, spectra_centered[, 1],
  type = "l",
  ylim = c(min(spectra_centered), max(spectra_centered)),
  main = "Mean-centred spectra",
  xlab = "Chemical shift (ppm)",
  ylab = "Intensity (a.u.)"
)
for (i in 2:ncol(spectra_centered)) {
  lines(chem_shift, spectra_centered[, i], col = i)
}


# -----------------------------------------------------------------------------
# 5. Singular Value Decomposition (SVD) – rank estimation
# -----------------------------------------------------------------------------
#
# SVD is applied to the transposed mean-centred matrix ( n_time × n_freq ) to
# obtain the principal scores (time-domain) and loadings (spectral-domain).
# Inspection of the first few scores and loadings guides the selection of the
# number of chemically meaningful components.

D_centered <- t(spectra_centered)        # D_centered : n_time × n_freq
svd_result  <- svd(D_centered)

# Scores matrix:  Dt = U · diag(d),  rows = time points
scores   <- svd_result$u %*% diag(svd_result$d)   # n_time × n_singular_values
loadings <- svd_result$v                            # n_freq  × n_singular_values

# Panel 4 – first two SVD scores and loadings
par(mfrow = c(1, 2))

matplot(
  chem_shift, loadings[, 1:2],
  type = "l", lwd = 2,
  main = "SVD: 1st and 2nd spectral loadings",
  ylab = "Intensity (a.u.)",
  xlab = "Chemical shift (ppm)"
)

matplot(
  time_points, scores[, 1:2],
  type = "l", lwd = 2,
  main = "SVD: 1st and 2nd time-domain scores",
  ylab = "Score (a.u.)",
  xlab = "Time (h)"
)


# -----------------------------------------------------------------------------
# 6. Component selection and data reconstruction
# -----------------------------------------------------------------------------
#
# The user selects the number of components (n_components) to retain.  The
# data matrix is reconstructed from the truncated SVD to remove noise
# associated with minor singular values.

n_components_dialog <- dlg_input(
  message = "Number of MCR components",
  title   = "Component selection"
)
n_components <- as.integer(n_components_dialog$res)

# Truncated reconstruction: D_trunc ≈ D (noise filtered)
D_trunc <- scores[, 1:n_components] %*% t(loadings[, 1:n_components])

par(mfrow = c(1, 2))
image(D_trunc, col = hcl.colors(100, "Viridis", rev = FALSE),
      axes = FALSE, main = "Reconstructed data matrix (truncated SVD)")
image(D_centered, col = hcl.colors(1000, "Viridis", rev = FALSE),
      axes = FALSE, main = "Experimental data matrix")

cat(sprintf("Reconstruction SSE (truncated vs. full): %.4f\n",
            sum((D_trunc - D_centered)^2)))

D <- D_trunc   # D is the working data matrix for MCR-ALS


# -----------------------------------------------------------------------------
# 7. Initial spectral estimates (pure-variable initialisation)
# -----------------------------------------------------------------------------
#
# Rows of D corresponding to time points where a single crystalline form is
# expected to predominate serve as initial estimates for the pure-component
# spectra.  The user inspects a subset of spectra (time indices 9–15 by
# default) and selects the row index that best represents the initial pure
# component 1.  The spectrum at the final time point is used as the initial
# estimate for component 2 (if n_components > 1).
#
# Adjust the candidate indices below if your dataset has a different structure.

candidate_idx <- 9:15   # indices of candidate "early-time" spectra to inspect

par(mfrow = c(1, 1))
matplot(
  chem_shift, t(D[candidate_idx, ]),
  type = "l", lwd = 2,
  xlim = c(32, 35), ylim = c(0.1, 0.3),
  main = sprintf("Candidate initial spectra (rows %d–%d)",
                 min(candidate_idx), max(candidate_idx)),
  xlab = "Chemical shift (ppm)",
  ylab = "Intensity (a.u.)"
)
legend("topright",
       legend = paste("row", candidate_idx),
       col    = seq_along(candidate_idx),
       lty    = 1, cex = 0.7)

init_dialog     <- dlg_input(
  message = paste("Initial spectrum index for component 1\n",
                  "(choose from rows:", paste(candidate_idx, collapse = " – "), ")"),
  title   = "Initial spectral estimate"
)
init_spectrum_idx <- as.integer(init_dialog$res)

# Build the initial S matrix ( n_components × n_freq )
S_init <- matrix(0, nrow = n_components, ncol = length(chem_shift))
S_ref  <- matrix(0, nrow = n_components, ncol = length(chem_shift))

if (n_components > 1) {
  S_ref[1, ] <- D[init_spectrum_idx, ]
  S_ref[2, ] <- D[nrow(D), ]           # last time point as component-2 estimate
} else {
  S_ref[1, ] <- D[nrow(D), ]           # last time point as single-component estimate
}

S_init <- S_ref

# Plot the initial spectral estimates
matplot(
  chem_shift, t(S_ref),
  type = "l", lwd = 2,
  main = "Initial pure-component spectral estimates",
  ylab = "Intensity (a.u.)",
  xlab = "Chemical shift (ppm)"
)


# -----------------------------------------------------------------------------
# 8. MCR-ALS iteration
# -----------------------------------------------------------------------------
#
# The ALS loop alternates between two NNLS steps until convergence:
#
#   (a) Given S_est, solve for C:   C^T  =  NNLS( S_est^T,  D^T )
#   (b) Given C,     solve for S:   S    =  NNLS( C,        D   )
#
# Convergence is declared when the change in the sum of squared residuals
# (SSE) between successive iterations falls below `tolerance`.

max_iter  <- 50       # maximum number of ALS iterations
tolerance <- 1e-6     # SSE convergence criterion

sse_history <- numeric(max_iter)   # stores SSE at each iteration

# Helper: solve the system  A · X = B  column-by-column under non-negativity
solve_nnls <- function(A, B) {
  X <- matrix(0, nrow = ncol(A), ncol = ncol(B))
  for (j in 1:ncol(B)) {
    X[, j] <- nnls(A, B[, j])$x
  }
  return(X)
}

S_est <- S_init   # initialise with pure-variable estimates

cat("Starting MCR-ALS optimisation...\n")

for (iter in 1:max_iter) {

  # Step (a): update concentration profiles (non-negativity constrained)
  C_est <- t(solve_nnls(t(S_est), t(D)))   # n_time × n_components

  # Step (b): update pure-component spectra (non-negativity constrained)
  S_est <- solve_nnls(C_est, D)             # n_components × n_freq

  # Evaluate fit
  D_calc   <- C_est %*% S_est
  residuals <- D - D_calc
  sse       <- sum(residuals^2)
  sse_history[iter] <- sse

  cat(sprintf("  Iteration %3d | SSE = %.6f\n", iter, sse))

  # Check convergence
  if (iter > 1) {
    delta <- abs(sse_history[iter - 1] - sse_history[iter])
    if (delta < tolerance) {
      cat(sprintf("Converged at iteration %d (ΔSSE = %.2e < %.2e)\n",
                  iter, delta, tolerance))
      sse_history <- sse_history[1:iter]
      break
    }
  }
}


# -----------------------------------------------------------------------------
# 9. Results visualisation
# -----------------------------------------------------------------------------

par(mfrow = c(2, 2))

# Panel 1 – raw MCR concentration profiles
matplot(
  time_points, C_est,
  type = "l", lwd = 2, lty = 2,
  main = "MCR concentration profiles (unscaled)",
  ylab = "Concentration (a.u.)",
  xlab = "Time (h)"
)

# Scaling: multiply each profile by the maximum intensity of the corresponding
# reference spectrum.  This brings concentrations into units proportional to
# actual NMR signal intensity before HPDEC correction.
C_scaled        <- matrix(0, nrow(C_est), ncol(C_est))
C_scaled[, 1]   <- max(S_ref[1, ]) * C_est[, 1]
if (n_components > 1) {
  C_scaled[, 2] <- max(S_ref[2, ]) * C_est[, 2]
}

# HPDEC scaling factor: corrects for differences in 1H–13C cross-polarisation
# efficiency between crystalline forms; obtained from a separate HPDEC
# quantitative experiment on the same sample.
hpdec_dialog <- dlg_input(
  message = paste("HPDEC scaling factor\n(file:", file_path, ")"),
  title   = "HPDEC factor"
)
hpdec_factor <- as.numeric(hpdec_dialog$res)
C_scaled     <- C_scaled * hpdec_factor

# Panel 2 – HPDEC-scaled concentration profiles
matplot(
  time_points, C_scaled,
  type = "l", lwd = 2, lty = 2,
  main = "MCR concentration profiles (HPDEC-scaled)",
  ylab = "Concentration (a.u.)",
  xlab = "Time (h)"
)

# Panel 3 – reference (initial) spectra
matplot(
  chem_shift, t(S_ref),
  type = "l", lwd = 2,
  main = "Reference pure-component spectra",
  ylab = "Intensity (a.u.)",
  xlab = "Chemical shift (ppm)"
)

# Panel 4 – MCR-resolved spectra
matplot(
  chem_shift, t(S_est),
  type = "l", lwd = 2, lty = 2,
  main = "MCR-resolved pure-component spectra",
  ylab = "Intensity (a.u.)",
  xlab = "Chemical shift (ppm)"
)


# -----------------------------------------------------------------------------
# 10. Spectral similarity (R²) between MCR-resolved and reference spectra
# -----------------------------------------------------------------------------
#
# The squared cosine similarity between each resolved spectrum and its
# reference counterpart is computed as a quality-of-fit metric:
#
#   R²_k = ( S_k · S_ref_k )² / ( ||S_k||² · ||S_ref_k||² )
#
# A value of 1 indicates perfect spectral agreement.

S_resolved <- t(S_est)     # n_freq × n_components
S_ref_T    <- t(S_ref)     # n_freq × n_components

spectral_r2 <- numeric(n_components)
for (k in 1:n_components) {
  dot_product  <- as.numeric(t(S_resolved[, k]) %*% S_ref_T[, k])
  norm_resolved <- sqrt(as.numeric(t(S_resolved[, k]) %*% S_resolved[, k]))
  norm_ref      <- sqrt(as.numeric(t(S_ref_T[, k]) %*% S_ref_T[, k]))
  spectral_r2[k] <- (dot_product / (norm_resolved * norm_ref))^2
}

cat("\nSpectral similarity (R²) between MCR-resolved and reference spectra:\n")
for (k in 1:n_components) {
  cat(sprintf("  Component %d: R² = %.6f\n", k, spectral_r2[k]))
}


# -----------------------------------------------------------------------------
# 11. Optional stop – inspect results before export
# -----------------------------------------------------------------------------

stop_dialog <- dlg_input(
  message = "Proceed to file export? (y/n)",
  title   = "Export results"
)
if (tolower(stop_dialog$res) == "n") {
  stop("Script stopped by user before file export.")
}


# -----------------------------------------------------------------------------
# 12. Export – concentration (kinetic) profiles
# -----------------------------------------------------------------------------

kinetics_output <- data.frame(
  time_h   = time_points,
  C_scaled,
  r_squared = matrix(spectral_r2, nrow = nrow(C_scaled), ncol = n_components,
                     byrow = TRUE)
)

export_kinetics_dialog  <- dlg_input(message = "Output path for kinetic profiles")
export_kinetics_path    <- gsub("\\\\", "//", export_kinetics_dialog$res)
write.table(kinetics_output, export_kinetics_path, row.names = FALSE)
cat(sprintf("Kinetic profiles saved to: %s\n", export_kinetics_path))


# -----------------------------------------------------------------------------
# 13. Export – MCR-resolved pure-component spectra
# -----------------------------------------------------------------------------

spectra_output <- data.frame(
  chem_shift_ppm = chem_shift,
  t(S_est)
)

export_spectra_dialog <- dlg_input(message = "Output path for MCR-resolved spectra")
export_spectra_path   <- gsub("\\\\", "//", export_spectra_dialog$res)
write.table(spectra_output, export_spectra_path, row.names = FALSE)
cat(sprintf("Resolved spectra saved to: %s\n", export_spectra_path))
