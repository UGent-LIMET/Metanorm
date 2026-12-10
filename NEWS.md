# Metanorm 0.11.2 (10-DEC-2026)

- Added optional samplewise scaling before model fitting in `metanorm()`.
  Set `scale` to `"tic"` for total ion current (TIC), `"median"` for median, or
  `"pqn"` for probabilistic quotient normalization (PQN). Default `scale = NULL` 
  skips scaling.
- `scaleTic()`, `scaleMedian()`, and `scalePqn()` can also be called directly.
- Setting `model = NULL` performs scaling alone. As this is not Metanorm's core
  functionality, it then warns that drift and batch effect fitting and 
  correction were skipped.
- PQN comes in several flavors, but here uses the featurewise median of 
  TIC-scaled quality control (QC) samples as its reference.
- Constant features now bypass model fitting, including missing values.

# Metanorm 0.11.1 (09-DEC-2026)

- Improved handling for unavailable QC-sample comparisons in rGAM/tGAM models.
- Added feature-batch `sampleOnlyFit` attributes for rGAM/tGAM output, allowing 
  inspection of when a sample-only or joint QC/sample model was used (when 
  parameter `QCcheck = TRUE`).
- Added feature-batch `insufficientObservations`attributes for rGAM/tGAM output,
  allowing inspection of when too many NA values occured in a batch for a given
  feature to support normalization. Considering pre-filtering remains 
  recommended.

# Metanorm 0.11.0 (18-Nov-2026)

- `metanorm()` accepts numeric matrices and data frames, checks for and rejects
  non-numeric input.
- Row and column names are preserved in the normalized matrix.
- A message identifies feature rows for which normalization introduces
  additional missing values (this behavior was introduced in 0.10.0).
- Added README guidance for using `metanorm()` with xcms's `featureValues()`.
- Added NEWS.md.
- Refined code formatting for readability (80 character lines, indentation 
  etc.).
- Refactoring of the main normalization function (`metanormWorker`): use 
  normalization method-specific functions.
- Fixed an inconsistency with basis dimension adjustment when few observations
  are present (introduced in 0.10.0), that differed between batchwise vs. single
  batch or cross-batch (single model with multiple batches) tGAM model fitting.
- Fixed a bug where with very few (<= 3) sample observations, and where QCs 
  differed from samples (i.e., QCcheck = TRUE), prediction still occured using a
  fitted tGAM QC and sample model.

# Metanorm 0.10.2 (08-Jul-2026)

- Fixed batchwise missing data handling that could introduce excessive missing 
  values during batchwise normalization.
- Rounding automatically selected batch basis dimensions to valid values 
  (integers).
- Reuse plotting symbols when plotting more than 25 batches.

# Metanorm 0.10.1 (08-Jul-2026)

- Fixed batchwise rGAM and tGAM normalization for features containing many 
  missing values.

# Metanorm 0.10.0 (10-Jun-2026)

- Add automatic feature- and batch-level adjustment of GAM basis dimensions 
  depending on the available number of observations for a given feature.
- Limit batch basis dimensions relative to the number of observations to
  possibly reduce overfitting.

# Metanorm 0.9.1 (01-Apr-2026)

- Improved parallel execution by using load balanced parallel list application.
- Fixed a plotting argument typo that appeared only when displaying a progress 
  bar.

# Metanorm 0.9.0 (25-Sep-2025)

- Initial public package release.
- Added parallel feature-wise normalization, diagnostic plots and example data.
