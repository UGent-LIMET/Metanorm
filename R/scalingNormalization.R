#' Scale features by total ion current (TIC).
#'
#' @description Divides each sample column by its TIC.
#'
#' @param mat (numeric) Numerical matrix, columns containing samples, and rows
#'   containing compounds.
#' @param tic (numeric) Optional, observed TIC values, one per sample column in 
#'   column order. If `NULL`, estimate each sample's TIC by summing its observed
#'   feature values
#'
#' @returns A numerical matrix with TIC-scaled features.
#' @export
scaleTic <- function(mat, tic = NULL) {
  if (is.null(tic)) {
    tic <- colSums(mat, na.rm = TRUE)
  } else if (length(tic) != ncol(mat)) {
    stop("'tic' must contain one value per sample column")
  }
  sweep(mat, 2, tic, "/")
}

#' Scale feature areas by median intensity.
#'
#' @description Divides each sample column by the median of its observed
#'   feature areas.
#'
#' @param mat (numeric) Numerical matrix, columns containing samples, and rows
#'   containing compounds.
#'
#' @returns A numeric matrix with median-scaled features.
#' @export
scaleMedian <- function(mat) {
  medianFactors <- apply(mat, 2, median, na.rm = TRUE)
  sweep(mat, 2, medianFactors, "/")
}

#' Scale feature areas by probabilistic quotient normalization (PQN).
#'
#' @description First applies total ion current (TIC) scaling. The reference
#'   is the featurewise median of the TIC-scaled quality control (QC) samples.
#'   Each sample's TIC-scaled areas are divided by the median of its featurewise
#'   quotients relative to this reference. Note: PQN comes in different
#'   flavours, and does not always use QC samples for calculating the reference.
#'   Output may thus differ from other PQN implementations.
#'
#' @param type (character) Whether the sample is a QC (value 'QC') or not (any
#'   other value). PQN, unlike Metanorm, requires at least one QC.
#' @param tic (numeric) Optional, observed TIC values, one per sample column in 
#'   column order. If `NULL`, estimate each sample's TIC by summing its observed
#'   feature values
#'
#' @returns A numeric matrix of PQN-scaled features.
#' @export
scalePqn <- function(mat, type, tic = NULL) {
  if (missing(type) || !("QC" %in% type)) {
    stop("QC samples are required for PQN normalization")
  }
  if (length(type) != ncol(mat)) {
    stop(
      "'type' must contain one label per sample column for PQN normalization"
    )
  }

  ticAreas <- scaleTic(mat, tic = tic)
  qcRuns <- which(type == "QC")
  pqnReference <- apply(ticAreas[, qcRuns, drop = FALSE], 1, median, 
                        na.rm = TRUE)
  pqnFactors <- apply(sweep(ticAreas, 1, pqnReference, "/"), 2, median, 
                      na.rm = TRUE)
  sweep(ticAreas, 2, pqnFactors, "/")
}
