#' Fit a generalized additive model for normalization.
#'
#' @param formula (formula) Model formula passed to `mgcv::gam`.
#' @param data (data.frame) Complete observations used for fitting the model.
#' @param weights (numeric) Optional observation weights.
#' @param model (character) Generalized additive model to fit. Either 'tGAM', a
#'   scaled-t model, or 'rGAM', a robust Gaussian model.
#'
#' @returns A fitted generalized additive model.
#'
#' @importFrom mgcv gam
#' @importFrom mgcv scat
fitGam <- function(formula, data, weights = NULL,
                   model = c("tGAM", "rGAM")){

  model <- match.arg(model)

  arguments <- list(
    formula = formula,
    data = data,
    method = "REML"
  )

  if(!is.null(weights)){
    arguments$weights <- weights
  } else {
    # default weights needed for rGAM
    weights <- rep(1, nrow(data))  
  }

  if(model == "tGAM"){
    # use the scaled-t family for tGAM normalization
    arguments$family <- mgcv::scat()
  }

  # fit the initial model
  fit <- do.call(mgcv::gam, arguments)

  if(model == "rGAM"){
    # calculate robust weights from the initial model residuals
    estimatedWeights <- calcWeights(fit$residuals)
    arguments$weights <- estimatedWeights*weights

    # weights may be mostly 0 for very messy data, causing the fit to
    #   fail, use a try, the initial fit is retained in case of fit failure
    try({
      fit <- do.call(mgcv::gam, arguments)
    }, silent = TRUE)
  }

  return(fit)
}

#' Compare pooled and sample-type-specific drift fits.
#'
#' @param pooledFit Fitted pooled generalized additive model, used directly
#'   for the robust Gaussian comparison.
#' @param pooledFormula Formula for the pooled model, used to refit the
#'   scaled-t model without observation weights.
#' @param separateFormula Formula for the model with separate drift trends
#'   for quality-control and study samples.
#' @param fitData Data frame of complete observations used by both models,
#'   including the fitting weights for the robust Gaussian comparison.
#' @param basis Numeric basis dimension passed to the separate scaled-t fit
#'   in its own R process.
#' @param model Character string specifying the scaled-t (`"tGAM"`) or robust
#'   Gaussian (`"rGAM"`) generalized additive model.
#'
#' @returns A numeric p-value from the chi-squared analysis of deviance, or
#'   `NA` if the comparison cannot be calculated.
#' @noRd
qcComparisonPValue <- function(pooledFit, pooledFormula, separateFormula,
                               fitData, basis, model) {
  tryCatch({
    if (model == "tGAM") {
      # The comparison uses unweighted fits and isolates the separate model
      # in another R process in case the scaled-t solver fails.
      pooledFit <- fitGam(pooledFormula, fitData, model = model)
      environment(separateFormula) <- baseenv()
      separateFit <- callr::r(
        function(formula, fitData, basis) {
          environment(formula) <- environment()
          mgcv::gam(formula, data = fitData, method = "REML",
                    family = mgcv::scat())
        },
        args = list(formula = separateFormula, fitData = fitData, basis = basis)
      )
    } else {
      separateFit <- fitGam(separateFormula, fitData, fitData$weights, model)
    }
    comparison <- anova(pooledFit, separateFit, test = "Chisq")
    as.numeric(comparison$`Pr(>Chi)`)[2]
  }, error = function(e) NA)
}

#' Count observations with nonzero fitting weights by batch.
#'
#' @param fitData (data.frame) Fitting observations with `batch` and `weights` 
#'   columns.
#' @param batches (character) Vector of batch labels to count, in output order.
#'
#' @returns An integer vector with one count per requested batch. Batches
#'   with no nonzero-weight observations have a count of zero.
#' @noRd
fitCounts <- function(fitData, batches) {
  tabulate(match(fitData$batch[fitData$weights != 0], batches), length(batches))
}

#' Normalize one feature using a generalized additive model.
#'
#' @description Fits injection-order drift and, when requested, compares
#'   quality control (QC) and study-sample trends. A significant or unavailable
#'   comparison triggers a 'study-sample only' refit where enough data are
#'   available.
#'
#' @param dat (data.frame) All injections for the feature, including
#'   intensities, injection order, batch, sample type and weights.
#' @param fitData (data.frame) Complete observations eligible for model
#'   fitting. It can contain only QC observations for a QC only fit.
#' @param singleFit (logical) If `TRUE`, fit a single model across the eligible
#'   batches. If `FALSE`, fit each batch separately.
#' @param qcCheck (logical) Whether to compare the QC and study-sample trends.
#' @param qcCutoff (numeric) p-value threshold below which the comparison
#'   triggers a study-sample-only refit.
#' @param keepScale (logical) If `TRUE`, subtract the fitted drift and add
#'   back the mean observed intensity. If `FALSE`, divide by the fitted
#'   intensity.
#' @param k (numeric) Maximum basis dimension for the smooth terms. The
#'   dimension can be reduced when fewer observations are available.
#' @param model (character) String specifying the scaled-t (`"tGAM"`) or robust
#'   Gaussian (`"rGAM"`) generalized additive model.
#'
#' @returns A list with numeric vectors `normVal` and `predVals` in injection
#'   order and named logical vectors `sampleOnlyFit` and
#'   `insufficientObservations` by batch. The first flag indicates a successful
#'   'study-sample only' fit. The second indicates a fit skipped for 
#'   insufficient observations.
#' @noRd
normalizeGam <- function(dat, fitData, singleFit, qcCheck, qcCutoff,
                         keepScale, k, model) {
  batchNames <- levels(dat$batch)
  fitGroups <- if (singleFit) list(batchNames) else as.list(batchNames)
  predVals <- rep(NA, nrow(dat))
  sampleOnlyFit <- setNames(rep(FALSE, length(batchNames)), batchNames)
  insufficientObservations <- setNames(rep(TRUE, length(batchNames)), 
                                       batchNames)

  for (batches in fitGroups) {
    counts <- fitCounts(fitData, batches)
    batches <- batches[counts >= 4]
    if (!length(batches)) next

    groupData <- droplevels(fitData[fitData$batch %in% batches, ])
    basis <- min(k, min(fitCounts(groupData, batches)) - 3)
    if (!singleFit) basis <- min(basis, round(nrow(groupData) / 4))
    if (basis < 1) next

    if (length(batches) > 1) {
      pooledFormula <- y ~ batch + s(x, k = basis, by = batch)
      separateFormula <- y ~ batch * isQC +
        s(x, k = basis, by = interaction(batch, isQC))
    } else {
      pooledFormula <- y ~ s(x, k = basis)
      separateFormula <- y ~ isQC + s(x, k = basis, by = isQC)
    }

    if (qcCheck) {
      qcRows <- groupData$isQC == "TRUE"
      canCompare <- all(fitCounts(groupData[qcRows, ], batches) >= 4) &&
        all(fitCounts(groupData[!qcRows, ], batches) >= 4)
    } else {
      canCompare <- FALSE
    }

    if (!qcCheck || canCompare) {
      fit <- fitGam(pooledFormula, groupData, groupData$weights, model)
    }
    qcPvalue <- NA
    if (canCompare) {
      qcPvalue <- qcComparisonPValue(fit, pooledFormula, separateFormula,
                               groupData, basis, model)
    }

    if (qcCheck && (is.na(qcPvalue) || qcPvalue < qcCutoff)) {
      # Use study samples when the comparison is unavailable or significant.
      groupData <- groupData[groupData$type != "QC", ]
      counts <- fitCounts(groupData, batches)
      batches <- batches[counts >= 4]
      if (!length(batches)) next

      groupData <- droplevels(groupData[groupData$batch %in% batches, ])
      basis <- min(basis, min(fitCounts(groupData, batches)) - 3)
      if (length(batches) == 1) {
        basis <- min(basis, nrow(groupData) / 4)
        pooledFormula <- y ~ s(x, k = basis)
      }
      fit <- fitGam(pooledFormula, groupData, groupData$weights, model)
    }

    predictRows <- dat$batch %in% batches
    predVals[predictRows] <- predict(fit, newdata = droplevels(dat[predictRows, ]))
    sampleOnlyFit[batches] <- !any(groupData$type == "QC" & groupData$weights != 0)
    insufficientObservations[batches] <- FALSE
  }

  normVal <- if (keepScale) {
    dat$y - predVals + mean(dat$y, na.rm = TRUE)
  } else {
    dat$y / predVals
  }
  list(normVal = normVal, predVals = predVals,
       sampleOnlyFit = sampleOnlyFit,
       insufficientObservations = insufficientObservations)
}

#' Normalize intensities using robust locally estimated scatterplot smoothing
#' (rLOESS).
#'
#' @param dat (data.frame) Prepared data containing all sample intensities and
#'   metadata.
#' @param datfit (data.frame) Complete observations used for fitting the
#'   normalization model.
#' @param cv (character) Type of cross-validation to use. Either 'GCV' (faster)
#'   or 'LOOCV' (slower).
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case,
#'   fitted values are first subtracted from observed values, and the median
#'   observed value is re-added. In the latter case, normalization is achieved
#'   by dividing by the fitted value, and values are centered around one.
#'
#' @returns A list containing normalized intensities (`normVal`) and fitted
#'   values (`predVals`).
#'
#' @importFrom fANCOVA loess.as
#' @import stats
rLOESS <- function(dat, datfit, cv, keepScale){

  predVals <- numeric(length(dat$y))

  normVal <- numeric(length(dat$y))
  if(cv == "LOOCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]

      spanval <- selectSpan(batchDat$x, batchDat$y, method = "rLOESS")
      fit <- loess(
        y ~ x,
        data = batchDat,
        span = spanval,
        family = "symmetric"
      )
      preds <- predict(fit, newdata = allBatchDat)
      predVals[allBatchIds] <- preds

      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }

    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }
  if(cv == "GCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]
      # loess.as does not deal with NAs, so remove incomplete cases
      batchDat <- batchDat[complete.cases(batchDat),]
      fit <- fANCOVA::loess.as(batchDat$x, batchDat$y, degree = 2,
                               criterion = "gcv", family = "symmetric")
      preds <- predict(fit, newdata = allBatchDat)
      predVals[allBatchIds] <- preds

      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }
    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }

  return(list(normVal = normVal, predVals = predVals))
}

#' Normalize intensities using quality control robust locally estimated
#' scatterplot smoothing signal correction (QC-RLSC).
#'
#' @param dat (data.frame) Prepared data containing all sample intensities and
#'   metadata.
#' @param datfit (data.frame) Complete observations used for fitting the
#'   normalization model.
#' @param cv (character) Type of cross-validation to use. Either 'GCV' (faster)
#'   or 'LOOCV' (slower).
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case,
#'   fitted values are first subtracted from observed values, and the median
#'   observed value is re-added. In the latter case, normalization is achieved
#'   by dividing by the fitted value, and values are centered around one.
#'
#' @returns A list containing normalized intensities (`normVal`) and fitted
#'   values (`predVals`).
#'
#' @importFrom fANCOVA loess.as
#' @import stats
QCRLSC <- function(dat, datfit, cv, keepScale){

  predVals <- numeric(length(dat$y))

  normVal <- numeric(length(dat$y))
  if(cv == "LOOCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]

      spanval <- selectSpan(batchDat$x, batchDat$y, method = "QC-RLSC")
      fit <- loess(y ~ x, data = batchDat, span = spanval)
      preds <- predict(fit, newdata = allBatchDat)
      predVals[allBatchIds] <- preds
      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }
    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }
  if(cv == "GCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]
      # loess.as does not deal with NAs, so remove incomplete cases
      batchDat <- batchDat[complete.cases(batchDat),]
      fit <- fANCOVA::loess.as(batchDat$x, batchDat$y, degree = 2,
                               criterion = "gcv")
      preds <- predict(fit, newdata = allBatchDat)
      predVals[allBatchIds] <- preds

      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }
    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }

  return(list(normVal = normVal, predVals = predVals))
}

#' Normalize intensities using quality control robust spline correction
#' (QC-RSC).
#'
#' @param dat (data.frame) Prepared data containing all sample intensities and
#'   metadata.
#' @param datfit (data.frame) Complete observations used for fitting the
#'   normalization model.
#' @param cv (character) Type of cross-validation to use. Either 'GCV' (faster)
#'   or 'LOOCV' (slower).
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case,
#'   fitted values are first subtracted from observed values, and the median
#'   observed value is re-added. In the latter case, normalization is achieved
#'   by dividing by the fitted value, and values are centered around one.
#'
#' @returns A list containing normalized intensities (`normVal`) and fitted
#'   values (`predVals`).
#'
#' @import stats
QCRSC <- function(dat, datfit, cv, keepScale){

  predVals <- numeric(length(dat$y))

  normVal <- numeric(length(dat$y))
  if(cv == "LOOCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]
      # smooth.spline does not deal with NAs, so remove incomplete cases
      batchDat <- batchDat[complete.cases(batchDat),]
      fit <- smooth.spline(batchDat$y ~ batchDat$x, cv = TRUE)
      preds <- predict(fit, x = allBatchDat$x)$y
      predVals[allBatchIds] <- preds

      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }
    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }
  if(cv == "GCV"){
    for(batchid in 1:length(levels(dat$batch))){
      # fit the model on fitting data only (depends on QCOnly, see above)
      batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
      batchDat <- datfit[batchIds, ]
      # but predict on all batch data
      allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
      allBatchDat <- dat[allBatchIds, ]
      # smooth.spline does not deal with NAs, so remove incomplete cases
      batchDat <- batchDat[complete.cases(batchDat),]
      fit <- smooth.spline(batchDat$y ~ batchDat$x, cv = FALSE)
      preds <- predict(fit, x = allBatchDat$x)$y
      predVals[allBatchIds] <- preds

      if(keepScale){
        normVal[allBatchIds] <- allBatchDat$y  - preds
      } else {
        normVal[allBatchIds] <- allBatchDat$y / preds
      }
    }
    if(keepScale){
      normVal <- normVal + mean(dat$y, na.rm = TRUE)
    }
  }

  return(list(normVal = normVal, predVals = predVals))
}

#' Perform normalization using a given compound's intensities.
#'
#' @param raw (numeric) Vector of length the number of samples, containing the
#'   compounds' intensities.
#' @param order (numeric) Injection order of the samples. May be `NULL` if the
#'   column order is chronological and no samples are omitted. If not
#'   chronological, the argument's length should equal the number of samples.
#'   Default `NULL`.
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case, fitted
#'   values are first subtracted from observed values, and the median observed
#'   value is re-added. In the latter case, normalization is achieved by
#'   dividing by the fitted value, and values are centered around one. Default
#'   TRUE.
#' @param QConly (logical) Whether only QC samples should be used for fitting
#'   the normalization model (FALSE), or whether also other samples contribute
#'   to the model fit (TRUE). Sample contributions can be modified by the
#'   parameter weights. Default FALSE.
#' @param QCcheck (logical) Whether to check for significantly different GAM
#'   fits between QCs and samples (TRUE) or not (FALSE). In the case of
#'   significantly different fits, QC samples are omitted and data normalized
#'   using the sample data only. Default FALSE.
#' @param QCcheckp (numeric) Cutoff p-value for determining significantly
#'   different fits between QCs and samples separately, versus QCs and samples
#'   combined. Default 0.1.
#' @param changepoints (logical) Whether to check for significant changepoints
#'   within batches (TRUE) or not (FALSE). Only for tGAM/rGAM. Default FALSE.
#' @param type (character) Whether the sample is a QC (value 'QC') or not (any
#'  other value). May be `NULL`, if QCOnly is set to FALSE. Default `NULL`.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs. May be `NULL`, in which case
#'   samples are presumed to belong to a single batch. Default `NULL`.
#' @param batchwise (logical) Whether to fit batchwise GAMs. Batchwise fitting
#'   may result in significant speed gains for complex experiments with many
#'   batches, especially when QCcheck is set to TRUE. Note that this changes the
#'   QCcheck hypothesis test from a per-batch test (TRUE) to cross-batch tests
#'   (FALSE). Default TRUE.
#' @param weights (numeric) Vector of length the number of samples, indicating
#'   what weight should be attributed to each sample when fitting the
#'   normalization model. Can be `NULL`, in which case all samples will be
#'   assigned equal weight. Note: when fitting only to QC samples, the QCOnly
#'   approach will be faster. Weights are only used for the rGAM and tGAM
#'   models, and ignored otherwise. Default `NULL`.
#' @param model (character) One of 'rGAM', a robustified Gaussian GAM; 'tGAM',
#'   a scaled-t GAM; 'QC-RLSC', as in Dunn et al. (2011); 'QC-RSC', as in
#'   Kirwan et al. (2013); or 'rLOESS', a robustified version of QC-RLSC.
#'   Default: tGAM.
#' @param k (numeric) The maximum basis dimension to use when fitting GAMs.
#'   Lower values result in faster analysis time. Calculated in the wrapper
#'   function, as a function of two parameters. k is adjusted at different
#'   stages to account for missing values, and to reduce chances of overfitting.
#' @param cv (character) Type of cross-validation to use for QC-RLSC, QC-RSC and
#'   rLOESS approaches. Either 'GCV' (faster) or 'LOOCV' (as suggested in the
#'   original publications, but slower). Default: GCV.
#' @param plotdir (character) File location of plots (or `NULL` for no plots).
#' @param plottype (character) File type for writing plots, either "pdf" or
#'   "png", Default: pdf.
#' @param i (numeric) Compound (row) index, used for plot file naming.
#'
#' @importFrom changepoint cpt.mean
#' @importFrom changepoint cpts
#' @import stats
#' @import ggplot2
#' @importFrom cowplot plot_grid
#' @importFrom rlang .data
#' @importFrom grDevices pdf
#' @importFrom grDevices png
#' @importFrom grDevices dev.off
#' @export
#'
#' @returns Normalized intensities for the compound. The robust Gaussian and
#'   scaled-t generalized additive models attach named logicals `sampleOnlyFit` 
#'   and `insufficientObservations`, both `FALSE` for a constant feature.
metanormWorker <- function(raw, order, keepScale, QConly, QCcheck, QCcheckp,
                           changepoints, type, batch, batchwise, weights, model,
                           k, cv, plotdir, plottype, i){

  # skip constant features and avoid passing empty data to the smoothers
  observed <- raw[!is.na(raw)]
  isConstant <- length(observed) > 1 && is.finite(observed[1]) &&
    all(observed == observed[1])
  skipFit <- isConstant || length(observed) == 0

  ##########################
  # Some data preprocessing
  ##########################

  dat <- data.frame(x = order,
                    y = raw,
                    batch = batch,
                    weights = weights,
                    type = type,
                    isQC = (type == "QC"))
  dat$isQC <- as.factor(dat$isQC)

  # check for changepoints, if needed, create sub-batches
  if (!skipFit && model %in% c("tGAM", "rGAM") && changepoints) {
    for(batchId in 1:length(unique(dat$batch))) {
      batchName <- unique(dat$batch)[batchId]
      batchLoc <- which(dat$batch == batchName)
      datSub <- dat[batchLoc, ]
      y <- datSub$y
      # cpt.mean cannot deal with NAs, need a workaround
      notNA <- which(!is.na(y))
      if(length(notNA) <= k + 1) next

      # try, because an error is thrown if minseglen cannot be met
      chPoints <- numeric(0)
      try(
        chPoints <- changepoint::cpts(changepoint::cpt.mean(y[notNA],
                                                            method = "BinSeg",
                                                            minseglen = k + 3)),
        silent = TRUE
      )

      if(length(chPoints) != 0) {
        batchSuffix <- letters[1:(length(chPoints) + 1)]
        mapChPoints <- notNA[chPoints]
        segStart <- c(1, mapChPoints + 1)
        segStop <- c(mapChPoints, nrow(datSub))
        for(segs in 1:length(segStart)) {
        datSub$batch[segStart[segs]:segStop[segs]] <- paste0(
          batchName,
          batchSuffix[segs]
        )
        }
        dat[batchLoc, ] <- datSub
      }
    }
  }
  dat$batch <- as.factor(dat$batch)

  # remove nonQC samples to speed up analysis in case of QConly
  if(QConly){
    datfit <- dat[type == "QC",]
  } else {
    datfit <- dat
  }

  # only fit using complete cases, because mgcv::gam removes NA values, leading
  #   to issues with reweighting
  # ! note: prediction is done on "dat", so that original NAs in dat remain NAs
  #   and no length mismatches occur
  datfit <- datfit[complete.cases(datfit),]

  # heuristic check for (too) many NAs, if needed, adjust k
  if (!skipFit && length(datfit$y) - 3 < k &&
      model %in% c("tGAM", "rGAM")) {
    k <- length(datfit$y) - 3
    warning(paste0("Too many NAs, reduced basis dimension to k = ", k,
                   " (for compound ", i, ")"))
  }

  ######################################################
  # Start of normalization section, different methods:
  # rGAM, tGAM, rLOESS, QC-RLSC, QC-RSC
  ######################################################
  modelData <- dat
  if (skipFit) {
    normVal <- raw
    # A nonzero constant is its own fitted intensity for ratio correction.
    if (isConstant && observed[1] != 0 && !keepScale) {
      normVal <- raw / observed[1]
    }
    batchFlags <- setNames(rep(FALSE, nlevels(dat$batch)), levels(dat$batch))
    normResult <- list(
      normVal = normVal, predVals = rep(NA_real_, length(raw)),
      sampleOnlyFit = batchFlags, insufficientObservations = batchFlags
    )
  } else if (model %in% c("rGAM", "tGAM")) {
    if (length(unique(batch)) == 1) {
      modelData$batch <- factor(batch)
      datfit$batch <- factor(rep(batch[1], nrow(datfit)),
                             levels = levels(modelData$batch))
    }
    normResult <- normalizeGam(
      dat = modelData,
      fitData = datfit,
      singleFit = !batchwise || length(unique(batch)) == 1,
      qcCheck = QCcheck && !QConly,
      qcCutoff = QCcheckp,
      keepScale = keepScale,
      k = k,
      model = model
    )
  } else if(model == "rLOESS"){
    normResult <- rLOESS(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else if(model == "QC-RLSC"){
    normResult <- QCRLSC(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else if(model == "QC-RSC"){
    normResult <- QCRSC(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else {
    stop(paste0("unsupported method (", model, ")"))
  }

  normVal <- normResult$normVal
  predVals <- normResult$predVals

  # if requested, generate plots
  if(!is.null(plotdir)){

    batchlabels <- seq(length(levels(dat$batch)))
    # with more than 25 batches, restart from 1 (not enough symbols)
    #  and add 1, just in case there are multiples of 25 batches (otherwise
    #  returns 0)
    batchlabels <- batchlabels %% 25 + 1

    if(plottype == "pdf"){
      dat$pred <- predVals
      preNorm <- ggplot(dat, aes(x = .data$x,
                                 y = .data$y,
                                 shape = batch,
                                 col = type))+
        geom_point()+
        scale_shape_manual(values = batchlabels)+
        geom_line(
          data = dat,
          aes(x = .data$x, y = .data$pred),
          col = "darkgrey", na.rm = skipFit
        )+
        theme_minimal()+
        xlab("injection order")+
        ylab("intensity")+
        theme(legend.text = element_text(size = 5),
              legend.title = element_text(size = 5),
              legend.key.height = unit(5, "points"),
              legend.spacing.y = unit(0, "cm"))
      datn <- dat
      datn$y <- normVal
      dat
      postNorm <- ggplot(datn, aes(x = .data$x,
                                   y = .data$y,
                                   shape = batch,
                                   col = type))+
        geom_point()+
        scale_shape_manual(values = batchlabels)+
        theme_minimal()+
        xlab("injection order")+
        ylab("normalized ntensity")+
        theme(legend.text = element_text(size = 5),
              legend.title = element_text(size = 5),
              legend.key.height = unit(5, "points"),
              legend.spacing.y = unit(0, "cm"))
      p <- plot_grid(preNorm, postNorm, nrow = 2)
      pdf(paste0(plotdir, "/", i, ".pdf"), width = 8, height = 5)
      print(p)
      dev.off()
    } else if(plottype == "png"){
      dat$pred <- predVals
      preNorm <- ggplot(dat, aes(x = .data$x,
                                 y = .data$y,
                                 shape = batch,
                                 col = type))+
        geom_point(size=2)+
        scale_shape_manual(values = batchlabels)+
        geom_line(
          data = dat,
          aes(x = .data$x, y = .data$pred),
          col = "darkgrey", na.rm = skipFit
        )+
        theme_minimal()+
        xlab("injection order")+
        ylab("intensity")+
        theme(legend.text = element_text(size = 12),
              legend.title = element_text(size = 12),
              legend.key.height = unit(12, "points"),
              legend.spacing.y = unit(0, "cm"))
      datn <- dat
      datn$y <- normVal
      dat
      postNorm <- ggplot(datn, aes(x = .data$x,
                                   y = .data$y,
                                   shape = batch,
                                   col = type))+
        geom_point(size=2)+
        scale_shape_manual(values = batchlabels)+
        theme_minimal()+
        xlab("injection order")+
        ylab("normalized ntensity")+
        theme(legend.text = element_text(size = 12),
              legend.title = element_text(size = 12),
              legend.key.height = unit(12, "points"),
              legend.spacing.y = unit(0, "cm"))
      p <- plot_grid(preNorm, postNorm, nrow = 2)
      png(paste0(plotdir, "/", i, ".png"), width = 800, height = 500)
      print(p)
      dev.off()
    }

  }

  if (model %in% c("rGAM", "tGAM")) {
    # Report by the original batch names even when a feature has changepoints
    originalBatches <- unique(as.character(batch))
    for (diagnostic in c("sampleOnlyFit", "insufficientObservations")) {
      segmentFlags <- normResult[[diagnostic]][as.character(modelData$batch)]
      attr(normVal, diagnostic) <- vapply(originalBatches, function(batchName) {
        any(segmentFlags[batch == batchName])
      }, logical(1))
    }
  }
  return(normVal)
}

#' Main metanorm function
#'
#' @param mat (numeric) Numerical matrix, columns containing samples, and rows
#'   containing compounds.
#' @param order (numeric) Injection order of the samples. May be `NULL` if the
#'   column order is chronological and no samples are omitted. If not
#'   chronological, or if samples were omitted, the argument's length should
#'   equal the number of samples. Default `NULL`.
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case, fitted
#'   values are first subtracted from observed values, and the median observed
#'   value is re-added. In the latter case, normalization is achieved by
#'   dividing by the fitted value, and values are centered around one. Default
#'   TRUE.
#' @param QConly (logical) Whether to fit the model using only quality control
#'   (QC) samples (`TRUE`) or also study samples (`FALSE`). Use `weights` to
#'   modify the sample contributions. Default FALSE.
#' @param QCcheck (logical) Whether to check for significantly different
#'   generalized additive model (GAM) fits between QCs and samples (TRUE) or
#'   not (FALSE). If the fits differ significantly, the model uses study
#'   samples only. Note: tGAM models do not allow for hypothesis
#'   testing with weights, therefor, with model = "tGAM", weights are ignored
#'   when checking for differences between QCs and samples. Default FALSE.
#' @param QCcheckp (numeric) Cutoff p-value for determining significantly
#'   different fits between QCs and samples separately, versus QCs and samples
#'   combined. Default 0.1.
#' @param changepoints (logical) Whether to check for significant changepoints
#'   within batches (TRUE) or not (FALSE). Only for tGAM/rGAM. Default FALSE.
#' @param type (character) Whether the sample is a QC (value 'QC') or not (any
#'   other value). Default `NULL`.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs. May be `NULL`, in which case
#'   samples are presumed to belong to a single batch. Default `NULL`.
#' @param batchwise (logical) Whether to fit batchwise GAMs. Batchwise fitting
#'   may result in significant speed gains for complex experiments with many
#'   batches, especially when QCcheck is set to TRUE. Note that this changes the
#'   QCcheck hypothesis test from a per-batch test (TRUE) to cross-batch tests
#'   (FALSE). Default TRUE.
#' @param weights (numeric) Vector of length the number of samples, indicating
#'   what weight should be attributed to each sample when fitting the
#'   normalization model. Can be `NULL`, in which case all samples will be
#'   assigned equal weight. Note: when fitting only to QC samples, the 'QCOnly'
#'   approach will be faster. Weights are only used for the rGAM and tGAM
#'   models, and ignored otherwise. Default `NULL`.
#' @param model (character) One of 'rGAM', a robustified Gaussian GAM; 'tGAM',
#'   a scaled-t GAM; 'QC-RLSC', as in Dunn et al. (2011); 'QC-RSC', as in
#'   Kirwan et al. (2013); or 'rLOESS', a robustified version of QC-RLSC.
#'   Use `NULL` to skip signal and batch effect fitting and correction and
#'   return the scaling result with a warning. If `scale` is also `NULL`, the
#'   input intensities are returned. Default: tGAM.
#' @param scale (character) Optional sample-wise normalization on linear
#'   intensities before model fitting. Choose `"tic"` for total ion current
#'   (TIC) scaling using the sum of observed areas, `"median"` for median
#'   intensity scaling, or `"pqn"` for probabilistic quotient normalization
#'   (PQN) using the feature-wise median of TIC-scaled QC samples as a
#'   reference. Values are
#'   case-insensitive. See `inputScale` for handling transformed intensities.
#'   The default `NULL` skips scaling.
#' @param inputScale (character) Transformation already applied to `mat`.
#'   Choose `"log1p"` (default), `"log"` (natural logarithm), or `"linear"`
#'   (untransformed). When `scale` is set, Metanorm scales on the linear scale
#'   and reapplies this transformation before moving to drift and batch effect
#'   correction, or before returning scaled-only intensities when 
#'   `model = NULL`.
#' @param tic (numeric) Optional observed TIC values on the linear scale,
#'   one per sample column in column order. Used for `scale = "tic"` or
#'   `scale = "pqn"`. If `NULL`, estimate each sample's TIC by summing
#'   its observed feature values.
#' @param gam.k (numeric) The maximum basis dimension to use when fitting GAMs.
#'   Lower values result in faster analysis time. Default 10. Note: for datasets
#'   with small numbers of samples (per batch) or with many missing values,
#'   Metanorm will automatically lower the number of basis dimensions to
#'   prevent model convergence issues or overfitting.
#' @param gam.frac (numeric) 0 < gam.frac <= 1. If not exceeding 'gam.k', the
#'   fraction of samples to use as basis dimension. Lower values result in
#'   faster analysis time. Note: should typically be much lower than one.
#'   Default: 0.2.
#' @param pb (logical) Whether to display a progress bar. While allowing
#'   progress tracking, there is no load balancing when set to TRUE, this often
#'   results in significantly longer analysis times. Default: FALSE.
#' @param ncpu (numeric/character) Either 'auto', in which case all but two CPUs
#'   will be used, or a number specifying the number of CPUs to use. Default:
#'   'auto'.
#' @param cv (character) Type of cross-validation to use for QC-RLSC, QC-RSC and
#'   rLOESS approaches. Either 'GCV' (faster) or 'LOOCV' (as suggested in the
#'   original publications, but slower). Default: GCV.
#' @param plotdir (character) When set, plot intensities before and after model
#'   correction for each compound. The before panels use the scaled intensities
#'   when `scale` is set. Recommended for detailed, compound-level evaluation
#'   of normalization performance. The plots are stored in the given directory.
#'   Default: `NULL`.
#' @param plottype (character) File type for writing plots, either "pdf" or
#'   "png", Default: pdf.
#'
#' @returns A numeric matrix of normalized intensities. For the robust Gaussian
#'   (`rGAM`) and scaled-t (`tGAM`) generalized additive models, two logical
#'   matrix attributes are returned: `sampleOnlyFit` is true when a fitted model
#'   used only study samples. `insufficientObservations` is true when a fit was
#'   skipped for insufficient observations. When a batch is split at 
#'   changepoints, a flag is true if it applies to any segment. Both flags are
#'   false for constant features.
#' @export
#'
#' @importFrom pbapply pboptions
#' @importFrom pbapply pblapply
#' @import parallel
metanorm <- function(mat, order = NULL, keepScale = TRUE,
                     QConly = FALSE, QCcheck = FALSE, QCcheckp = 1e-1,
                     changepoints = FALSE, type = NULL, batch = NULL,
                     batchwise = TRUE, weights = NULL,
                     model = c("tGAM","rGAM", "QC-RLSC", "QC-RSC", "rLOESS"),
                     scale = NULL, inputScale = "log1p", tic = NULL,
                     gam.k = 10, gam.frac = 0.9,
                     pb = FALSE, ncpu = "auto", cv = c("LOOCV", "GCV"),
                     plottype = "pdf", plotdir = NULL) {

  ### Input preparation

  if(!is.matrix(mat) && !is.data.frame(mat)){
    stop("'mat' should be a matrix or data.frame")
  }

  if(is.matrix(mat) && !is.numeric(mat)){
    stop("'mat' should contain only numeric values")
  }

  if(is.data.frame(mat) && !all(vapply(mat, is.numeric, logical(1)))){
    stop("All columns in 'mat' should be numeric")
  }

  rowNamesMat <- rownames(mat)
  colNamesMat <- colnames(mat)
  mat <- as.matrix(mat)

  # Apply sample-wise scaling before preparing the feature-wise models.
  if (!is.null(scale)) {
    if (!is.character(scale) || length(scale) != 1 ||
        !tolower(scale) %in% c("tic", "median", "pqn")) {
      stop("'scale' must be NULL, 'tic', 'median', or 'pqn'")
    }
    scale <- tolower(scale)
  }

  if (!identical(scale, "pqn") && !is.null(model) && !is.null(type) &&
      length(type) != ncol(mat)) {
    stop(
      paste0(
        "'type' should be NULL or its length should equal the number of ",
        "samples ('mat' number of columns)"
      )
    )
  }

  if (!is.null(scale)) {
    inputScale <- match.arg(inputScale, c("log1p", "log", "linear"))

    # Do samplewise scaling factors and quotients on linear intensities
    mat <- switch(inputScale,
      log1p = expm1(mat),
      log = exp(mat),
      linear = mat
    )
    
    mat <- switch(scale,
      tic = scaleTic(mat, tic),
      median = scaleMedian(mat),
      pqn = scalePqn(mat, type, tic)
    )

    # Revert the transformation for subsequent featurewise normalization
    mat <- switch(inputScale,
      log1p = log1p(mat),
      log = log(mat),
      linear = mat
    )
  }

  if (is.null(model)) {
    warning(
      if (is.null(scale)) {
        "No normalization was performed because both 'scale' and 'model' are NULL."
      } else {
        paste(
          "Only scaling normalization was performed.",
          "Signal and batch effect fitting and correction were skipped."
        )
      }
    )
    return(mat)
  }

  model <- match.arg(model)
  cv <- match.arg(cv)


  ### Input validation

  if(!is.numeric(gam.k)){stop("'gam.k' should be numeric")}
  if(!is.numeric(gam.frac)){stop("'gam.frac' should be numeric")}
  if(!is.numeric(QCcheckp)){stop("'QCcheckp' should be numeric")}
  if(!is.logical(keepScale)){stop("'keepScale' should be TRUE/FALSE")}
  if(!is.logical(QConly)){stop("'QConly' should be TRUE/FALSE")}
  if(!is.logical(QCcheck)){stop("'QCcheck' should be TRUE/FALSE")}
  if(!is.logical(changepoints)){stop("'changepoints' should be TRUE/FALSE")}
  if(!is.logical(batchwise)){stop("'batchwise' should be TRUE/FALSE")}
  if(!is.logical(pb)){stop("'pb' should be TRUE/FALSE")}
  if(is.numeric(gam.frac)){
    if(gam.frac<= 0 | gam.frac > 1){
      stop(
        paste0(
          "'gam.frac' should be strictly positive and not larger than 1 ",
          "([0 < gam.frac <= 1])"
        )
      )
    }
  }
  if(is.null(order)){
    order <- 1:ncol(mat)
  } else if(is.numeric(order)){
    if (ncol(mat) != length(order)){
      stop(
        paste0(
          "Length of intensities ('mat' number of columns) should match the ",
          "injection order ('order') length"
        )
      )
    }
  } else if(!is.numeric(order)){
    stop("'order' should be numeric")
  }
  if(is.null(type)){
    if(QConly){
      stop(
        paste0(
          "'type' cannot be NULL when QConly is TRUE; its length should ",
          "equal the number of samples ('mat' number of columns)"
        )
      )
    } else {
      type <- rep("t1", ncol(mat))
    }
  }

  if(QConly & (sum(type == "QC") < 4)){
    stop(
      paste0(
        "At least 4 QC samples are needed to perform normalization with ",
        "QCs only"
      )
    )
  }

  if(is.null(batch)){
    batch <- rep("b1", ncol(mat))
  } else if(length(batch) != ncol(mat)){
    stop(
      paste0(
        "'batch' should be NULL or its length should equal the number of ",
        "samples ('mat' number of columns)"
      )
    )
  }

  if(is.null(weights)){
    weights <- rep(1, ncol(mat))
  } else if(length(weights) != ncol(mat)){
    stop(
      paste0(
        "'weights' should be NULL or its length should equal the number of ",
        "samples ('mat' number of columns)"
      )
    )
  }

  if(!(model %in% c("rGAM", "tGAM", "QC-RLSC", "QC-RSC", "rLOESS"))){
    stop("Model should be one of 'rGAM', 'tGAM', 'QC-RLSC', 'QC-RSC', 'rLOESS'")
  }

  if(model %in% c("QC-RLSC", "QC-RSC", "rLOESS")){
    if(!(cv %in% c("GCV", "LOOCV"))){
      stop("cv should be one of 'GCV', 'LOOCV'")
    }
  }

  if(!is.null(plotdir)){
    if (!dir.exists(plotdir)) {
      dir.create(plotdir, recursive = TRUE)
      warning("The specified 'plotdir' did not exist so was created")
    }
  }

  if(!(plottype %in% c("pdf", "png"))){
    stop("plotyype should be one of 'pdf', 'png'")
  }

  # Set number of cores to use
  if(ncpu == "auto"){
    ncpus <- detectCores() - 2
  } else if(is.numeric(ncpu)) {
    ncpus <- ncpu
  } else {
    stop("ncpu argument should be either 'auto' or of type numeric.")
  }

  # set the basis dimension for GAM, minimum of number of observations
  #   times gam.frac,
  #   or cap at gam.k for large sample series
  k <- min(ncol(mat)*gam.frac, gam.k)

  # check that k is not too large
  if(QConly & model %in% c("tGAM", "rGAM")){
    if(gam.k < ncol(mat)*gam.frac){
      if(sum(type == "QC") < (gam.k  + length(levels(batch)) - 1)){
        warning(
          "gam.k and/or gam.frac may be too large, reduce in case of errors"
        )
      }
    } else {
      if(sum(type == "QC") < (ncol(mat)*gam.frac + length(levels(batch)) - 1)){
        warning(
          "gam.k and/or gam.frac may be too large, reduce in case of errors"
        )
      }
    }
    countsPerBatch <- t(
      rowsum(t(!is.na(mat[, type == "QC", drop = FALSE])) * 1,
             group = batch[type == "QC"])
    )
    minCompleteCases <- apply(countsPerBatch, 1, min) - 3
    if(sum(k>minCompleteCases) > 0){
      warning(
        paste0(
          "k too large for some features/batches, feature/batch-level ",
          "auto-adjustment will occur"
        )
      )
    }
  } else if(model %in% c("tGAM", "rGAM")) {
    if(gam.k < ncol(mat)*gam.frac){
      if(ncol(mat) < (gam.k  + length(levels(batch)) - 1)){
        warning(
          "gam.k and/or gam.frac may be too large, reduce in case of errors"
        )
      }
    } else {
      if(ncol(mat) < (ncol(mat)*gam.frac + length(levels(batch)) - 1)){
        warning(
          "gam.k and/or gam.frac may be too large, reduce in case of errors"
        )
      }
    }
    countsPerBatch <- t(
      rowsum(t(!is.na(mat)) * 1, group = batch)
    )
    minCompleteCases <- apply(countsPerBatch, 1, min) - 3
    if(sum(k>minCompleteCases) > 0){
      warning(
        paste0(
          "k too large for some features/batches, feature/batch-level ",
          "auto-adjustment will occur"
        )
      )
    }
  }



  cl <- parallel::makeCluster(ncpus)


  if(pb){
    pboptions(use_lb = TRUE)
    result <- pblapply(seq_len(nrow(mat)), function(i, mat, order = order,
                                                    keepScale = keepScale,
                                                    QConly = QConly,
                                                    QCcheck = QCcheck,
                                                    QCcheckp = QCcheckp,
                                                    changepoints = changepoints,
                                                    type = type, batch = batch,
                                                    batchwise = batchwise,
                                                    weights = weights,
                                                    model = model,
                                                    k = k, cv = cv,
                                                    plottype = plottype,
                                                    plotdir = plotdir) {
      row <- unname(unlist(mat[i, ]))
      metanormWorker(row, order = order, keepScale = keepScale, QConly = QConly,
                     QCcheck = QCcheck, QCcheckp = QCcheckp,
                     changepoints = changepoints, type = type,
                   batch = batch, batchwise = batchwise, weights = weights,
                   model = model, k = k, cv = cv, plottype = plottype,
                   plotdir = plotdir, i = i)
    }, cl = cl, mat,  order = order, keepScale = keepScale, QConly = QConly,
    QCcheck = QCcheck, QCcheckp = QCcheckp, changepoints = changepoints,
    type = type, batch = batch, batchwise = batchwise, weights = weights,
    model = model, k = k, cv = cv, plottype = plottype, plotdir = plotdir)

  } else {
    parallel::clusterEvalQ(cl, library(metanorm))
    parallel::clusterExport(cl, varlist = c(
      "mat",
      "order", "keepScale", "QConly",
      "QCcheck", "QCcheckp",
      "changepoints", "type",
      "batch", "batchwise",
      "weights", "model", "k", "cv",
      "plottype", "plotdir"
    ), envir = environment())

    result <- parallel::parLapplyLB(
      cl,
      seq_len(nrow(mat)),
      function(i) {
        row <- unname(unlist(mat[i, ]))
        metanorm::metanormWorker(
          row,
          order = order,
          keepScale = keepScale,
          QConly = QConly,
          QCcheck = QCcheck,
          QCcheckp = QCcheckp,
          changepoints = changepoints,
          type = type,
          batch = batch,
          batchwise = batchwise,
          weights = weights,
          model = model,
          k = k,
          cv = cv,
          plottype = plottype,
          plotdir = plotdir,
          i = i
        )
      }
    )
  }
  stopCluster(cl)
  featureResults <- result
  result <- do.call(rbind, featureResults)

  if (model %in% c("rGAM", "tGAM")) {
    batchNames <- unique(as.character(batch))
    for (diagnostic in c("sampleOnlyFit", "insufficientObservations")) {
      flags <- vapply(featureResults, function(feature) {
        attr(feature, diagnostic, exact = TRUE)[batchNames]
      }, logical(length(batchNames)))
      attr(result, diagnostic) <- matrix(
        flags, nrow = nrow(mat), ncol = length(batchNames), byrow = TRUE,
        dimnames = list(rowNamesMat, batchNames)
      )
    }
  }

  rowsWithNewNAs <- which(
    rowSums(is.na(result)) > rowSums(is.na(mat))
  )

  if(length(rowsWithNewNAs) > 0){
    message(
      paste0(
        "NAs introduced for rows ",
        paste(rowsWithNewNAs, collapse = ", "),
        ": the general cause is too many NAs to allow meaningful batch and ",
        "drift effect correction"
      )
    )
  }

  rownames(result) <- rowNamesMat
  colnames(result) <- colNamesMat
  return(result)
}
