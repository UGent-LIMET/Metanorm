#' Fit a generalized additive model for normalization.
#'
#' @param formula (formula) Model formula passed to `mgcv::gam`.
#' @param data (data.frame) Complete observations used for fitting the model.
#' @param weights (numeric) Optional observation weights. Required for the rGAM
#'   model and optional for the tGAM model.
#' @param model (character) Generalized additive model to fit. Either 'tGAM', a
#'   scaled-t model, or 'rGAM', a robust Gaussian model.
#'
#' @returns A fitted generalized additive model.
#'
#' @importFrom mgcv gam
#' @importFrom mgcv scat
fitGAM <- function(formula, data, weights = NULL,
                   model = c("tGAM", "rGAM")){

  model <- match.arg(model)

  arguments <- list(
    formula = formula,
    data = data,
    method = "REML"
  )

  if(!is.null(weights)){
    arguments$weights <- weights
  }

  if(model == "tGAM"){
    # use the scaled-t family for tGAM normalization
    arguments$family <- mgcv::scat()
  }

  # fit the initial model
  fit <- do.call(mgcv::gam, arguments)

  if(model == "rGAM"){
    # calculate robust weights from the initial model residuals
    est.weights <- calcWeights(fit$residuals)
    arguments$weights <- est.weights*weights

    # weights may be mostly 0 for very messy data, causing the fit to
    #   fail, use a try so that the initial fit is retained
    try({
      fit <- do.call(mgcv::gam, arguments)
    }, silent = TRUE)
  }

  return(fit)
}

#' Normalize intensities using the robust Gaussian generalized additive model
#' (rGAM).
#'
#' @param dat (data.frame) Prepared data containing all sample intensities and
#'   metadata.
#' @param datfit (data.frame) Complete observations used for fitting the
#'   normalization model.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs.
#' @param batchwise (logical) Whether to fit batchwise generalized additive
#'   models (GAMs).
#' @param QCcheck (logical) Whether to check for significantly different GAM
#'   fits between quality control (QC) samples and other samples (TRUE) or not
#'   (FALSE).
#' @param QConly (logical) Whether only QC samples should be used for fitting
#'   the normalization model (TRUE), or whether also other samples contribute
#'   to the model fit (FALSE).
#' @param QCcheckp (numeric) Cutoff p-value for determining significantly
#'   different fits between QCs and samples separately, versus QCs and samples
#'   combined.
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case,
#'   fitted values are first subtracted from observed values, and the median
#'   observed value is re-added. In the latter case, normalization is achieved
#'   by dividing by the fitted value, and values are centered around one.
#' @param k (numeric) The maximum basis dimension used when fitting GAMs.
#'
#' @returns A list containing normalized intensities (`normVal`) and fitted
#'   values (`predVals`).
#'
#' @import stats
rGAM <- function(dat, datfit, batch, batchwise, QCcheck, QConly,
                QCcheckp, keepScale, k){

  predVals <- numeric(length(dat$y))

  if(length(unique(batch)) > 1){

    # multiple batches, fit per batch
    if(batchwise){
      normVal <- numeric(length(dat$y))
      for(batchid in 1:length(levels(dat$batch))){
        # reset the not.enough.data flag
        not.enough.data <- FALSE

        # fit the model on fitting data only (depends on QCOnly, see above)
        batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
        batchDat <- datfit[batchIds, ]
        # but predict on all batch data
        allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
        allBatchDat <- dat[allBatchIds, ]

        # adjust k.batch to account for missing values
        #   i.e., the number of basis functions can be lowered if
        #   insufficient data is available for GAM fitting in the given batch
        # remember: batchDat has no missing values, as only complete cases
        #   are retained
        # also, k.batch should be in proportion to the number of observations
        #   heuristic, not more than 1/4 the number of observations, to
        #   prevent overfitting
        k.batch <- length(batchDat$y[batchDat$weight != 0]) - 3
        if(k.batch > k) k.batch <- k
        if(k.batch > nrow(batchDat)/4) k.batch <- round(nrow(batchDat)/4)

        # 0-3 non-missing observations in batch: return NAs
        if(k.batch < 1){
          not.enough.data <- TRUE
        } else {
          # fit/refit
          rGAM <- fitGAM(
            formula = y ~ s(x, k = k.batch),
            data = batchDat,
            weights = batchDat$weights,
            model = "rGAM"
          )

          if(QCcheck & !QConly){
            rGAM2 <- fitGAM(
              formula = y ~ isQC + s(x, k = k.batch, by = isQC),
              data = batchDat,
              weights = batchDat$weights,
              model = "rGAM"
            )
            # if QCs differ significantly from samples, refit using samples
            #   only
            # if NA (fitting issue), also refit using samples only
            QCp <- anova(rGAM, rGAM2, test = "Chisq")$`Pr(>Chi)`[2]
            refit.samples <- is.na(QCp) || QCp < QCcheckp

            if(refit.samples){
              batchDat <- batchDat[batchDat$type != "QC",]

              # take into account that insufficient data may remain, so that
              #   again k needs to be lowered
              new.k <- ifelse(
                k.batch > (nrow(batchDat) - 3),
                nrow(batchDat) - 3,
                k.batch
              )
              if(new.k > nrow(batchDat)/4) new.k <- nrow(batchDat)/4

              # 0-3 non-missing observations in batch: return NAs
              if(new.k < 1){
                not.enough.data <- TRUE
              } else {
                rGAM <- fitGAM(
                  formula = y ~ s(x, k = new.k),
                  data = batchDat,
                  weights = batchDat$weights,
                  model = "rGAM"
                )
              }
            }
          }
        }
        # if enough data, predict and normalize
        if(!not.enough.data){
          preds <- predict(rGAM, newdata = allBatchDat)
          predVals[allBatchIds] <- preds

          if(keepScale){
            normVal[allBatchIds] <- allBatchDat$y  - preds
          } else {
           normVal[allBatchIds] <- allBatchDat$y / preds
          }
        # if not enough data, write NAs
        } else {
          predVals[allBatchIds] <- NA
          normVal[allBatchIds] <- NA
        }
      }
      if(keepScale){
        normVal <- normVal + mean(dat$y, na.rm = TRUE)
      }

    # multiple batches, single fit
    } else {
      rGAM <- fitGAM(
        formula = y ~ batch + s(x, k = k, by = batch),
        data = datfit,
        weights = datfit$weights,
        model = "rGAM"
      )
      if(QCcheck & !QConly){
        rGAM2 <- fitGAM(
          formula = y ~ batch*isQC +
            s(x, k = k, by = interaction(batch, isQC)),
          data = datfit,
          weights = datfit$weights,
          model = "rGAM"
        )
        # if QCs differ significantly from samples, refit using samples only
        # if NA (fitting issue), also refit using samples only
        QCp <- anova(rGAM, rGAM2, test = "Chisq")$`Pr(>Chi)`[2]
        refit.samples <- is.na(QCp) || QCp < QCcheckp

        if(refit.samples){
          datfit <- dat[dat$type != "QC",]
          rGAM <- fitGAM(
            formula = y ~ batch + s(x, k = k, by = batch),
            data = datfit,
            weights = datfit$weights,
            model = "rGAM"
          )
        }
      }
      predVals <- predict(rGAM, newdata = dat)
      if(keepScale){
        normVal <- dat$y  - predVals + mean(dat$y, na.rm = TRUE)
      } else {
        normVal <- dat$y/predVals
      }
    }

  # single batch
  } else {
    rGAM <- fitGAM(
      formula = y ~ s(x, k = k),
      data = datfit,
      weights = datfit$weights,
      model = "rGAM"
    )
    if(QCcheck & !QConly){
      rGAM2 <- fitGAM(
        formula = y ~ isQC + s(x, k = k, by = isQC),
        data = datfit,
        weights = datfit$weights,
        model = "rGAM"
      )
      # if QCs differ significantly from samples, refit using samples only
      # if NA (fitting issue), also refit using samples only
      QCp <- anova(rGAM, rGAM2, test = "Chisq")$`Pr(>Chi)`[2]
      refit.samples <- is.na(QCp) || QCp < QCcheckp

      if(refit.samples){
        datfit <- dat[dat$type != "QC",]
        new.k <- ifelse(k > nrow(datfit), nrow(datfit) - 3, k)
        if(new.k > nrow(datfit)/4) new.k <- nrow(datfit)/4

        rGAM <- fitGAM(
          formula = y ~ s(x, k = new.k),
          data = datfit,
          weights = datfit$weights,
          model = "rGAM"
        )
      }
    }
    predVals <- predict(rGAM, newdata = dat)
    if(keepScale){
      normVal <- dat$y  - predVals + mean(dat$y, na.rm = TRUE)
    } else {
      normVal <- dat$y/predVals
    }
  }

  return(list(normVal = normVal, predVals = predVals))
}

#' Normalize intensities using the scaled-t generalized additive model (tGAM).
#'
#' @param dat (data.frame) Prepared data containing all sample intensities and
#'   metadata.
#' @param datfit (data.frame) Complete observations used for fitting the
#'   normalization model.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs.
#' @param batchwise (logical) Whether to fit batchwise generalized additive
#'   models (GAMs).
#' @param QCcheck (logical) Whether to check for significantly different GAM
#'   fits between quality control (QC) samples and other samples (TRUE) or not
#'   (FALSE).
#' @param QConly (logical) Whether only QC samples should be used for fitting
#'   the normalization model (TRUE), or whether also other samples contribute
#'   to the model fit (FALSE).
#' @param QCcheckp (numeric) Cutoff p-value for determining significantly
#'   different fits between QCs and samples separately, versus QCs and samples
#'   combined.
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case,
#'   fitted values are first subtracted from observed values, and the median
#'   observed value is re-added. In the latter case, normalization is achieved
#'   by dividing by the fitted value, and values are centered around one.
#' @param k (numeric) The maximum basis dimension used when fitting GAMs.
#'
#' @returns A list containing normalized intensities (`normVal`) and fitted
#'   values (`predVals`).
#'
#' @importFrom methods is
#' @importFrom callr r
#' @import stats
tGAM <- function(dat, datfit, batch, batchwise, QCcheck, QConly,
                QCcheckp, keepScale, k){

  predVals <- numeric(length(dat$y))

  # multiple batches
  if(length(unique(batch)) > 1){

    # fit per batch
    if(batchwise){
      normVal <- numeric(length(dat$y))
      for(batchid in 1:length(levels(dat$batch))){
        # reset not.enough.data flag
        not.enough.data <- FALSE

        # fit the model on fitting data only (depends on QCOnly, see above)
        batchIds <- which(datfit$batch == levels(datfit$batch)[batchid])
        batchDat <- datfit[batchIds, ]
        # but predict on all batch data
        allBatchIds <- which(dat$batch == levels(dat$batch)[batchid])
        allBatchDat <- dat[allBatchIds, ]

        # adjust k.batch to account for missing values
        #   i.e., the number of basis functions can be lowered if
        #   insufficient data is available for GAM fitting in the given batch
        # remember: batchDat has no missing values, as only complete cases
        #   are retained
        # also, k.batch should be in proportion to the number of observations
        #   heuristic, not more than 1/4 the number of observations, to
        #   prevent overfitting
        k.batch <- length(batchDat$y[batchDat$weight != 0]) - 3
        if(k.batch > k) k.batch <- k
        if(k.batch > nrow(batchDat)/4) k.batch <- round(nrow(batchDat)/4)

        # 0-3 non-missing observations in batch: return NAs
        if(k.batch < 1){
          not.enough.data <- TRUE
        } else {
          # fit/refit
          tGAM <- fitGAM(
            formula = y ~ s(x, k = k.batch),
            data = batchDat,
            weights = batchDat$weights,
            model = "tGAM"
          )
          if(QCcheck & !QConly){
            # complex model rarely crashes R when few QCs/samples in a batch
            #  circumvent this by calling an external R process within a try
            #  if fails, fit to samples only to salvage
            tGAMw <- fitGAM(
              formula = y ~ s(x, k = k.batch),
              data = batchDat,
              model = "tGAM"
            )
            tGAM2 <- NULL
            tGAM2 <- tryCatch({
              callr::r(function(batchDat, k.batch) {
                tryCatch({
                  mgcv::gam(y ~ isQC + s(x, k = k.batch, by = isQC),
                            data = batchDat,
                            method = "REML",
                            family = mgcv::scat())
                }, error = function(e) NULL)
              }, args = list(batchDat = batchDat, k.batch = k.batch))
            }, error = function(e) NULL)
            if(is(tGAM2)[1] == "gam"){
              QCp <- anova(tGAMw, tGAM2, test = "Chisq")$`Pr(>Chi)`[2]
            }

            refit.samples <- is.na(QCp) || QCp < QCcheckp

            if(refit.samples){
              batchDat <- batchDat[batchDat$type != "QC",]

              # take into account that insufficient data may remain, so that
              #   again k needs to be lowered
              new.k <- ifelse(
                k.batch > (nrow(batchDat) - 3),
                nrow(batchDat) - 3,
                k.batch
              )
              if(new.k > nrow(batchDat)/4) new.k <- nrow(batchDat)/4

              # 0-3 non-missing observations in batch: return NAs
              if(new.k < 1){
                not.enough.data <- TRUE
              } else {
                tGAM <- fitGAM(
                  formula = y ~ s(x, k = new.k),
                  data = batchDat,
                  weights = batchDat$weights,
                  model = "tGAM"
                )
              }
            }
          }
        }
        # if enough data
        if(!not.enough.data){
          preds <- predict(tGAM, newdata = allBatchDat)
          predVals[allBatchIds] <- preds

          if(keepScale){
            normVal[allBatchIds] <- allBatchDat$y  - preds
          } else {
            normVal[allBatchIds] <- allBatchDat$y / preds
          }
        # if not enough data
        } else {
          normVal[allBatchIds] <- NA
          predVals[allBatchIds] <- NA
        }
      }
      if(keepScale){
        normVal <- normVal + mean(dat$y, na.rm = TRUE)
      }

    # cross-batch normalisation (one fit)
    } else {
      tGAM <- fitGAM(
        formula = y ~ batch + s(x, k = k, by = batch),
        data = datfit,
        weights = datfit$weights,
        model = "tGAM"
      )
      if(QCcheck & !QConly){
        tGAMw <- fitGAM(
          formula = y ~ batch + s(x, k = k, by = batch),
          data = datfit,
          model = "tGAM"
        )
        tGAM2 <- fitGAM(
          formula = y ~ batch*isQC +
            s(x, k = k, by = interaction(batch, isQC)),
          data = datfit,
          weights = datfit$weights,
          model = "tGAM"
        )
        # if QCs differ significantly from samples, refit using samples only
        # if NA (fitting issue), also refit using samples only
        QCp <- anova(tGAMw, tGAM2, test = "Chisq")$`Pr(>Chi)`[2]
        refit.samples <- is.na(QCp) || QCp < QCcheckp

        if(refit.samples){
          datfit <- dat[dat$type != "QC",]
          tGAM <- fitGAM(
            formula = y ~ batch + s(x, k = k, by = batch),
            data = datfit,
            weights = datfit$weights,
            model = "tGAM"
          )
        }
      }
      predVals <- predict(tGAM, newdata = dat)
      if(keepScale){
        normVal <- dat$y  - predVals + mean(dat$y, na.rm = TRUE)
      } else {
        normVal <- dat$y / predVals
      }
    }

  # single batch
  } else {
    tGAM <- fitGAM(
      formula = y ~ s(x, k = k),
      data = datfit,
      weights = datfit$weights,
      model = "tGAM"
    )
    if(QCcheck & !QConly){
      tGAMw <- fitGAM(
        formula = y ~ s(x, k = k),
        data = datfit,
        model = "tGAM"
      )
      tGAM2 <- fitGAM(
        formula = y ~ isQC + s(x, k = k, by = isQC),
        data = datfit,
        model = "tGAM"
      )
      # if QCs differ significantly from samples, refit using samples only
      # if NA (fitting issue), also refit using samples only
      QCp <- anova(tGAMw, tGAM2, test = "Chisq")$`Pr(>Chi)`[2]
      refit.samples <- is.na(QCp) || QCp < QCcheckp

      if(refit.samples){
        datfit <- dat[dat$type != "QC",]
        new.k <- ifelse(k > nrow(datfit), nrow(datfit) - 3, k)
        if(new.k > nrow(datfit)/4) new.k <- nrow(datfit)/4

        tGAM <- fitGAM(
          formula = y ~ s(x, k = new.k),
          data = datfit,
          weights = datfit$weights,
          model = "tGAM"
        )
      }
    }
    predVals <- predict(tGAM, newdata = dat)
    if(keepScale){
      normVal <- dat$y  - predVals + mean(dat$y, na.rm = TRUE)
    } else {
      normVal <- dat$y / predVals
    }
  }

  return(list(normVal = normVal, predVals = predVals))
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
#' @param order (numeric) Injection order of the samples. May be NULL if the
#'   column order is chronological and no samples are omitted. If not
#'   chronological, the argument's length should equal the number of samples.
#'   Default NULL.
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
#'  other value). May be NULL, if QCOnly is set to FALSE. Default NULL.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs. May be NULL, in which case
#'   samples are presumed to belong to a single batch. Default NULL.
#' @param batchwise (logical) Whether to fit batchwise GAMs. Batchwise fitting
#'   may result in significant speed gains for complex experiments with many
#'   batches, especially when QCcheck is set to TRUE. Note that this changes the
#'   QCcheck hypothesis test from a per-batch test (TRUE) to cross-batch tests
#'   (FALSE). Default TRUE.
#' @param weights (numeric) Vector of length the number of samples, indicating
#'   what weight should be attributed to each sample when fitting the
#'   normalization model. Can be NULL, in which case all samples will be
#'   assigned equal weight. Note: when fitting only to QC samples, the QCOnly
#'   approach will be faster. Weights are only used for the rGAM and tGAM
#'   models, and ignored otherwise. Default NULL.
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
#' @param plotdir (character) File location of plots (or NULL for no plots).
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
#' @returns Normalized intensities for the compound.
metanormWorker <- function(raw, order, keepScale, QConly, QCcheck, QCcheckp,
                           changepoints, type, batch, batchwise, weights, model,
                           k, cv, plotdir, plottype, i){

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
  if(model %in% c("tGAM", "rGAM") & changepoints){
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
  if(((length(datfit$y) - 3) < k) &
     model %in% c("tGAM", "rGAM")
     ){
    k <- length(datfit$y) - 3
    warning(paste0("Too many NAs, reduced basis dimension to k = ", k,
                   " (for compound ", i, ")"))
  }

  ######################################################
  # Start of normalization section, different methods:
  # rGAM, tGAM, rLOESS, QC-RLSC, QC-RSC
  ######################################################
  if(model == "rGAM"){
    norm.result <- rGAM(
      dat = dat,
      datfit = datfit,
      batch = batch,
      batchwise = batchwise,
      QCcheck = QCcheck,
      QConly = QConly,
      QCcheckp = QCcheckp,
      keepScale = keepScale,
      k = k
    )
  } else if(model == "tGAM"){
    norm.result <- tGAM(
      dat = dat,
      datfit = datfit,
      batch = batch,
      batchwise = batchwise,
      QCcheck = QCcheck,
      QConly = QConly,
      QCcheckp = QCcheckp,
      keepScale = keepScale,
      k = k
    )
  } else if(model == "rLOESS"){
    norm.result <- rLOESS(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else if(model == "QC-RLSC"){
    norm.result <- QCRLSC(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else if(model == "QC-RSC"){
    norm.result <- QCRSC(
      dat = dat,
      datfit = datfit,
      cv = cv,
      keepScale = keepScale
    )
  } else {
    stop(paste0("unsupported method (", model, ")"))
  }

  normVal <- norm.result$normVal
  predVals <- norm.result$predVals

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
          col = "darkgrey"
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
          col = "darkgrey"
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

  return(normVal)
}

#' Main metanorm function
#'
#' @param mat (numeric) Numerical matrix, columns containing samples, and rows
#'   containing compounds
#' @param order (numeric) Injection order of the samples. May be NULL if the
#'   column order is chronological and no samples are omitted. If not
#'   chronological, or if samples were omitted, the argument's length should
#'   equal the number of samples. Default NULL.
#' @param keepScale (logical) Whether the original intensity scale should be
#'   retained, or whether rescaling can be performed. In the former case, fitted
#'   values are first subtracted from observed values, and the median observed
#'   value is re-added. In the latter case, normalization is achieved by
#'   dividing by the fitted value, and values are centered around one. Default
#'   TRUE.
#' @param QConly (logical) Whether only QC samples should be used for fitting
#'   the normalization model (FALSE), or whether also other samples contribute
#'   to the model fit (TRUE). Sample contributions can be modified by the
#'   parameter 'weights'. Default FALSE.
#' @param QCcheck (logical) Whether to check for significantly different GAM
#'   fits between QCs and samples (TRUE) or not (FALSE). In the case of
#'   significantly different fits, QC samples are omitted and data normalized
#'   using the sample data only. Note: tGAM models do not allow for hypothesis
#'   testing with weights, therefor, with model = "tGAM", weights are ignored
#'   when checking for differences between QCs and samples. Default FALSE.
#' @param QCcheckp (numeric) Cutoff p-value for determining significantly
#'   different fits between QCs and samples separately, versus QCs and samples
#'   combined. Default 0.1.
#' @param changepoints (logical) Whether to check for significant changepoints
#'   within batches (TRUE) or not (FALSE). Only for tGAM/rGAM. Default FALSE.
#' @param type (character) Whether the sample is a QC (value 'QC') or not (any
#'   other value). May be NULL, if 'QCOnly' is set to FALSE. Default NULL.
#' @param batch (character) Vector of length the number of samples, indicating
#'   for each sample to which batch it belongs. May be NULL, in which case
#'   samples are presumed to belong to a single batch. Default NULL.
#' @param batchwise (logical) Whether to fit batchwise GAMs. Batchwise fitting
#'   may result in significant speed gains for complex experiments with many
#'   batches, especially when QCcheck is set to TRUE. Note that this changes the
#'   QCcheck hypothesis test from a per-batch test (TRUE) to cross-batch tests
#'   (FALSE). Default TRUE.
#' @param weights (numeric) Vector of length the number of samples, indicating
#'   what weight should be attributed to each sample when fitting the
#'   normalization model. Can be NULL, in which case all samples will be
#'   assigned equal weight. Note: when fitting only to QC samples, the 'QCOnly'
#'   approach will be faster. Weights are only used for the rGAM and tGAM
#'   models, and ignored otherwise. Default NULL.
#' @param model (character) One of 'rGAM', a robustified Gaussian GAM; 'tGAM',
#'   a scaled-t GAM; 'QC-RLSC', as in Dunn et al. (2011); 'QC-RSC', as in
#'   Kirwan et al. (2013); or 'rLOESS', a robustified version of QC-RLSC.
#'   Default: tGAM.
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
#' @param plotdir (character) When not set to NULL, a plot of intensities before
#'   and after normalization will be generated for each compound. Recommended
#'   for detailed, compound-level evaluation of normalization performance. The
#'   plots are stored in the given directory. Default: NULL.
#' @param plottype (character) File type for writing plots, either "pdf" or
#'   "png", Default: pdf.
#'
#' @returns A matrix of normalized intensities.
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

  row.names.mat <- rownames(mat)
  col.names.mat <- colnames(mat)
  mat <- as.matrix(mat)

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
  } else if(length(type) != ncol(mat)){
    stop(
      paste0(
        "'type' should be NULL or its length should equal the number of ",
        "samples ('mat' number of columns)"
      )
    )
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
    counts.per.batch <- t(
      rowsum(t(!is.na(mat[, type == "QC"])) * 1, group = batch[type == "QC"])
    )
    min.complete.cases <- apply(counts.per.batch, 1, min) - 3
    if(sum(k>min.complete.cases) > 0){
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
    counts.per.batch <- t(
      rowsum(t(!is.na(mat)) * 1, group = batch)
    )
    min.complete.cases <- apply(counts.per.batch, 1, min) - 3
    if(sum(k>min.complete.cases) > 0){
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
  result <- do.call(rbind, result)

  rows.with.new.NAs <- which(
    rowSums(is.na(result)) > rowSums(is.na(mat))
  )

  if(length(rows.with.new.NAs) > 0){
    message(
      paste0(
        "NAs introduced for rows ",
        paste(rows.with.new.NAs, collapse = ", "),
        ": the general cause is too many NAs to allow meaningful batch and ",
        "drift effect correction"
      )
    )
  }

  rownames(result) <- row.names.mat
  colnames(result) <- col.names.mat
  return(result)
}
