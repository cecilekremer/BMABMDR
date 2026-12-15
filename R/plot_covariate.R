
###############################################################################
## plot method for the output of a covariate analysis
##
## Counterpart of plot.BMADR() for objects of class BMADRCov. The fit of a single
## dose-response model is drawn by basic.plot() / basic.plotQ(); the BMD credible
## intervals, the model weights and the model-averaged dose-response curve are
## shown per covariate level.
###############################################################################


# Parameters of the selected submodel of one model, for covariate level i, in the order
# expected by the DRM functions. Same selection as in basic.plot() / basic.plotQ(), but by
# name rather than by position. Returns NULL if the parameters are not available.
.cov_pars_for_level <- function(model_pars, submodel, i, quantal){

  if(is.null(model_pars) || is.na(submodel)) return(NULL)

  nm <- if(quantal){
    switch(submodel,
           background = c(paste0('par1[', i, ']'), 'par2[1]', 'par3[1]'),
           BMD_d      = c('par1[1]', paste0('par2[', i, ']'), paste0('par3[', i, ']')),
           all        = c(paste0('par1[', i, ']'), paste0('par2[', i, ']'), paste0('par3[', i, ']')),
           none       = c('par1', 'par2', 'par3'),
           NULL)
  }else{
    switch(submodel,
           a_sigma2 = c(paste0('par1[', i, ']'), 'par2[1]', 'par3', 'par4[1]'),
           BMD_d    = c('par1[1]', paste0('par2[', i, ']'), 'par3', paste0('par4[', i, ']')),
           all      = c(paste0('par1[', i, ']'), paste0('par2[', i, ']'), 'par3', paste0('par4[', i, ']')),
           none     = c('par1', 'par2', 'par3', 'par4'),
           NULL)
  }

  if(is.null(nm) || !all(nm %in% names(model_pars))) return(NULL)
  unname(model_pars[nm])
}


# Model-averaged dose-response curve per covariate level, on the scaled dose grid dgr.
# The curve of each included model is evaluated with the posterior medians of its selected
# submodel and averaged with the model weights.
.cov_ma_curve <- function(mod.obj, dgr, covar, increasing, quantal){

  wts <- mod.obj$weights
  incl <- names(wts)[!is.na(wts) & wts > 0]
  tab <- mod.obj$summary

  curves <- vector('list', length(covar))
  wsum <- rep(0, length(covar))
  for(k in seq_along(covar)) curves[[k]] <- rep(0, length(dgr))

  skipped <- character(0)

  for(m in incl){

    sm <- tab$Submodel[as.character(tab$Model) == m][1]
    pars_all <- mod.obj[[paste0('par', m)]]

    DRM <- tryCatch(if(quantal) get(paste0('DRM.', m))
                    else get(paste0('DRM.', m, if(increasing) 'I' else 'D')),
                    error = function(e) NULL)
    if(is.null(DRM)){ skipped <- c(skipped, m); next }

    ok <- TRUE
    ycurves <- vector('list', length(covar))
    for(k in seq_along(covar)){
      pars <- .cov_pars_for_level(pars_all, sm, k, quantal)
      if(is.null(pars)){ ok <- FALSE; break }
      y <- tryCatch(if(quantal) DRM(par = pars, dgr, mod.obj$q)
                    else DRM(par = pars, dgr, mod.obj$q, mod.obj$shift),
                    error = function(e) NULL)
      if(is.null(y) || length(y) != length(dgr) || !any(is.finite(y))){ ok <- FALSE; break }
      # lognormal models are fitted on the log scale
      if(!quantal && grepl('_LN', m)) y <- exp(y)
      ycurves[[k]] <- y
    }
    if(!ok){ skipped <- c(skipped, m); next }

    for(k in seq_along(covar)){
      curves[[k]] <- curves[[k]] + wts[[m]] * ycurves[[k]]
      wsum[k] <- wsum[k] + wts[[m]]
    }
  }

  if(all(wsum == 0)) return(list(df = NULL, skipped = skipped))

  df <- do.call(rbind, lapply(seq_along(covar), function(k){
    data.frame(dose = dgr, y = curves[[k]]/wsum[k], cov = covar[k])
  }))

  list(df = df, skipped = skipped)
}


#' Plots for a covariate analysis
#'
#' @param x output of \code{full.laplace_MA_Cov}, \code{full.laplace_MA_Q_Cov}, \code{sampling_MA_Cov} or \code{sampling_MA_Q_Cov}
#' @param model_name model for which the fit should be plotted in \code{model_fit} (one of \code{get_models()}). Defaults to the model with the highest weight
#' @param increasing logical indicating whether the continuous data are increasing (T) or decreasing (F). Defaults to the direction of the observed means; ignored for quantal data
#' @param dose_lab label for the dose axis
#' @param resp_lab label for the response axis
#' @param all logical argument to indicate if all plots should be displayed in the same window. Defaults to FALSE
#' @param title title of the plot (if all = TRUE)
#' @param ... further arguments (not used)
#'
#' @description Returns a list of plots for a covariate analysis:
#'              \describe{
#'                \item{\code{BMDs}}{BMD credible interval per model and covariate level, with the model-averaged interval added}
#'                \item{\code{weights}}{model weights, labelled with the selected covariate submodel}
#'                \item{\code{model_fit}}{fit of one dose-response model per covariate level, drawn by \code{basic.plot} or \code{basic.plotQ}}
#'                \item{\code{MA_fit}}{model-averaged dose-response curve per covariate level, with the observed means and the model-averaged BMD interval}
#'              }
#'
#'              The model-averaged curve is the weighted average of the curves of the included models, each
#'              evaluated with the posterior medians of its selected submodel. For continuous endpoints the
#'              curves of lognormal models describe the geometric mean, so when both Normal and lognormal models
#'              have weight the averaged curve mixes the two scales; the observed arithmetic means are shown.
#'
#' @examples
#' \dontrun{
#' FLBMD <- full.laplace_MA_Cov(data = ind.data, prior.weights = c(rep(1,4), rep(0,12)),
#'                              sumstats = FALSE, q = 0.5, prior.d = 'N11')
#' p <- plot(FLBMD)
#' p$BMDs
#' p$MA_fit
#' p$model_fit
#' }
#'
#' @return A list of plots (see description)
#'
#' @method plot BMADRCov
#' @export
#' @export plot.BMADRCov
#'
plot.BMADRCov <- function(x, model_name = NULL, increasing = NULL,
                          dose_lab = "", resp_lab = "Response",
                          all = FALSE, title = "", ...) {

  mod.obj <- x
  quantal <- .is_quantal_cov(mod.obj)

  BMDL <- BMDU <- BMD <- Model <- Covariate <- Weight <- Submodel <- NULL
  cov <- x2 <- y <- s <- n <- ymin <- ymax <- NULL
  resp <- ypos <- BMDL2 <- BMD2 <- BMDU2 <- NULL

  ## ---- model to plot the fit for -------------------------------------------
  wts <- mod.obj$weights
  if(all(is.na(wts)) || max(wts, na.rm = TRUE) <= 0){
    stop('None of the models were included in the analysis, so there is nothing to plot.')
  }
  if(is.null(model_name)) model_name <- names(wts)[which.max(wts)]
  if(!model_name %in% names(wts)) stop(gettextf('model_name should be one of: %s', paste(names(wts), collapse = ', ')))

  ## ---- direction of the response (continuous only) -------------------------
  dat <- mod.obj$data
  if(!quantal && is.null(increasing)){
    increasing <- stats::weighted.mean(dat$y[dat$x == max(dat$x)], dat$n[dat$x == max(dat$x)]) >=
      stats::weighted.mean(dat$y[dat$x == min(dat$x)], dat$n[dat$x == min(dat$x)])
    message('increasing = ', increasing, ' (derived from the observed means); set `increasing` to override.')
  }

  covar <- as.character(unique(dat$cov))

  ## ---- BMD credible intervals per model and covariate level ----------------
  tab <- mod.obj$summary
  tab <- tab[!is.na(tab$Submodel) & tab$Weight > 0 & !is.na(tab$BMD), , drop = FALSE]
  if(nrow(tab) == 0) stop('No model with a BMD estimate was included in the analysis, so there is nothing to plot.')
  tab$Covariate <- as.factor(as.character(tab$Covariate))

  ma <- as.data.frame(mod.obj$MA)
  ma$Covariate <- if(nrow(mod.obj$MA) > 1) rownames(mod.obj$MA) else levels(tab$Covariate)[1]
  lev <- c('Model Averaged', rev(names(wts)))
  tab$Model <- factor(as.character(tab$Model), levels = lev)
  ma$Model <- factor('Model Averaged', levels = lev)
  ma$Covariate <- as.factor(as.character(ma$Covariate))

  pd <- ggplot2::position_dodge(width = 0.6)
  dose_ttl <- if(nzchar(dose_lab)) paste0('Dose (', dose_lab, ')') else 'Dose'

  pBMDs <- ggplot2::ggplot(tab, ggplot2::aes(x = BMD, y = Model, colour = Covariate)) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = BMDL, xmax = BMDU), position = pd,
                            height = 0.4, linewidth = 1.2) +
    ggplot2::geom_point(position = pd, size = 3) +
    ggplot2::geom_errorbarh(data = ma, ggplot2::aes(xmin = BMDL, xmax = BMDU), position = pd,
                            height = 0.4, linewidth = 1.2) +
    ggplot2::geom_point(data = ma, position = pd, size = 4, shape = 18) +
    ggplot2::labs(x = if(nzchar(dose_lab)) paste0('BMD (', dose_lab, ')') else 'BMD',
                  y = '', colour = 'Covariate') +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 10, face = 'bold'),
                   axis.title = ggplot2::element_text(size = 13, face = 'bold'),
                   legend.position = 'top', legend.direction = 'horizontal')

  ## ---- model weights, labelled with the selected submodel ------------------
  sub <- tab[!duplicated(as.character(tab$Model)), c('Model', 'Weight', 'Submodel')]
  sub$Model <- factor(as.character(sub$Model), levels = rev(names(wts)))

  pWeights <- ggplot2::ggplot(sub, ggplot2::aes(x = Weight, y = Model)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = Weight, yend = Model),
                          colour = 'grey70', linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(colour = Submodel), size = 4) +
    ggplot2::labs(x = 'Weight', y = '', colour = 'Selected submodel') +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 10, face = 'bold'),
                   axis.title = ggplot2::element_text(size = 13, face = 'bold'),
                   legend.position = 'top', legend.direction = 'horizontal')

  ## ---- model-averaged dose-response curve ----------------------------------
  maxDose <- mod.obj$maxDose
  dose <- sort(unique(dat$x))
  dmin <- if(min(dose) == 0) min(dose[dose != 0])/4 else min(dose)
  dgrid <- exp(seq(log(dmin), log(maxDose), length.out = 200))   # original dose scale

  macurve <- .cov_ma_curve(mod.obj, dgrid/maxDose, covar, increasing, quantal)
  if(length(macurve$skipped) > 0){
    warning(gettextf('The model averaged curve excludes the following models, whose parameters could not be used: %s',
                     paste(macurve$skipped, collapse = ', ')))
  }

  if(is.null(macurve$df)){
    warning('The model averaged dose-response curve could not be computed; MA_fit is not available.')
    pMA <- NULL
  }else{

    df <- macurve$df
    df$x2 <- log10(df$dose * maxDose)

    ## observed data, on the same axis as basic.plot()
    obs <- dat
    obs$x2 <- ifelse(obs$x == 0, log10(dmin), log10(obs$x))
    obs$cov <- as.character(obs$cov)
    if(quantal){
      obs$resp <- obs$y/obs$n
      obs$ymin <- obs$resp; obs$ymax <- obs$resp
    }else{
      obs$resp <- obs$y
      obs$ymin <- obs$y - obs$s; obs$ymax <- obs$y + obs$s
    }

    plot.labs <- if(min(dose) == 0) dose else c(0, dose)
    plot.breaks <- if(min(dose) == 0) c(log10(dmin), log10(dose[-1])) else c(log10(dmin), log10(dose))

    ## model-averaged BMD interval, drawn at the bottom of the response range
    bmd <- as.data.frame(mod.obj$MA)
    bmd$cov <- if(nrow(mod.obj$MA) > 1) rownames(mod.obj$MA) else covar[1]
    yr <- range(c(df$y, obs$ymin, obs$ymax), na.rm = TRUE)
    bmd$ypos <- yr[1] - 0.04*diff(yr)*seq_len(nrow(bmd))
    for(v in c('BMDL', 'BMD', 'BMDU')) bmd[[paste0(v, '2')]] <- log10(pmax(bmd[[v]], dmin))

    pMA <- ggplot2::ggplot() +
      ggplot2::geom_line(data = df, ggplot2::aes(x = x2, y = y, colour = cov), linewidth = 1) +
      ggplot2::geom_point(data = obs, ggplot2::aes(x = x2, y = resp, colour = cov), size = 2) +
      ggplot2::geom_errorbar(data = obs, ggplot2::aes(x = x2, ymin = ymin, ymax = ymax, colour = cov),
                             width = NA, linetype = 'dashed') +
      ggplot2::geom_errorbarh(data = bmd,
                              ggplot2::aes(y = ypos, xmin = BMDL2, xmax = BMDU2, colour = cov),
                              height = 0, linewidth = 1.2, inherit.aes = FALSE) +
      ggplot2::geom_point(data = bmd, ggplot2::aes(x = BMD2, y = ypos, colour = cov),
                          size = 3, shape = 18, inherit.aes = FALSE) +
      ggplot2::scale_x_continuous(trans = 'identity', labels = plot.labs, breaks = plot.breaks) +
      ggplot2::labs(x = dose_ttl, y = if(quantal) 'Proportion affected' else resp_lab,
                    colour = 'Covariate',
                    subtitle = 'Model averaged fit; diamond and bar show the model averaged BMD and its credible interval') +
      ggplot2::theme_minimal() +
      ggplot2::theme(axis.text = ggplot2::element_text(size = 10, face = 'bold'),
                     axis.title = ggplot2::element_text(size = 13, face = 'bold'),
                     legend.position = 'top', legend.direction = 'horizontal')
  }

  ## ---- fit of one model per covariate level --------------------------------
  pFit <- if(is.na(wts[model_name]) || wts[model_name] <= 0){
    warning(gettextf('Model %s was not included in the analysis; model_fit is not available', model_name))
    NULL
  }else{
    tryCatch(if(quantal) basic.plotQ(mod.obj, model_name = model_name)
             else basic.plot(mod.obj, model_name = model_name, increasing = increasing),
             error = function(e){
               warning(gettextf('model_fit could not be produced for model %s: %s',
                                model_name, conditionMessage(e)))
               NULL
             })
  }

  out <- list(BMDs = pBMDs, weights = pWeights, model_fit = pFit, MA_fit = pMA)

  if(all){
    pl <- out[!vapply(out, is.null, logical(1))]
    return(ggpubr::annotate_figure(
      ggpubr::ggarrange(plotlist = pl, ncol = 2, nrow = ceiling(length(pl)/2),
                        labels = names(pl)),
      top = ggpubr::text_grob(title, face = 'bold', size = 14)))
  }

  out
}
