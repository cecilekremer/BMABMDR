
###############################################################################
## print and summary methods for the output of a covariate analysis
##
## The output of full.laplace_MA_Cov(), full.laplace_MA_Q_Cov(), sampling_MA_Cov()
## and sampling_MA_Q_Cov() has class c("BMADRCov", "LP") or c("BMADRCov", "BS").
## It has a different structure from the output without covariate (one BMD per
## covariate level, a selected submodel per dose-response model), so it has its
## own methods instead of print.BMADR() / summary.BMADR().
###############################################################################


#' Function to check if object is the output of a covariate analysis
#'
#' @param x any R object
#'
#' @return TRUE if object is of class BMADRCov, FALSE otherwise
#'
#' @examples
#'  x <- c(1, 5, 4)
#'  is.BMADRCov(x)
#'
#' @export is.BMADRCov
#'
is.BMADRCov <- function(x) {
  inherits(x, "BMADRCov")
}


# quantal output is recognised by the model names
.is_quantal_cov <- function(mod.obj){
  any(grepl('_Q$', names(mod.obj$weights)))
}


#' Print estimated BMDs and model weights for a covariate analysis
#'
#' @param x output of \code{full.laplace_MA_Cov}, \code{full.laplace_MA_Q_Cov}, \code{sampling_MA_Cov} or \code{sampling_MA_Q_Cov}
#' @param incl.excluded logical, also show models that were excluded from the analysis (weight 0). Defaults to FALSE
#' @param digits number of digits for the BMD estimates
#' @param ... further arguments (not used)
#'
#' @description Prints, per dose-response model, the selected covariate submodel, the model weight and the
#'              BMD credible interval per covariate level, followed by the model-averaged BMD per covariate level.
#'              For output based on bridge sampling, the log marginal likelihood and convergence of the selected
#'              submodel are shown as well.
#'
#' @return the printed table is returned invisibly
#'
#' @method print BMADRCov
#' @export
#' @export print.BMADRCov
#'
print.BMADRCov <- function(x, incl.excluded = FALSE, digits = 4, ...) {

  mod.obj <- x
  tab <- mod.obj$summary

  if(!incl.excluded) tab <- tab[!is.na(tab$Submodel) & tab$Weight > 0, , drop = FALSE]
  if(nrow(tab) == 0){
    message('None of the models were included in the analysis.')
    return(invisible(tab))
  }

  num <- intersect(c('BMDL', 'BMD', 'BMDU', 'logml', 'Submodel.weight', 'Divergent'), names(tab))
  tab[num] <- lapply(tab[num], function(v) signif(v, digits))

  message('Estimated BMDs and weights per model (covariate analysis, ',
          if(identical(mod.obj$weight_type, 'BS')) 'bridge sampling' else 'Laplace', ')')
  print(knitr::kable(tab, row.names = FALSE))

  message('\nModel averaged BMD', if(nrow(mod.obj$MA) > 1) ' per covariate level' else '')
  print(knitr::kable(signif(mod.obj$MA, digits)))

  invisible(tab)
}


#' Summary of a covariate analysis
#'
#' @param object output of \code{full.laplace_MA_Cov}, \code{full.laplace_MA_Q_Cov}, \code{sampling_MA_Cov} or \code{sampling_MA_Q_Cov}
#' @param incl.excluded logical, also include models that were excluded from the analysis (weight 0). Defaults to FALSE
#' @param ... further arguments (not used)
#'
#' @description Returns the model-averaged BMD per covariate level, the per-model results (selected submodel,
#'              weight, BMD credible interval), the posterior medians of the parameters of each selected submodel
#'              and, for output based on bridge sampling, the submodel weights per dose-response model.
#'
#' @return `ModelAverage` model averaged BMD credible interval per covariate level
#' @return `BMDWeights` per-model selected submodel, weight and BMD credible interval
#' @return `SubmodelWeights` (bridge sampling only) submodel log marginal likelihoods, weights and diagnostics per dose-response model
#' @return `ModelParameters` posterior medians of the parameters of each selected submodel
#' @return `BMR` the BMR used in the analysis
#'
#' @method summary BMADRCov
#' @export
#' @export summary.BMADRCov
#'
summary.BMADRCov <- function(object, incl.excluded = FALSE, ...) {

  mod.obj <- object

  tab <- mod.obj$summary
  if(!incl.excluded) tab <- tab[!is.na(tab$Submodel) & tab$Weight > 0, , drop = FALSE]

  modelnames <- names(mod.obj$weights)
  incl <- if(incl.excluded) modelnames else modelnames[mod.obj$weights > 0]

  ## posterior medians of the parameters of the selected submodels
  pars <- stats::setNames(lapply(incl, function(m) mod.obj[[paste0('par', m)]]), incl)
  pars <- pars[!vapply(pars, is.null, logical(1))]

  out <- list(ModelAverage = mod.obj$MA,
              BMDWeights = tab)

  if(!is.null(mod.obj$submodels)){
    sub <- mod.obj$submodels[incl]
    out$SubmodelWeights <- sub[!vapply(sub, is.null, logical(1))]
  }

  out$ModelParameters <- pars
  out$BMR <- mod.obj$q

  out
}
