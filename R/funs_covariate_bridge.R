###############################################################################
## Covariate analysis with model weights based on bridge sampling (continuous)
##
## Bridge-sampling counterpart of fun_cov_selection() / full.laplace_MA_Cov():
##  - for every dose-response model the four covariate submodels
##    (a_sigma2, BMD_d, all, none) are fitted with MCMC (rstan::sampling),
##  - their log marginal likelihoods are obtained with bridge sampling,
##  - the best submodel per dose-response model is selected based on the
##    posterior submodel probabilities,
##  - model averaging over the 16 dose-response models uses the bridge-sampling
##    marginal likelihoods of the selected submodels.
###############################################################################


#' Normalising-constant correction for bridge sampling of covariate submodels (used internally)
#'
#' @param data data list passed to the stan model (i.e. the \code{$data} element returned by the PREP_DATA functions)
#' @param is_QE4 logical, is this the Quadratic Exponential model (which uses \code{priorSigmaQ})
#' @param quantal logical, quantal (TRUE) or continuous (FALSE, default) data
#'
#' @description The continuous stan models specify the normal priors on \code{par4} (d) and \code{par5} (log precision),
#'              and the quantal stan models the normal prior on \code{par3} (d),
#'              with the \code{~} statement, which drops the normalising constant
#'              \eqn{-\log(\sqrt{2\pi}) - \log(\sigma)} of each prior term. \code{rstan::log_prob()}, which is used by
#'              \code{bridgesampling::bridge_sampler()}, therefore returns an unnormalised log posterior.
#'              Within one model this does not matter, and between the 16 dose-response models without covariate
#'              the dropped constants are identical so they cancel. The covariate submodels however have a
#'              different number of d (and sigma2) parameters (1 or nlevels), so the dropped constants
#'              differ between submodels and must be added back before the marginal likelihoods are compared.
#'              (The PERT priors are user-defined densities and are kept in full; the truncation term of the prior on d
#'              is kept by stan as well.)
#'
#' @return a scalar to be added to the log marginal likelihood returned by \code{bridgesampling::bridge_sampler()}
#'
#' @export bridge_logml_correction
#'
bridge_logml_correction <- function(data, is_QE4 = FALSE, quantal = FALSE){

  Sig <- if(is_QE4) data$priorSigmaQ else data$priorSigma
  n_d <- if(is.null(data$nlevels_d)) 1 else data$nlevels_d         # number of d parameters

  if(quantal){
    # only the prior on d (par3) is normal
    return(- n_d * (0.5*log(2*pi) + log(Sig[3, 3])))
  }

  n_s <- if(is.null(data$nlevels_sigma)) 1 else data$nlevels_sigma # number of par5 (sigma2) parameters

  - n_d * (0.5*log(2*pi) + log(Sig[4, 4])) - n_s * (0.5*log(2*pi) + log(Sig[5, 5]))
}


#' Function to perform MCMC sampling for a dose-response model with covariate effect (used internally)
#'
#' @param mod stan model with covariate effect (e.g. \code{stanmodels$mE4COV})
#' @param data list containing the data to be passed to the stan model file
#' @param stv list of starting values
#' @param nrchains number of MCMC chains
#' @param nriterations number of MCMC iterations per chain
#' @param warmup number of MCMC iterations for warmup
#' @param delta adapt_delta value for the HMC in stan. See \link[rstan]{sampling} for more details
#' @param treedepth tree_depth value for the HMC in stan. See \link[rstan]{sampling} for more details
#' @param seed random seed for reproducibility
#' @param is_QE4 logical, is this the Quadratic Exponential model
#' @param max.attempts maximum number of attempts (with new initial values) before giving up
#'
#' @description Initial values are based on the posterior mode (obtained with \code{fun_optimCov()}),
#'              jittered per chain and kept inside the prior support.
#'
#' @return An object of S4 class \code{stanfit}, or \code{NULL} if sampling failed.
#'
#' @export fun_samplingCov
#'
fun_samplingCov <- function(mod, data, stv,
                            nrchains = 3, nriterations = 3000, warmup = 1000,
                            delta = 0.8, treedepth = 10, seed = 123,
                            is_QE4 = FALSE, max.attempts = 5){

  set.seed(seed)
  td <- if(is_QE4) data$truncdQ else data$truncd

  lens <- c(par1 = data$nlevels_a, par2 = data$nlevels_BMD,
            pars3i = data$is_increasing, pars3d = data$is_decreasing,
            par4 = data$nlevels_d, par5 = data$nlevels_sigma)

  ## starting point: posterior mode (same optimiser as used for the Laplace approach)
  opt <- tryCatch(fun_optimCov(mod, data, stv, ndraws = 100, seed = seed, pvec = c(0.05, 0.5, 0.95)),
                  error = function(e) NULL)

  if(inherits(opt, 'stanfitOptim')){
    p <- opt$par
    base <- lapply(names(lens), function(nm){
      len <- lens[[nm]]
      if(len == 0) return(numeric(0))
      v <- p[paste0(nm, '[', seq_len(len), ']')]
      if(anyNA(v)) v <- rep_len(as.numeric(stv[[nm]]), len)
      unname(v)
    })
  }else{
    base <- lapply(names(lens), function(nm){
      len <- lens[[nm]]
      if(len == 0) return(numeric(0))
      rep_len(as.numeric(stv[[nm]]), len)
    })
  }
  names(base) <- names(lens)

  ## keep a value strictly inside (lo, hi)
  clamp <- function(v, lo, hi){
    if(length(v) == 0) return(v)
    lo <- rep_len(lo, length(v)); hi <- rep_len(hi, length(v))
    ok <- is.finite(lo) & is.finite(hi) & hi > lo
    eps <- 1e-6 * (hi - lo)
    v[ok] <- pmin(pmax(v[ok], lo[ok] + eps[ok]), hi[ok] - eps[ok])
    v
  }

  make_init <- function(sd.rel){
    init <- lapply(base, function(v){
      if(length(v) == 0) return(v)
      v + stats::rnorm(length(v), sd = sd.rel * pmax(abs(v), 1e-3))
    })
    # PERT supports of a and BMD
    init$par1 <- clamp(init$par1, data$priorlb[1, seq_len(lens[['par1']])], data$priorub[1, seq_len(lens[['par1']])])
    init$par2 <- clamp(init$par2, data$priorlb[2, seq_len(lens[['par2']])], data$priorub[2, seq_len(lens[['par2']])])
    # c: par3 = L + pars3i (increasing) or L + (U - L)*pars3d (decreasing), PERT support on par3
    if(data$is_increasing == 1){
      init$pars3i <- clamp(init$pars3i, max(0, data$priorlb[3, 1] - data$L), data$priorub[3, 1] - data$L)
    }
    if(data$is_decreasing == 1){
      init$pars3d <- clamp(init$pars3d,
                           max(0, (data$priorlb[3, 1] - data$L)/(data$U - data$L)),
                           min(1, (data$priorub[3, 1] - data$L)/(data$U - data$L)))
    }
    # d is truncated from above
    init$par4 <- pmin(init$par4, td - 1e-3)

    lapply(init, function(v) array(v, dim = length(v)))
  }

  fit <- NULL
  attempt <- 0
  while(is.null(fit) && attempt < max.attempts){
    attempt <- attempt + 1
    inits <- lapply(seq_len(nrchains), function(i) make_init(sd.rel = 0.01 * attempt))
    fit <- try(rstan::sampling(mod, data = data,
                               init = inits, iter = nriterations,
                               chains = nrchains, warmup = warmup,
                               seed = seed + attempt - 1,
                               control = list(adapt_delta = delta, max_treedepth = treedepth),
                               show_messages = FALSE, refresh = 0, verbose = FALSE),
               silent = TRUE)
    if(inherits(fit, 'try-error') || !inherits(fit, 'stanfit') || fit@mode != 0L){
      fit <- NULL
    }
  }

  return(fit)
}


## Internal helpers ------------------------------------------------------------

# log marginal likelihood with bridge sampling, corrected for dropped constants
.bridge_logml_cov <- function(fit, data, is_QE4, quantal = FALSE){

  bs <- try(bridgesampling::bridge_sampler(fit, silent = TRUE), silent = TRUE)
  if(inherits(bs, 'try-error') || is.null(bs$logml) || !is.finite(bs$logml)){
    return(list(logml = NA_real_, logml_raw = NA_real_, cv = NA_real_))
  }
  err <- try(bridgesampling::error_measures(bs)$cv, silent = TRUE)

  list(logml = bs$logml + bridge_logml_correction(data, is_QE4, quantal),
       logml_raw = bs$logml,
       cv = if(inherits(err, 'try-error') || is.null(err)) NA_real_ else as.numeric(err))
}

# MCMC for the submodel without covariate effect (scalar parameters), used instead of
# fun_sampling()/fun_samplingQ(): starting values from the posterior mode found by
# fun_optim()/fun_optimQ() (as in the Laplace approach), checked to be finite and inside the
# prior support, and jittered per chain.
.sampling_none <- function(mod, data, stv,
                           nrchains = 3, nriterations = 3000, warmup = 1000,
                           delta = 0.8, treedepth = 10, seed = 123,
                           is_QE4 = FALSE, quantal = FALSE, max.attempts = 5){

  set.seed(seed)
  td <- if(is_QE4) data$truncdQ else data$truncd

  opt <- tryCatch(if(quantal){
    fun_optimQ(mod, data, stv, ndraws = 100, seed = seed, pvec = c(0.05, 0.5, 0.95))
  }else{
    fun_optim(mod, data, stv, ndraws = 100, seed = seed, pvec = c(0.05, 0.5, 0.95))
  }, error = function(e) NULL)
  p <- if(inherits(opt, 'stanfitOptim')) opt$par else NULL

  # value of a parameter: posterior mode if available and finite, else the start value
  get1 <- function(nm, nm.stv = nm){
    v <- if(!is.null(p) && nm %in% names(p)) unname(p[[nm]]) else NA_real_
    if(!is.finite(v)) v <- suppressWarnings(as.numeric(stv[[nm.stv]])[1])
    v
  }

  clamp <- function(v, lo, hi){
    if(is.finite(lo) && is.finite(hi) && hi > lo){
      eps <- 1e-6 * (hi - lo)
      v <- min(max(v, lo + eps), hi - eps)
    }
    v
  }

  if(quantal){

    base <- c(par1 = get1('par1'), par2 = get1('par2'), par3 = get1('par3'))

    make_init <- function(sd.rel){
      v <- base + stats::rnorm(3, sd = sd.rel * pmax(abs(base), 1e-3))
      list(par1 = clamp(v[['par1']], max(0, data$priorlb[1]), min(1, data$priorub[1])),
           par2 = clamp(v[['par2']], max(0, data$priorlb[2]), data$priorub[2]),
           par3 = min(v[['par3']], td - 1e-3))
    }

  }else{

    nm3 <- if(data$is_increasing == 1) 'pars3i' else 'pars3d'
    base <- c(par1 = get1('par1'), par2 = get1('par2'),
              par3 = get1(paste0(nm3, '[1]'), nm3),
              par4 = get1('par4'), par5 = get1('par5'))

    make_init <- function(sd.rel){
      v <- base + stats::rnorm(5, sd = sd.rel * pmax(abs(base), 1e-3))
      if(data$is_increasing == 1){
        p3 <- clamp(v[['par3']], max(0, data$priorlb[3] - data$L), data$priorub[3] - data$L)
        pars3i <- array(p3, dim = 1); pars3d <- array(numeric(0), dim = 0)
      }else{
        p3 <- clamp(v[['par3']], max(0, (data$priorlb[3] - data$L)/(data$U - data$L)),
                    min(1, (data$priorub[3] - data$L)/(data$U - data$L)))
        pars3d <- array(p3, dim = 1); pars3i <- array(numeric(0), dim = 0)
      }
      list(par1 = clamp(v[['par1']], data$priorlb[1], data$priorub[1]),
           par2 = clamp(v[['par2']], max(0, data$priorlb[2]), data$priorub[2]),
           pars3i = pars3i, pars3d = pars3d,
           par4 = min(v[['par4']], td - 1e-3),
           par5 = v[['par5']])
    }
  }

  if(any(!is.finite(base))){
    warning('no finite starting values for the submodel without covariate effect: ',
            paste(names(base)[!is.finite(base)], collapse = ', '))
    return(NULL)
  }

  fit <- NULL
  attempt <- 0
  while(is.null(fit) && attempt < max.attempts){
    attempt <- attempt + 1
    inits <- lapply(seq_len(nrchains), function(i) make_init(sd.rel = 0.01 * attempt))
    fit <- try(rstan::sampling(mod, data = data,
                               init = inits, iter = nriterations,
                               chains = nrchains, warmup = warmup,
                               seed = seed + attempt - 1,
                               control = list(adapt_delta = delta, max_treedepth = treedepth),
                               show_messages = FALSE, refresh = 0, verbose = FALSE),
               silent = TRUE)
    if(inherits(fit, 'try-error') || !inherits(fit, 'stanfit') || fit@mode != 0L){
      fit <- NULL
    }
  }

  return(fit)
}


# convergence diagnostics of a stanfit
.fit_diag_cov <- function(fit, nrchains, nriterations, warmup){

  s <- rstan::summary(fit)$summary
  rhat_lp <- s['lp__', 'Rhat']
  rhat_max <- suppressWarnings(max(s[, 'Rhat'], na.rm = TRUE))
  div <- sum(sapply(rstan::get_sampler_params(fit, inc_warmup = FALSE),
                    function(x) sum(x[, 'divergent__']))) / (nrchains * (nriterations - warmup))

  c(Rhat_lp = unname(rhat_lp), Rhat_max = unname(rhat_max),
    converged = as.numeric(isTRUE(rhat_lp < 1.01)), divergent = unname(div))
}


#' Function to perform submodel selection with bridge sampling when including a covariate effect (used internally)
#'
#' @param model stan model with covariate effect
#' @param model_name model name, e.g. 'E4_N'
#' @param model.none stan model without covariate effect
#' @param data_asigma2 data for covariate effect on a_sigma2
#' @param data_dBMD data for covariate effect on BMD_d
#' @param data_all data for covariate effect on all
#' @param data_none data for covariate effect on none
#' @param prior.weightsCov vector of prior weights for the 4 submodels (defaults to rep(1,4), equal weight for each submodel)
#' @param nrchains number of MCMC chains
#' @param nriterations number of MCMC iterations per chain
#' @param warmup number of MCMC iterations for warmup
#' @param delta adapt_delta value for the HMC in stan
#' @param treedepth tree_depth value for the HMC in stan
#' @param seed random seed for reproducibility
#' @param keep.fits logical, should the stanfit objects of all four submodels be returned (default FALSE: only the best one)
#'
#' @description This function selects the best-fitting submodel, using posterior submodel probabilities
#'              based on marginal likelihoods computed with bridge sampling. It is the bridge-sampling
#'              counterpart of \code{fun_cov_selection()}.
#'
#' @examples
#' \dontrun{
#' fun_cov_selection_bridge(model = stanmodels$mE4COV,
#' model_name = 'E4_N',
#' model.none = stanmodels$mE4,
#' data_asigma2 = data_NCOV_asigma2,
#' data_dBMD = data_NCOV_dBMD,
#' data_all = data_NCOV_all,
#' data_none = data_N_noCOV)
#' }
#'
#' @return A list containing a data frame with submodel log marginal likelihoods, weights and diagnostics,
#'         the best submodel (stanfit), its name, its log marginal likelihood and its posterior draws
#'
#' @export fun_cov_selection_bridge
#'
fun_cov_selection_bridge <- function(model, model_name, model.none,
                                     data_asigma2, data_dBMD, data_all, data_none,
                                     prior.weightsCov = rep(1, 4),
                                     nrchains = 3, nriterations = 3000, warmup = 1000,
                                     delta = 0.8, treedepth = 10, seed = 123,
                                     keep.fits = FALSE){

  is_QE4 <- grepl('QE4', model_name)
  sub.names <- c('a_sigma2', 'BMD_d', 'all', 'none')
  sub.data <- list(a_sigma2 = data_asigma2, BMD_d = data_dBMD, all = data_all, none = data_none)
  names(prior.weightsCov) <- sub.names

  fits <- stats::setNames(vector('list', 4), sub.names)
  logml <- logml_raw <- cv <- stats::setNames(rep(NA_real_, 4), sub.names)
  diagn <- matrix(NA_real_, 4, 4, dimnames = list(sub.names, c('Rhat_lp', 'Rhat_max', 'converged', 'divergent')))

  for(s in sub.names){

    if(prior.weightsCov[s] <= 0 || is.null(sub.data[[s]])) next

    dm <- sub.data[[s]]
    stv <- if(is_QE4) dm$startQ else dm$start

    if(s == 'none'){
      fit <- tryCatch(.sampling_none(model.none, dm$data, stv,
                                     nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                                     delta = delta, treedepth = treedepth, seed = seed,
                                     is_QE4 = is_QE4, quantal = FALSE),
                      error = function(e) NULL)
    }else{
      fit <- fun_samplingCov(model, dm$data, stv,
                             nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                             delta = delta, treedepth = treedepth, seed = seed,
                             is_QE4 = is_QE4)
    }

    if(is.null(fit)){
      warning(gettextf('Model %1$s: MCMC failed for submodel "%2$s"; this submodel was excluded', model_name, s))
      prior.weightsCov[s] <- 0
      next
    }

    bs <- .bridge_logml_cov(fit, dm$data, is_QE4)
    if(is.na(bs$logml)){
      warning(gettextf('Model %1$s: bridge sampling failed for submodel "%2$s"; this submodel was excluded', model_name, s))
      prior.weightsCov[s] <- 0
      next
    }

    fits[[s]] <- fit
    logml[s] <- bs$logml
    logml_raw[s] <- bs$logml_raw
    cv[s] <- bs$cv
    diagn[s, ] <- .fit_diag_cov(fit, nrchains, nriterations, warmup)
  }

  ok <- !is.na(logml) & prior.weightsCov > 0
  if(!any(ok)){
    warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
    return(NULL)
  }

  ## posterior submodel probabilities
  lw <- log(prior.weightsCov/sum(prior.weightsCov[ok])) + logml
  lw[!ok] <- -Inf
  w.sub <- exp(lw - max(lw))
  w.sub <- w.sub/sum(w.sub)

  ## best submodel; in case of ties the most parsimonious one
  pref <- c('none', 'a_sigma2', 'BMD_d', 'all')
  best <- pref[which.max(w.sub[pref])]

  if(diagn[best, 'converged'] == 0){
    warning(gettextf('Selected submodel "%1$s" for model %2$s did not converge (Rhat lp__ = %3$.3f)',
                     best, model_name, diagn[best, 'Rhat_lp']))
  }

  out <- list(Weights = data.frame(Covariate = sub.names,
                                   logml = unname(logml),
                                   logml_bridge = unname(logml_raw),
                                   logml_cv = unname(cv),
                                   Weights = unname(w.sub),
                                   Rhat_lp = unname(diagn[, 'Rhat_lp']),
                                   Rhat_max = unname(diagn[, 'Rhat_max']),
                                   converged = unname(diagn[, 'converged']),
                                   divergent = unname(diagn[, 'divergent'])),
              best.submodel = fits[[best]],
              best.submodel.name = best,
              best.logml = unname(logml[best]),
              best.draws = as.matrix(fits[[best]]))

  if(keep.fits){
    out$a_sigma2 <- fits$a_sigma2
    out$BMD_d <- fits$BMD_d
    out$all <- fits$all
    out$none <- fits$none
  }

  return(out)
}


#' Perform model averaging using bridge sampling for continuous data with covariate effect
#'
#' @param data the summary data, with columns: dose, response, sd, n, covariate level (or individual data: dose, response, covariate)
#' @param sumstats logical indicating whether summary (T, default) or individual-level (F) data is provided
#' @param geom.stats logical indicating whether geometric summary statistics are provided (default F)
#' @param sd logical indicating whether standard deviation (T, default) or standard error (F) is provided
#' @param q specified BMR
#' @param bkg,maxy,prior.BMD possible expert info on background response, maximum response and BMD
#' @param shape.a,shape.c,shape.BMD shape parameters for the PERT priors
#' @param prior.d prior distribution for parameter d (on log scale), should be either N11 (default N(1, 1) prior truncated at 5), EPA (N(0.4, sqrt(0.5)) prior) or N05 (for a N(0.5,0.5) prior)
#' @param d.mean,d.std,d.trunc user-specified prior for d
#' @param extended logical indicating whether the dose range should be extended to maxDose^2 (default is TRUE)
#' @param extended.value value for the upper range of BMD prior
#' @param prior.weights a vector specifying which of the 16 models should be included (1 = include, 0 = exclude)
#' @param prior.weightsCov a vector of prior weights for the 4 covariate submodels (a_sigma2, BMD_d, all, none)
#' @param ndraws the number of draws from the model-averaged posterior, default 30000
#' @param nrchains number of MCMC chains
#' @param nriterations number of MCMC iterations per chain
#' @param warmup number of MCMC iterations for warmup
#' @param delta adapt_delta value for the HMC in stan. See \link[rstan]{sampling} for more details
#' @param treedepth tree_depth value for the HMC in stan. See \link[rstan]{sampling} for more details
#' @param seed default 123
#' @param pvec vector specifying the three BMD quantiles of interest (default 90% CrI)
#' @param keep.fits logical, should the stanfit objects of all submodels be returned (default FALSE)
#'
#' @description This function performs model averaging for data with a covariate, using MCMC to fit the models
#'              and bridge sampling to compute the marginal likelihoods. For each dose-response model, the four submodels
#'              (covariate effect on a and sigma2, on BMD and d, on all, or none) are fitted and the best submodel
#'              is selected based on posterior submodel probabilities. The selected submodels are then averaged.
#'              It is the bridge-sampling counterpart of \code{full.laplace_MA_Cov()} and returns the same elements,
#'              so that e.g. \code{basic.plot()} can be used on its output.
#'
#' @examples
#' \dontrun{
#' summ.data = data.frame(x = data_cont_covariate$Dose, y = data_cont_covariate$Response,
#'                        s = data_cont_covariate$SD, n = data_cont_covariate$N, cov = data_cont_covariate$Covariate)
#' BSBMD <- sampling_MA_Cov(summ.data, sumstats = T, sd = T, q = 0.05, prior.d = 'N11', extended = T,
#'                          ndraws = 30000, seed = 123, pvec = c(0.05, 0.5, 0.95), prior.weights = rep(1,16))
#' }
#'
#' @return `MA` Model averaged BMD credible interval per covariate level (in case of an effect)
#' @return `weights` Model weights (bridge sampling) of the best fitting submodels used in model averaging
#' @return `summary` Summary table of results, incl. log marginal likelihood and convergence of the selected submodels
#' @return `submodels` list with, per dose-response model, the table of submodel log marginal likelihoods, weights and diagnostics
#' @return `data` Data used in analysis
#' @return `maxDose` Maximum dose level (original scale)
#' @return `BMD_Mixture` 0.5%-percentiles of the model averaged posterior for the BMD
#' @return `parE4_N`, ..., `parL4_LN` Posterior medians of the parameters of the selected submodel of each model
#' @return `shift` shift in case of negative geometric means
#' @return `q` BMR
#' @return `fits` (only if keep.fits = TRUE) the submodel selection results including all stanfit objects
#'
#' @export sampling_MA_Cov
#'
sampling_MA_Cov = function(data,
                           sumstats = TRUE,
                           geom.stats = FALSE,
                           sd = TRUE,
                           q = 0.05,
                           bkg = NULL,
                           maxy = NULL,
                           prior.BMD = NULL,
                           shape.a = 4, shape.c = 4, shape.BMD = 0.0001,
                           prior.d = 'N11', d.mean = NULL, d.std = NULL, d.trunc = NULL,
                           extended = TRUE, extended.value = 3,
                           prior.weights = rep(1,16),
                           prior.weightsCov = rep(1,4),
                           ndraws = 30000,
                           nrchains = 3, nriterations = 3000, warmup = 1000,
                           delta = 0.8, treedepth = 10,
                           seed = 123,
                           pvec = c(0.05,0.5,0.95),
                           keep.fits = FALSE
){

  ##############################################
  ### DATA IN CORRECT FORMAT FOR EACH SUBMODEL
  ### (identical to full.laplace_MA_Cov)

  prep_args <- list(data = data, sumstats = sumstats, geom.stats = geom.stats, sd = sd, q = q,
                    bkg = bkg, maxy = maxy, prior.BMD = prior.BMD,
                    shape.a = shape.a, shape.c = shape.c, shape.BMD = shape.BMD,
                    prior.d = prior.d, d.mean = d.mean, d.std = d.std, d.trunc = d.trunc,
                    extended = extended)

  data_NCOV_all <- do.call(PREP_DATA_NCOV, c(prep_args, list(extended.value = extended.value, covariate = 'all')))
  data_N_noCOV <- do.call(PREP_DATA_N, prep_args)

  dat <- list(N = list(all = data_NCOV_all, none = data_N_noCOV), LN = NULL)

  if(!(all(prior.weights[1:8] == 0))){
    dat$N$a_sigma2 <- do.call(PREP_DATA_NCOV, c(prep_args, list(extended.value = extended.value, covariate = 'a_sigma2')))
    dat$N$BMD_d <- do.call(PREP_DATA_NCOV, c(prep_args, list(extended.value = extended.value, covariate = 'BMD_d')))
  }

  if(!(all(prior.weights[9:16] == 0))){
    data_LNCOV_all <- do.call(PREP_DATA_LNCOV, c(prep_args, list(extended.value = extended.value, covariate = 'all')))
    dat$LN <- list(all = data_LNCOV_all,
                   a_sigma2 = do.call(PREP_DATA_LNCOV, c(prep_args, list(extended.value = extended.value, covariate = 'a_sigma2'))),
                   BMD_d = do.call(PREP_DATA_LNCOV, c(prep_args, list(extended.value = extended.value, covariate = 'BMD_d'))),
                   none = do.call(PREP_DATA_LN, c(prep_args, list(extended.value = extended.value))))
  }

  #########################################
  ### SELECT BEST SUBMODEL FOR EACH DRM

  model.names <- c("E4_N","IE4_N","H4_N","LN4_N","G4_N","QE4_N","P4_N","L4_N",
                   "E4_LN","IE4_LN","H4_LN","LN4_LN","G4_LN","QE4_LN","P4_LN","L4_LN")
  drm <- sub('_.*$', '', model.names)   # E4, IE4, ...
  dist <- sub('^.*_', '', model.names)  # N or LN
  nModels <- 16

  select <- stats::setNames(vector('list', nModels), model.names)

  for(j in seq_len(nModels)){

    if (!is.null(shiny::getDefaultReactiveDomain())){
      shiny::incProgress(amount = 1/(nModels + 1), detail = names(get_models(type='continuous')[j]))
    }

    if(prior.weights[j] <= 0) next

    d <- dat[[dist[j]]]
    select[[j]] <- tryCatch(
      fun_cov_selection_bridge(model = stanmodels[[paste0('m', drm[j], 'COV')]],
                               model_name = model.names[j],
                               model.none = stanmodels[[paste0('m', drm[j])]],
                               data_asigma2 = d$a_sigma2,
                               data_dBMD = d$BMD_d,
                               data_all = d$all,
                               data_none = d$none,
                               prior.weightsCov = prior.weightsCov,
                               nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                               delta = delta, treedepth = treedepth, seed = seed,
                               keep.fits = keep.fits),
      error = function(e){
        warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis (%2$s)',
                         model.names[j], conditionMessage(e)))
        NULL
      })
  }

  get_best <- function(s, what, na) if(is.null(s)) na else s[[what]]
  best.sub.which <- vapply(select, get_best, character(1), what = 'best.submodel.name', na = NA_character_)
  best.sub.logml <- vapply(select, get_best, numeric(1), what = 'best.logml', na = NA_real_)
  best.sub.weight <- vapply(select, function(s){
    if(is.null(s)) NA_real_ else s$Weights$Weights[s$Weights$Covariate == s$best.submodel.name]
  }, numeric(1))
  best.sub.conv <- vapply(select, function(s){
    if(is.null(s)) NA_real_ else s$Weights$converged[s$Weights$Covariate == s$best.submodel.name]
  }, numeric(1))
  best.sub.div <- vapply(select, function(s){
    if(is.null(s)) NA_real_ else s$Weights$divergent[s$Weights$Covariate == s$best.submodel.name]
  }, numeric(1))

  if(all(is.na(best.sub.logml))){
    stop('None of the models could be fitted.')
  }

  #########################################
  ### Weights based on each selected submodel (bridge sampling)

  pw <- prior.weights/sum(prior.weights)
  lw <- log(pw) + best.sub.logml
  lw[is.na(lw)] <- -Inf
  lpw <- exp(lw - max(lw))
  lpw <- lpw/sum(lpw)
  names(lpw) <- model.names

  #####################################
  ### MODEL AVERAGING BMD

  draws <- lapply(select, function(s) if(is.null(s)) NULL else s$best.draws)
  maxD <- data_N_noCOV$data$maxD
  nlev <- data_NCOV_all$data$nlevels

  # model-specific BMD credible intervals (scaled dose)
  BMD_model <- lapply(model.names, function(m){
    if(is.null(draws[[m]])) c(NA, NA, NA) else getBMD(draws[[m]], pvec, best.sub.which[[m]], m)
  })
  names(BMD_model) <- model.names

  # BMD draws of model m for covariate level i
  bmd_draws <- function(m, i){
    dr <- draws[[m]]
    s <- best.sub.which[[m]]
    if(s %in% c('all', 'BMD_d')) dr[, paste0('par2[', i, ']')]
    else if(s == 'none') dr[, 'par2']
    else dr[, 'par2[1]']
  }

  count <- round(lpw*ndraws)
  incl <- model.names[count > 0 & !is.na(best.sub.which)]

  set.seed(seed)
  mix_level <- function(i){
    unlist(lapply(incl, function(m) sample(bmd_draws(m, i), count[[m]], replace = TRUE)))
  }

  ## if a submodel with covariate-specific BMD gets count > 0 --> covariate-specific BMD
  if(TRUE %in% (count[best.sub.which %in% c('all', 'BMD_d')] > 0)){

    mabmd <- lapply(seq_len(nlev), mix_level)

    maci <- t(vapply(mabmd, function(v) stats::quantile(v, pvec, na.rm = TRUE), numeric(3)))*maxD
    colnames(maci) <- c("BMDL","BMD","BMDU")
    rownames(maci) <- data_NCOV_all$data$covariate

    BMDq <- lapply(mabmd, function(v) stats::quantile(v, seq(0,1,0.005), na.rm = TRUE)*maxD) ## original scale

  }else{
    ## else only one BMD

    mabmd <- mix_level(1)

    maci <- t(as.matrix(stats::quantile(mabmd, pvec)*maxD)) ## original scale
    colnames(maci) <- c("BMDL","BMD","BMDU")
    rownames(maci) <- ""

    BMDq <- stats::quantile(mabmd, seq(0,1,0.005), na.rm = TRUE)*maxD ## original scale
  }

  #####################################
  ### SUMMARY TABLE

  model <- as.factor(model.names)

  if('all' %in% best.sub.which | 'BMD_d' %in% best.sub.which){

    B <- do.call(rbind, lapply(model.names, function(m){
      b <- BMD_model[[m]]
      if(all(is.na(b))){
        matrix(NA, nlev, 3)
      }else if(is.matrix(b)){
        unname(b[, 1:3, drop = FALSE])*maxD
      }else{
        matrix(unname(b[1:3]), nlev, 3, byrow = TRUE)*maxD
      }
    }))

    model.weight <- data.frame(Model = rep(model, each = nlev),
                               Weight = rep(round(lpw, 4), each = nlev),
                               Submodel = rep(best.sub.which, each = nlev),
                               Submodel.weight = rep(best.sub.weight, each = nlev),
                               Covariate = rep(data_NCOV_all$data$covariate, nModels),
                               BMDL = B[, 1], BMD = B[, 2], BMDU = B[, 3],
                               logml = rep(best.sub.logml, each = nlev),
                               Converged = rep(best.sub.conv, each = nlev),
                               Divergent = rep(best.sub.div, each = nlev))

  }else{

    B <- do.call(rbind, lapply(model.names, function(m){
      b <- BMD_model[[m]]
      if(all(is.na(b))) rep(NA, 3) else unname(b[1:3])*maxD
    }))

    model.weight <- data.frame(Model = model,
                               Weight = round(lpw, 4),
                               Submodel = best.sub.which,
                               Submodel.weight = best.sub.weight,
                               Covariate = "None",
                               BMDL = B[, 1], BMD = B[, 2], BMDU = B[, 3],
                               logml = best.sub.logml,
                               Converged = best.sub.conv,
                               Divergent = best.sub.div)
  }
  rownames(model.weight) <- NULL

  if(any(best.sub.conv == 0 & lpw > 0.01, na.rm = TRUE)){
    warning('At least one selected submodel with non-negligible weight did not converge (Rhat lp__ >= 1.01); see column Converged in the summary.')
  }

  ## posterior medians of the parameters of the selected submodels (same names as the parameters of full.laplace_MA_Cov)
  pars <- lapply(draws, function(dr) if(is.null(dr)) NULL else apply(dr, 2, stats::median))
  names(pars) <- paste0('par', model.names)

  out <- c(list(MA = maci,
                weights = lpw,
                summary = model.weight,
                submodels = lapply(select, function(s) if(is.null(s)) NULL else s$Weights),
                data = data_NCOV_all$data$org.data,
                maxDose = maxD,
                BMD_Mixture = BMDq),
           pars,
           list(shift = ifelse((!(all(prior.weights[9:16] == 0))), data_LNCOV_all$data$shift, 0),
                q = data_NCOV_all$data$q,
                weight_type = 'BS'))

  if(keep.fits) out$fits <- select

  attr(out, "class") <- c("BMADRCov", "BS")

  return(out)
}


###############################################################################
## Covariate analysis with model weights based on bridge sampling (quantal)
##
## Bridge-sampling counterpart of fun_cov_selectionQ() / full.laplace_MA_Q_Cov().
## Covariate submodels: background, BMD_d, all, none (binomial models only).
###############################################################################


#' @rdname fun_samplingCov
#' @export
fun_samplingQCov <- function(mod, data, stv,
                             nrchains = 3, nriterations = 3000, warmup = 1000,
                             delta = 0.8, treedepth = 10, seed = 123,
                             is_QE4 = FALSE, max.attempts = 5){

  set.seed(seed)
  td <- if(is_QE4) data$truncdQ else data$truncd

  lens <- c(par1 = data$nlevels_a, par2 = data$nlevels_BMD, par3 = data$nlevels_d)

  ## starting point: posterior mode (same optimiser as used for the Laplace approach)
  opt <- tryCatch(fun_optimQCov(mod, data, stv, ndraws = 100, seed = seed, pvec = c(0.05, 0.5, 0.95)),
                  error = function(e) NULL)

  base <- lapply(names(lens), function(nm){
    len <- lens[[nm]]
    v <- if(inherits(opt, 'stanfitOptim')) opt$par[paste0(nm, '[', seq_len(len), ']')] else NA
    if(anyNA(v)) v <- rep_len(as.numeric(stv[[nm]]), len)
    unname(v)
  })
  names(base) <- names(lens)

  ## keep a value strictly inside (lo, hi)
  clamp <- function(v, lo, hi){
    if(length(v) == 0) return(v)
    lo <- rep_len(lo, length(v)); hi <- rep_len(hi, length(v))
    ok <- is.finite(lo) & is.finite(hi) & hi > lo
    eps <- 1e-6 * (hi - lo)
    v[ok] <- pmin(pmax(v[ok], lo[ok] + eps[ok]), hi[ok] - eps[ok])
    v
  }

  make_init <- function(sd.rel){
    init <- lapply(base, function(v) v + stats::rnorm(length(v), sd = sd.rel * pmax(abs(v), 1e-3)))
    # background: PERT support within (0, 1)
    ia <- seq_len(lens[['par1']])
    init$par1 <- clamp(init$par1, pmax(0, data$priorlb[1, ia]), pmin(1, data$priorub[1, ia]))
    # BMD: PERT support
    ib <- seq_len(lens[['par2']])
    init$par2 <- clamp(init$par2, pmax(0, data$priorlb[2, ib]), data$priorub[2, ib])
    # d is truncated from above
    init$par3 <- pmin(init$par3, td - 1e-3)

    lapply(init, function(v) array(v, dim = length(v)))
  }

  fit <- NULL
  attempt <- 0
  while(is.null(fit) && attempt < max.attempts){
    attempt <- attempt + 1
    inits <- lapply(seq_len(nrchains), function(i) make_init(sd.rel = 0.01 * attempt))
    fit <- try(rstan::sampling(mod, data = data,
                               init = inits, iter = nriterations,
                               chains = nrchains, warmup = warmup,
                               seed = seed + attempt - 1,
                               control = list(adapt_delta = delta, max_treedepth = treedepth),
                               show_messages = FALSE, refresh = 0, verbose = FALSE),
               silent = TRUE)
    if(inherits(fit, 'try-error') || !inherits(fit, 'stanfit') || fit@mode != 0L){
      fit <- NULL
    }
  }

  return(fit)
}


#' @rdname fun_cov_selection_bridge
#' @param data_bkg data for covariate effect on background
#' @export
fun_cov_selection_bridgeQ <- function(model, model_name, model.none,
                                      data_bkg, data_dBMD, data_all, data_none,
                                      prior.weightsCov = rep(1, 4),
                                      nrchains = 3, nriterations = 3000, warmup = 1000,
                                      delta = 0.8, treedepth = 10, seed = 123,
                                      keep.fits = FALSE){

  is_QE4 <- grepl('QE4', model_name)
  sub.names <- c('background', 'BMD_d', 'all', 'none')
  sub.data <- list(background = data_bkg, BMD_d = data_dBMD, all = data_all, none = data_none)
  names(prior.weightsCov) <- sub.names

  fits <- stats::setNames(vector('list', 4), sub.names)
  logml <- logml_raw <- cv <- stats::setNames(rep(NA_real_, 4), sub.names)
  diagn <- matrix(NA_real_, 4, 4, dimnames = list(sub.names, c('Rhat_lp', 'Rhat_max', 'converged', 'divergent')))

  for(s in sub.names){

    if(prior.weightsCov[s] <= 0 || is.null(sub.data[[s]])) next

    dm <- sub.data[[s]]
    stv <- if(is_QE4) dm$startQ else dm$start

    if(s == 'none'){
      fit <- tryCatch(.sampling_none(model.none, dm$data, stv,
                                     nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                                     delta = delta, treedepth = treedepth, seed = seed,
                                     is_QE4 = is_QE4, quantal = TRUE),
                      error = function(e) NULL)
    }else{
      fit <- fun_samplingQCov(model, dm$data, stv,
                              nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                              delta = delta, treedepth = treedepth, seed = seed,
                              is_QE4 = is_QE4)
    }

    if(is.null(fit)){
      warning(gettextf('Model %1$s: MCMC failed for submodel "%2$s"; this submodel was excluded', model_name, s))
      prior.weightsCov[s] <- 0
      next
    }

    bs <- .bridge_logml_cov(fit, dm$data, is_QE4, quantal = TRUE)
    if(is.na(bs$logml)){
      warning(gettextf('Model %1$s: bridge sampling failed for submodel "%2$s"; this submodel was excluded', model_name, s))
      prior.weightsCov[s] <- 0
      next
    }

    fits[[s]] <- fit
    logml[s] <- bs$logml
    logml_raw[s] <- bs$logml_raw
    cv[s] <- bs$cv
    diagn[s, ] <- .fit_diag_cov(fit, nrchains, nriterations, warmup)
  }

  ok <- !is.na(logml) & prior.weightsCov > 0
  if(!any(ok)){
    warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
    return(NULL)
  }

  ## posterior submodel probabilities
  lw <- log(prior.weightsCov/sum(prior.weightsCov[ok])) + logml
  lw[!ok] <- -Inf
  w.sub <- exp(lw - max(lw))
  w.sub <- w.sub/sum(w.sub)

  ## best submodel; in case of ties the most parsimonious one
  pref <- c('none', 'background', 'BMD_d', 'all')
  best <- pref[which.max(w.sub[pref])]

  if(diagn[best, 'converged'] == 0){
    warning(gettextf('Selected submodel "%1$s" for model %2$s did not converge (Rhat lp__ = %3$.3f)',
                     best, model_name, diagn[best, 'Rhat_lp']))
  }

  out <- list(Weights = data.frame(Covariate = sub.names,
                                   logml = unname(logml),
                                   logml_bridge = unname(logml_raw),
                                   logml_cv = unname(cv),
                                   Weights = unname(w.sub),
                                   Rhat_lp = unname(diagn[, 'Rhat_lp']),
                                   Rhat_max = unname(diagn[, 'Rhat_max']),
                                   converged = unname(diagn[, 'converged']),
                                   divergent = unname(diagn[, 'divergent'])),
              best.submodel = fits[[best]],
              best.submodel.name = best,
              best.logml = unname(logml[best]),
              best.draws = as.matrix(fits[[best]]))

  if(keep.fits){
    out$background <- fits$background
    out$BMD_d <- fits$BMD_d
    out$all <- fits$all
    out$none <- fits$none
  }

  return(out)
}


#' @rdname sampling_MA_Cov
#' @export
sampling_MA_Q_Cov = function(data,
                             sumstats = TRUE,
                             q = 0.1,
                             prior.d = 'N11', d.mean = NULL, d.std = NULL, d.trunc = NULL,
                             extended = TRUE, extended.value = 3,
                             prior.weights = rep(1,8),
                             prior.weightsCov = rep(1,4),
                             ndraws = 30000,
                             nrchains = 3, nriterations = 3000, warmup = 1000,
                             delta = 0.8, treedepth = 10,
                             seed = 123,
                             pvec = c(0.05,0.5,0.95),
                             keep.fits = FALSE
){

  ##############################################
  ### DATA IN CORRECT FORMAT FOR EACH SUBMODEL
  ### (identical to full.laplace_MA_Q_Cov)

  prep_args <- list(data = data, sumstats = sumstats, q = q,
                    prior.d = prior.d, d.mean = d.mean, d.std = d.std, d.trunc = d.trunc,
                    extended = extended, extended.value = extended.value)

  data_all <- do.call(PREP_DATA_Q_COV, c(prep_args, list(covariate = 'all')))

  dat <- list(all = data_all,
              background = do.call(PREP_DATA_Q_COV, c(prep_args, list(covariate = 'background'))),
              BMD_d = do.call(PREP_DATA_Q_COV, c(prep_args, list(covariate = 'BMD_d'))),
              none = do.call(PREP_DATA_QA, prep_args))

  #########################################
  ### SELECT BEST SUBMODEL FOR EACH DRM

  model.names <- c("E4_Q","IE4_Q","H4_Q","LN4_Q","G4_Q","QE4_Q","P4_Q","L4_Q")
  drm <- sub('_Q$', '', model.names)   # E4, IE4, ...
  nModels <- 8

  select <- stats::setNames(vector('list', nModels), model.names)

  for(j in seq_len(nModels)){

    if (!is.null(shiny::getDefaultReactiveDomain())){
      shiny::incProgress(amount = 1/(nModels + 1), detail = names(get_models(type='quantal')[j]))
    }

    if(prior.weights[j] <= 0) next

    select[[j]] <- tryCatch(
      fun_cov_selection_bridgeQ(model = stanmodels[[paste0('m', drm[j], '_Q_COV')]],
                                model_name = model.names[j],
                                model.none = stanmodels[[paste0('m', drm[j], '_Q')]],
                                data_bkg = dat$background,
                                data_dBMD = dat$BMD_d,
                                data_all = dat$all,
                                data_none = dat$none,
                                prior.weightsCov = prior.weightsCov,
                                nrchains = nrchains, nriterations = nriterations, warmup = warmup,
                                delta = delta, treedepth = treedepth, seed = seed,
                                keep.fits = keep.fits),
      error = function(e){
        warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis (%2$s)',
                         model.names[j], conditionMessage(e)))
        NULL
      })
  }

  get_best <- function(s, what, na) if(is.null(s)) na else s[[what]]
  best.sub.which <- vapply(select, get_best, character(1), what = 'best.submodel.name', na = NA_character_)
  best.sub.logml <- vapply(select, get_best, numeric(1), what = 'best.logml', na = NA_real_)
  sub_col <- function(col) vapply(select, function(s){
    if(is.null(s)) NA_real_ else s$Weights[[col]][s$Weights$Covariate == s$best.submodel.name]
  }, numeric(1))
  best.sub.weight <- sub_col('Weights')
  best.sub.conv <- sub_col('converged')
  best.sub.div <- sub_col('divergent')

  if(all(is.na(best.sub.logml))){
    stop('None of the models could be fitted.')
  }

  #########################################
  ### Weights based on each selected submodel (bridge sampling)

  pw <- prior.weights/sum(prior.weights)
  lw <- log(pw) + best.sub.logml
  lw[is.na(lw)] <- -Inf
  lpw <- exp(lw - max(lw))
  lpw <- lpw/sum(lpw)
  names(lpw) <- model.names

  #####################################
  ### MODEL AVERAGING BMD

  draws <- lapply(select, function(s) if(is.null(s)) NULL else s$best.draws)
  maxD <- data_all$data$maxD
  nlev <- data_all$data$nlevels

  # model-specific BMD credible intervals (scaled dose)
  BMD_model <- lapply(model.names, function(m){
    if(is.null(draws[[m]])) c(NA, NA, NA) else getBMD_Q(draws[[m]], pvec, best.sub.which[[m]], m)
  })
  names(BMD_model) <- model.names

  # BMD draws of model m for covariate level i
  bmd_draws <- function(m, i){
    dr <- draws[[m]]
    s <- best.sub.which[[m]]
    if(s %in% c('all', 'BMD_d')) dr[, paste0('par2[', i, ']')]
    else if(s == 'none') dr[, 'par2']
    else dr[, 'par2[1]']
  }

  count <- round(lpw*ndraws)
  incl <- model.names[count > 0 & !is.na(best.sub.which)]

  set.seed(seed)
  mix_level <- function(i){
    unlist(lapply(incl, function(m) sample(bmd_draws(m, i), count[[m]], replace = TRUE)))
  }

  ## if a submodel with covariate-specific BMD gets count > 0 --> covariate-specific BMD
  if(TRUE %in% (count[best.sub.which %in% c('all', 'BMD_d')] > 0)){

    mabmd <- lapply(seq_len(nlev), mix_level)

    maci <- t(vapply(mabmd, function(v) stats::quantile(v, pvec, na.rm = TRUE), numeric(3)))*maxD
    colnames(maci) <- c("BMDL","BMD","BMDU")
    rownames(maci) <- data_all$data$covariate

    BMDq <- lapply(mabmd, function(v) stats::quantile(v, seq(0,1,0.005), na.rm = TRUE)*maxD) ## original scale

  }else{
    ## else only one BMD

    mabmd <- mix_level(1)

    maci <- t(as.matrix(stats::quantile(mabmd, pvec, na.rm = TRUE)*maxD)) ## original scale
    colnames(maci) <- c("BMDL","BMD","BMDU")
    rownames(maci) <- ""

    BMDq <- stats::quantile(mabmd, seq(0,1,0.005), na.rm = TRUE)*maxD ## original scale
  }

  #####################################
  ### SUMMARY TABLE

  model <- as.factor(model.names)

  if('all' %in% best.sub.which | 'BMD_d' %in% best.sub.which){

    B <- do.call(rbind, lapply(model.names, function(m){
      b <- BMD_model[[m]]
      if(all(is.na(b))){
        matrix(NA, nlev, 3)
      }else if(is.matrix(b)){
        unname(b[, 1:3, drop = FALSE])*maxD
      }else{
        matrix(unname(b[1:3]), nlev, 3, byrow = TRUE)*maxD
      }
    }))

    model.weight <- data.frame(Model = rep(model, each = nlev),
                               Weight = rep(round(lpw, 4), each = nlev),
                               Submodel = rep(best.sub.which, each = nlev),
                               Submodel.weight = rep(best.sub.weight, each = nlev),
                               Covariate = rep(data_all$data$covariate, nModels),
                               BMDL = B[, 1], BMD = B[, 2], BMDU = B[, 3],
                               logml = rep(best.sub.logml, each = nlev),
                               Converged = rep(best.sub.conv, each = nlev),
                               Divergent = rep(best.sub.div, each = nlev))

  }else{

    B <- do.call(rbind, lapply(model.names, function(m){
      b <- BMD_model[[m]]
      if(all(is.na(b))) rep(NA, 3) else unname(b[1:3])*maxD
    }))

    model.weight <- data.frame(Model = model,
                               Weight = round(lpw, 4),
                               Submodel = best.sub.which,
                               Submodel.weight = best.sub.weight,
                               Covariate = 'None',
                               BMDL = B[, 1], BMD = B[, 2], BMDU = B[, 3],
                               logml = best.sub.logml,
                               Converged = best.sub.conv,
                               Divergent = best.sub.div)
  }
  rownames(model.weight) <- NULL

  if(any(best.sub.conv == 0 & lpw > 0.01, na.rm = TRUE)){
    warning('At least one selected submodel with non-negligible weight did not converge (Rhat lp__ >= 1.01); see column Converged in the summary.')
  }

  ## posterior medians of the parameters of the selected submodels (same names as in full.laplace_MA_Q_Cov)
  pars <- lapply(draws, function(dr) if(is.null(dr)) NULL else apply(dr, 2, stats::median))
  names(pars) <- paste0('par', model.names)

  out <- c(list(MA = maci,
                weights = lpw,
                data = data_all$data$org.data,
                summary = model.weight,
                submodels = lapply(select, function(s) if(is.null(s)) NULL else s$Weights),
                maxDose = maxD,
                BMD_Mixture = BMDq),
           pars,
           list(q = data_all$data$q,
                weight_type = 'BS'))

  if(keep.fits) out$fits <- select

  attr(out, "class") <- c("BMADRCov", "BS")

  return(out)
}
