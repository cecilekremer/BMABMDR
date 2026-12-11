## Internal helpers ------------------------------------------------------------

# row k of a prior matrix (covariate data) at columns idx, or element k of a prior vector (no covariate)
.prow <- function(M, k, idx) if(is.matrix(M)) M[k, idx] else M[k]

# log Jacobian of Stan's transformation to the unconstrained scale, at the parameter values `pars`
# (named vector as returned by rstan::optimizing). rstan::optimizing() returns the Hessian on the
# unconstrained scale, so the Laplace approximation needs this term when the prior is evaluated
# on the constrained scale. Bounds as declared in the stan models:
#   par1 (a)       > 0 (continuous) or in (0, 1) (quantal background)
#   par2 (BMD)     > 0
#   pars3i         > 0
#   pars3d, par6   in (0, 1)   (par6 = rho in the clustered continuous models)
#   rho (quantal, beta-binomial) in (0, 1)
#   par3/par4 (d), par5 unbounded: no Jacobian
.log_jac_laplace <- function(pars, quantal = FALSE){
  nm <- names(pars)
  v <- function(name) unname(pars[grepl(paste0('^', name, '(\\[|$)'), nm)])
  log_lb0  <- function(x) sum(log(x))               # lower = 0
  log_unit <- function(x) sum(log(x) + log1p(-x))   # lower = 0, upper = 1

  log_lb0(v('par2')) + log_lb0(v('pars3i')) + log_unit(v('pars3d')) +
    (if(quantal) log_unit(v('par1')) + log_unit(v('rho'))   # rho: absent (binomial) -> 0
     else log_lb0(v('par1')) + log_unit(v('par6')))
}

# Laplace weight given the log prior density at the mode
.laplace_w <- function(optMod, lld, min.ll, npar, lprior, quantal = FALSE){
  DIH <- det(-pracma::pinv(optMod$hessian))
  DIH <- ifelse(DIH < 0, 0, DIH)
  exp((npar/2)*log(2*pi) + 0.5*log(DIH) + lld - min.ll + lprior +
        .log_jac_laplace(optMod$par, quantal))
}

# parameter(s) nm from the optimised parameter vector
.get_par <- function(pars, nm, covar){
  nmpar <- names(pars)
  if(covar != 'none') pars[grep(paste0('^', nm, '\\['), nmpar)] else pars[nmpar == nm]
}

# continuous data: par1 = a, par2 = BMD, par3 = c, par4 = d, par5 = log precision
.fun.w.cont <- function(optMod, lld, min.ll, nlevels, dataMod, covar, QE4){

  D <- dataMod$data
  pars <- optMod$par

  a   <- .get_par(pars, 'par1', covar)
  bmd <- .get_par(pars, 'par2', covar)
  c   <- pars[names(pars) == 'par3']          # c never depends on the covariate
  d   <- .get_par(pars, 'par4', covar)
  s2  <- .get_par(pars, 'par5', covar)

  ia <- if(covar %in% c('a_sigma2', 'all')) seq_len(nlevels) else 1  # a and sigma2
  ib <- if(covar %in% c('BMD_d', 'all')) seq_len(nlevels) else 1     # BMD and d

  mu  <- if(QE4) D$priormuQ else D$priormu
  Sig <- if(QE4) D$priorSigmaQ else D$priorSigma
  td  <- if(QE4) D$truncdQ else D$truncd

  # log of the joint prior density = sum of the log densities of all parameters
  lprior <-
    # sigma2
    sum(dnorm(s2, .prow(mu, 5, ia), Sig[5, 5], log = TRUE)) +
    # d
    sum(log(truncnorm::dtruncnorm(d, b = td, mean = .prow(mu, 4, ib), sd = Sig[4, 4]))) +
    # a
    sum(log(mc2d::dpert(a, min = .prow(D$priorlb, 1, ia), max = .prow(D$priorub, 1, ia),
                        mode = .prow(mu, 1, ia), shape = D$shape.a))) +
    # BMD
    sum(log(mc2d::dpert(bmd, min = .prow(D$priorlb, 2, ib), max = .prow(D$priorub, 2, ib),
                        mode = .prow(mu, 2, ib), shape = D$shape.BMD))) +
    # c (once)
    log(mc2d::dpert(c, min = .prow(D$priorlb, 3, 1), max = .prow(D$priorub, 3, 1),
                    mode = .prow(mu, 3, 1), shape = D$shape.c))

  npar <- length(a) + length(bmd) + length(c) + length(d) + length(s2)

  .laplace_w(optMod, lld, min.ll, npar, lprior)
}

# quantal data: par1 = background, par2 = BMD, par3 = d
.fun.w.quant <- function(optMod, lld, min.ll, nlevels, dataMod, covar, QE4){

  D <- dataMod$data
  pars <- optMod$par

  a   <- .get_par(pars, 'par1', covar)
  bmd <- .get_par(pars, 'par2', covar)
  d   <- .get_par(pars, 'par3', covar)

  ia <- if(covar %in% c('background', 'all')) seq_len(nlevels) else 1  # background
  ib <- if(covar %in% c('BMD_d', 'all')) seq_len(nlevels) else 1       # BMD and d

  mu  <- if(QE4) D$priormuQ else D$priormu
  Sig <- if(QE4) D$priorSigmaQ else D$priorSigma
  td  <- if(QE4) D$truncdQ else D$truncd

  lprior <-
    # d
    sum(log(truncnorm::dtruncnorm(d, b = td, mean = .prow(mu, 3, ib), sd = Sig[3, 3]))) +
    # background
    sum(log(mc2d::dpert(a, min = .prow(D$priorlb, 1, ia), max = .prow(D$priorub, 1, ia),
                        mode = .prow(mu, 1, ia), shape = .prow(D$priorgama, 1, ia)))) +
    # BMD
    sum(log(mc2d::dpert(bmd, min = .prow(D$priorlb, 2, ib), max = .prow(D$priorub, 2, ib),
                        mode = .prow(mu, 2, ib), shape = .prow(D$priorgama, 2, ib))))

  npar <- length(a) + length(bmd) + length(d)

  .laplace_w(optMod, lld, min.ll, npar, lprior, quantal = TRUE)
}


#' Function to calculate weights for Laplace including a covariate effect (used internally)
#'
#' @param optMod model
#' @param lld loglikelihood
#' @param min.ll minimum loglikelihood among submodels
#' @param nlevels number of covariate levels
#' @param dataMod data for optMod
#' @param covar which parameters depend on covariate
#'
#' @description This function computes Laplace weights for a submodel. The prior density at the mode
#'              is the product of the prior densities of all parameters (computed on the log scale).
#'
#' @examples
#' \dontrun{
#' fun.w(optMod_asigma2, lld = ll_asigma2, min.ll = minll, nlevels = data_asigma2$data$nlevels, dataMod = data_asigma2, covar = 'a_sigma2')
#' }
#'
#' @importFrom truncnorm dtruncnorm
#'
#' @return .
#'
#' @export fun.w
#'
fun.w <- function(optMod, lld, min.ll, nlevels,
                  dataMod,
                  covar = c('a_sigma2', 'BMD_d', 'all', 'none')) {
  covar <- match.arg(covar, c('a_sigma2', 'BMD_d', 'all', 'none'))
  .fun.w.cont(optMod, lld, min.ll, nlevels, dataMod, covar, QE4 = FALSE)
}

#' @rdname fun.w
#' @export
fun.w.QE4 <- function(optMod, lld, min.ll, nlevels,
                      dataMod,
                      covar = c('a_sigma2', 'BMD_d', 'all', 'none')) {
  covar <- match.arg(covar, c('a_sigma2', 'BMD_d', 'all', 'none'))
  .fun.w.cont(optMod, lld, min.ll, nlevels, dataMod, covar, QE4 = TRUE)
}

#' @rdname fun.w
#' @export
fun.wQ <- function(optMod, lld, min.ll, nlevels,
                   dataMod,
                   covar = c('background', 'BMD_d', 'all', 'none')) {
  covar <- match.arg(covar, c('background', 'BMD_d', 'all', 'none'))
  .fun.w.quant(optMod, lld, min.ll, nlevels, dataMod, covar, QE4 = FALSE)
}

#' @rdname fun.w
#' @export
fun.wQ.QE4 <- function(optMod, lld, min.ll, nlevels,
                       dataMod,
                       covar = c('background', 'BMD_d', 'all', 'none')) {
  covar <- match.arg(covar, c('background', 'BMD_d', 'all', 'none'))
  .fun.w.quant(optMod, lld, min.ll, nlevels, dataMod, covar, QE4 = TRUE)
}

#' Function to perform model selection when including a covariate effect (used internally)
#'
#' @param model stan model with covariate effect
#' @param model_name model name
#' @param model.none stan model without covariate effect
#' @param loglik function to compute log-likelihood
#' @param data_asigma2 data for covariate effect on a_sigma2
#' @param data_dBMD data for covariate effect on BMD_d
#' @param data_all data for covariate effect on all
#' @param data_none data for covariate effect on none
#' @param prior.weightsCov vector of prior weights for the 4 submodels (defaults to rep(1,4), equal weight for each submodel)
#' @param pvec vector of probabilities for BMD credible interval
#' @param ndraws number of draws from posterior
#' @param td truncation for prior on d in QE4 model
#' @param seed random seed for reproducibility
#'
#' @description This function selects the best-fitting submodel
#'
#' @examples
#' \dontrun{
#' fun_cov_selection(model = stanmodels$mE4COV,
#' model_name = 'E4_N',
#' model.none = stanmodels$mE4,
#' loglik = ifelse(data_NCOV_all$data$data_type == 1, llfE4_NI_Cov, llfE4_ND_Cov),
#' data_asigma2 = data_NCOV_asigma2,
#' data_dBMD = data_NCOV_dBMD,
#' data_all = data_NCOV_all,
#' data_none = data_N_noCOV,
#' prior.weightsCov = rep(1, 4), # weights for the 4 sub-models
#' pvec = pvec,
#' ndraws = ndraws, td = data_NCOV_all$data$truncd, seed = seed)
#' }
#'
#' @return A list containing submodel weights, all fitted submodels, best submodel
#'
#' @export fun_cov_selection
#'
fun_cov_selection <- function(model, model_name, model.none, loglik, data_asigma2, data_dBMD,
                              data_all, data_none, prior.weightsCov = rep(1, 4),
                              pvec, ndraws, td, seed){

  # QE4 models use their own starting values (startQ), as in the analyses without covariate
  get_start <- function(dat) if(grepl('QE4', model_name)) dat$startQ else dat$start

  # fit all four submodels
  optMod_asigma2 <- fun_optimCov(model, data_asigma2$data,
                                 get_start(data_asigma2),
                                 ndraws, seed, pvec)

  if(class(optMod_asigma2) != 'stanfitOptim'){
    prior.weightsCov[1] <- 0
    ll_asigma2 <- NA
  }else{
    ll_asigma2 <- loglik(pars = optMod_asigma2$par, x = data_asigma2$data$x, n = data_asigma2$data$n,
                         m = data_asigma2$data$m, s2 = data_asigma2$data$s2,
                         qval = data_asigma2$data$q, shift = data_asigma2$data$shift, covar = 'a_sigma2',
                         nlevels = data_asigma2$data$nlevels,
                         trt_ind = data_asigma2$data$trt_ind)
  }


  optMod_dBMD <- fun_optimCov(model, data_dBMD$data,
                              get_start(data_dBMD), ndraws, seed, pvec)

  if(class(optMod_dBMD) != 'stanfitOptim'){
    prior.weightsCov[2] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_dBMD <- NA
  }else{
    ll_dBMD <- loglik(pars = optMod_dBMD$par, x = data_dBMD$data$x, n = data_dBMD$data$n,
                      m = data_dBMD$data$m, s2 = data_dBMD$data$s2,
                      qval = data_dBMD$data$q, shift = data_dBMD$data$shift, covar = 'BMD_d',
                      nlevels = data_dBMD$data$nlevels,
                      trt_ind = data_dBMD$data$trt_ind)
  }

  optMod_all <- fun_optimCov(model, data_all$data,
                             get_start(data_all), ndraws, seed, pvec)
  if(class(optMod_all) != 'stanfitOptim'){
    prior.weightsCov[3] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_all <- NA
  }else{
    ll_all <- loglik(pars = optMod_all$par, x = data_all$data$x, n = data_all$data$n,
                     m = data_all$data$m, s2 = data_all$data$s2,
                     qval = data_all$data$q, shift = data_all$data$shift, covar = 'all',
                     nlevels = data_all$data$nlevels,
                     trt_ind = data_all$data$trt_ind)
  }

  optMod_none <- fun_optim(model.none, data_none$data,
                           get_start(data_none), ndraws, seed, pvec)

  if(class(optMod_none) != 'stanfitOptim'){
    prior.weightsCov[4] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_none <- NA
  }else{
    ll_none <- loglik(pars = optMod_none$par, x = data_none$data$x, n = data_none$data$n,
                      m = data_none$data$m, s2 = data_none$data$s2,
                      qval = data_none$data$q, shift = data_none$data$shift, covar = 'none',
                      nlevels = 1,
                      trt_ind = data_all$data$trt_ind)
  }

  lls <- c(ll_asigma2, ll_dBMD, ll_all, ll_none)
  if(sum(is.na(lls)) == 4){
    # print(warning(paste0('Problems fitting model ', model_name, ', this model was excluded from the analysis.')))
    warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
    return(NULL)
  }else{
    max.ll = max(lls, na.rm = T)
    if(is.na(lls[which((max.ll-lls[!is.na(lls)]) < 709)][1])){
      lpw.sub <- rep(0, 4)
      lpw.sub[which(lls == max.ll)] <- 1
    }else{
      minll <- min(lls[which((max.ll-lls[!is.na(lls)]) < 709)], na.rm = T)

      # compute the weight of each model
      if(prior.weightsCov[1] > 0){
        if(grepl('QE4', model_name)){
          w_asigma2 <- fun.w.QE4(optMod_asigma2, lld = ll_asigma2, min.ll = minll, nlevels = data_asigma2$data$nlevels,
                                 dataMod = data_asigma2, covar = 'a_sigma2')
        }else{
          w_asigma2 <- fun.w(optMod_asigma2, lld = ll_asigma2, min.ll = minll, nlevels = data_asigma2$data$nlevels,
                             dataMod = data_asigma2, covar = 'a_sigma2')
        }
      }else{w_asigma2 <- 0}

      if(prior.weightsCov[2] > 0){
        if(grepl('QE4', model_name)){
          w_dBMD <- fun.w.QE4(optMod_dBMD, lld = ll_dBMD, min.ll = minll, nlevels = data_dBMD$data$nlevels,
                              dataMod = data_dBMD, covar = 'BMD_d')
        }else{
          w_dBMD <- fun.w(optMod_dBMD, lld = ll_dBMD, min.ll = minll, nlevels = data_dBMD$data$nlevels,
                          dataMod = data_dBMD, covar = 'BMD_d')
        }
      }else{w_dBMD <- 0}

      if(prior.weightsCov[3] > 0){
        if(grepl('QE4', model_name)){
          w_all <- fun.w.QE4(optMod_all, lld = ll_all, min.ll = minll, nlevels = data_all$data$nlevels,
                             dataMod = data_all, covar = 'all')
        }else{
          w_all <- fun.w(optMod_all, lld = ll_all, min.ll = minll, nlevels = data_all$data$nlevels,
                         dataMod = data_all, covar = 'all')
        }
      }else{w_all <- 0}

      if(prior.weightsCov[4] > 0){
        if(grepl('QE4', model_name)){
          w_none <- fun.w.QE4(optMod_none, lld = ll_none, min.ll = minll, nlevels = 1,
                              dataMod = data_none, covar = 'none')
        }else{
          w_none <- fun.w(optMod_none, lld = ll_none, min.ll = minll, nlevels = 1,
                          dataMod = data_none, covar = 'none')
        }
      }else{w_none <- 0}

      w <- c(w_asigma2, w_dBMD, w_all, w_none)
      w <- ifelse(w == 'Inf' | is.na(w), 0, w)
      prior.weightsCov = prior.weightsCov/sum(prior.weightsCov==1)
      lpw.sub=(prior.weightsCov*w)/sum(prior.weightsCov*w)
    }

    if(all(lpw.sub == 'NaN')){
      warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
      return(NULL)
    }else{

      if(max(lpw.sub, na.rm = T) == lpw.sub[4]){
        best.submodel <- optMod_none
        best.submodel.name <- 'none'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[1]){
        best.submodel <- optMod_asigma2
        best.submodel.name <- 'a_sigma2'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[2]){
        best.submodel <- optMod_dBMD
        best.submodel.name <- 'BMD_d'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[3]){
        best.submodel <- optMod_all
        best.submodel.name <- 'all'
      }

      return(list(Weights = data.frame(Covariate = c('a_sigma2', 'BMD_d', 'all', 'none'), Loglik = lls,
                                       # BIC = c(BIC.asigma2, BIC.dBMD, BIC.all, BIC.none)
                                       Weights = lpw.sub),
                  a_sigma2 = optMod_asigma2,
                  BMD_d = optMod_dBMD,
                  all = optMod_all,
                  none = optMod_none,
                  best.submodel = best.submodel,
                  best.submodel.name = best.submodel.name

      ))
    }
  }
}


#' @rdname fun_cov_selection
#' @export
fun_cov_selectionQ <- function(model, model_name, model.none, loglik, data_bkg, data_dBMD,
                               data_all, data_none, prior.weightsCov = rep(1, 4),
                               pvec, ndraws, td, seed){

  # QE4 models use their own starting values (startQ), as in the analyses without covariate
  get_start <- function(dat) if(grepl('QE4', model_name)) dat$startQ else dat$start


  # fit all four submodels
  optMod_bkg <- fun_optimQCov(model, data_bkg$data,
                              get_start(data_bkg), ndraws, seed, pvec)

  if(class(optMod_bkg) != 'stanfitOptim'){
    prior.weightsCov[1] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_bkg <- NA
  }else{
    ll_bkg <- loglik(pars = optMod_bkg$par, x = data_bkg$data$x,
                     n = data_bkg$data$n, y = data_bkg$data$y,
                     qval = data_bkg$data$q, covar = 'background',
                     nlevels = data_bkg$data$nlevels,
                     trt_ind = data_bkg$data$trt_ind)
  }

  optMod_dBMD <- fun_optimQCov(model, data_dBMD$data,
                               get_start(data_dBMD), ndraws, seed, pvec)

  if(class(optMod_dBMD) != 'stanfitOptim'){
    prior.weightsCov[2] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_dBMD <- NA
  }else{
    ll_dBMD <- loglik(pars = optMod_dBMD$par, x = data_dBMD$data$x,
                      n = data_dBMD$data$n, y = data_dBMD$data$y,
                      qval = data_dBMD$data$q, covar = 'BMD_d',
                      nlevels = data_dBMD$data$nlevels,
                      trt_ind = data_dBMD$data$trt_ind)
  }

  optMod_all <- fun_optimQCov(model, data_all$data,
                              get_start(data_all), ndraws, seed, pvec)

  if(class(optMod_all) != 'stanfitOptim'){
    prior.weightsCov[3] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_all <- NA
  }else{
    ll_all <- loglik(pars = optMod_all$par, x = data_all$data$x,
                     n = data_all$data$n, y = data_all$data$y,
                     qval = data_all$data$q, covar = 'all',
                     nlevels = data_all$data$nlevels,
                     trt_ind = data_all$data$trt_ind)
  }

  optMod_none <- fun_optimQ(model.none, data_none$data,
                            get_start(data_none), ndraws, seed, pvec)

  if(class(optMod_none) != 'stanfitOptim'){
    prior.weightsCov[4] <- 0
    # warning('Difficulties fitting the Probit (Lognormal) model; prior weight was set to 0 and the model is not included in model averaging')
    ll_none <- NA
  }else{
    ll_none <- loglik(pars = optMod_none$par, x = data_none$data$x,
                      n = data_none$data$n, y = data_none$data$y,
                      qval = data_none$data$q, covar = 'none',
                      nlevels = 1,
                      trt_ind = data_all$data$trt_ind)
  }

  lls <- c(ll_bkg, ll_dBMD, ll_all, ll_none)
  if(sum(is.na(lls)) == 4){
    # print(warning(paste0('Problems fitting model ', model_name, ', this model was excluded from the analysis.')))
    warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
    return(NULL)
  }else{
    max.ll = max(lls, na.rm = T)
    if(is.na(lls[which((max.ll-lls[!is.na(lls)]) < 709)][1])){
      lpw.sub <- rep(0, 4)
      lpw.sub[which(lls == max.ll)] <- 1
    }else{
      minll <- min(lls[which((max.ll-lls[!is.na(lls)]) < 709)], na.rm = T)

      # compute the weight of each model
      if(prior.weightsCov[1] > 0){
        if(grepl('QE4', model_name)){
          w_bkg <- fun.wQ.QE4(optMod_bkg, lld = ll_bkg, min.ll = minll, nlevels = data_bkg$data$nlevels,
                              dataMod = data_bkg, covar = 'background')
        }else{
          w_bkg <- fun.wQ(optMod_bkg, lld = ll_bkg, min.ll = minll, nlevels = data_bkg$data$nlevels,
                          dataMod = data_bkg, covar = 'background')
        }
      }else{w_bkg <- 0}

      if(prior.weightsCov[2] > 0){
        if(grepl('QE4', model_name)){
          w_dBMD <- fun.wQ.QE4(optMod_dBMD, lld = ll_dBMD, min.ll = minll, nlevels = data_dBMD$data$nlevels,
                               dataMod = data_dBMD, covar = 'BMD_d')
        }else{
          w_dBMD <- fun.wQ(optMod_dBMD, lld = ll_dBMD, min.ll = minll, nlevels = data_dBMD$data$nlevels,
                           dataMod = data_dBMD, covar = 'BMD_d')
        }
      }else{w_dBMD <- 0}

      if(prior.weightsCov[3] > 0){
        if(grepl('QE4', model_name)){
          w_all <- fun.wQ.QE4(optMod_all, lld = ll_all, min.ll = minll, nlevels = data_all$data$nlevels,
                              dataMod = data_all, covar = 'all')
        }else{
          w_all <- fun.wQ(optMod_all, lld = ll_all, min.ll = minll, nlevels = data_all$data$nlevels,
                          dataMod = data_all, covar = 'all')
        }
      }else{w_all <- 0}

      if(prior.weightsCov[4] > 0){
        if(grepl('QE4', model_name)){
          w_none <- fun.wQ.QE4(optMod_none, lld = ll_none, min.ll = minll, nlevels = 1,
                               dataMod = data_none, covar = 'none')
        }else{
          w_none <- fun.wQ(optMod_none, lld = ll_none, min.ll = minll, nlevels = 1,
                           dataMod = data_none, covar = 'none')
        }
      }else{w_none <- 0}

      w <- c(w_bkg, w_dBMD, w_all, w_none)
      w <- ifelse(w == 'Inf' | is.na(w), 0, w)
      prior.weightsCov = prior.weightsCov/sum(prior.weightsCov==1)
      lpw.sub=(prior.weightsCov*w)/sum(prior.weightsCov*w)
    }

    if(all(lpw.sub == 'NaN')){
      warning(gettextf('Problems fitting model %1$s, this model was excluded from the analysis', model_name))
      return(NULL)
    }else{

      if(max(lpw.sub, na.rm = T) == lpw.sub[4]){
        best.submodel <- optMod_none
        best.submodel.name <- 'none'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[1]){
        best.submodel <- optMod_bkg
        best.submodel.name <- 'background'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[2]){
        best.submodel <- optMod_dBMD
        best.submodel.name <- 'BMD_d'
      }else if(max(lpw.sub, na.rm = T) == lpw.sub[3]){
        best.submodel <- optMod_all
        best.submodel.name <- 'all'
      }


      return(list(Weights = data.frame(Covariate = c('background', 'BMD_d', 'all', 'none'), Loglik = lls,
                                       # BIC = c(BIC.bkg, BIC.dBMD, BIC.all, BIC.none)
                                       Weights = lpw.sub),
                  bkg = optMod_bkg,
                  BMD_d = optMod_dBMD,
                  all = optMod_all,
                  none = optMod_none,
                  best.submodel = best.submodel,
                  best.submodel.name = best.submodel.name

      ))
    }

  }


}

