
###############################################################################
## Preliminary test for intra-litter correlation (litter effect)
##
## Bayes factor comparing a saturated model (one mean / probability per dose
## group) with and without intra-litter correlation, using bridge sampling.
## The result is reported only; it is up to the user to decide whether models
## accounting for the litter effect are used.
###############################################################################


## Internal helpers ------------------------------------------------------------

# fit the model without (est_rho = 0) and with (est_rho = 1) intra-litter correlation,
# and compute the log marginal likelihoods with bridge sampling
.fit_litter_pair <- function(mod, sdat, init_fun,
                             nrchains, nriterations, warmup, delta, treedepth, seed){

  out <- list()

  for(k in c(0L, 1L)){

    dk <- sdat
    dk$est_rho <- k
    lab <- if(k == 0L) 'no correlation' else 'correlation'

    fit <- tryCatch(rstan::sampling(mod, data = dk, init = init_fun(k),
                                    chains = nrchains, iter = nriterations, warmup = warmup,
                                    seed = seed,
                                    control = list(adapt_delta = delta, max_treedepth = treedepth),
                                    refresh = 0, show_messages = FALSE),
                    error = function(e) NULL)
    if(is.null(fit) || !inherits(fit, 'stanfit') || fit@mode != 0L){
      stop(gettextf('MCMC failed for the model with %s', lab))
    }

    set.seed(seed)
    bs <- bridgesampling::bridge_sampler(fit, silent = TRUE)
    cv <- tryCatch(as.numeric(bridgesampling::error_measures(bs)$cv), error = function(e) NA_real_)

    s <- rstan::summary(fit)$summary
    div <- sum(sapply(rstan::get_sampler_params(fit, inc_warmup = FALSE),
                      function(x) sum(x[, 'divergent__']))) / (nrchains * (nriterations - warmup))

    out[[k + 1]] <- list(fit = fit, logml = bs$logml, cv = cv,
                         Rhat_max = suppressWarnings(max(s[, 'Rhat'], na.rm = TRUE)),
                         divergent = div)
  }

  names(out) <- c('no_correlation', 'correlation')
  out
}

# assemble the output of anycorrelationC / anycorrelationQ
.litter_result <- function(fits){

  logml <- c(no_correlation = fits$no_correlation$logml, correlation = fits$correlation$logml)
  log_bf10 <- unname(logml['correlation'] - logml['no_correlation'])
  bf10 <- exp(log_bf10)

  rho_draws <- as.numeric(rstan::extract(fits$correlation$fit, pars = 'rho')$rho)
  rho_q <- stats::quantile(rho_draws, c(0.05, 0.5, 0.95))
  names(rho_q) <- c('5%', '50%', '95%')

  diagn <- data.frame(model = c('no correlation', 'correlation'),
                      logml = unname(logml),
                      logml_cv = c(fits$no_correlation$cv, fits$correlation$cv),
                      Rhat_max = c(fits$no_correlation$Rhat_max, fits$correlation$Rhat_max),
                      divergent = c(fits$no_correlation$divergent, fits$correlation$divergent))

  if(any(diagn$Rhat_max >= 1.01, na.rm = TRUE) || any(diagn$divergent > 0, na.rm = TRUE)){
    warning('Convergence problems in the correlation test (Rhat >= 1.01 or divergent transitions); see $diagnostics. Consider increasing nriterations or delta.')
  }
  if(any(diagn$logml_cv > 0.1, na.rm = TRUE)){
    warning('The bridge sampling estimate is imprecise (logml_cv > 0.1); consider increasing nriterations.')
  }

  fmt_bf <- function(lb) if(lb > log(1e6)) sprintf('> 1e6 (log BF = %.1f)', lb) else format(signif(exp(lb), 3))
  rho_txt <- sprintf('posterior median intra-litter correlation %.3f, 90%% credible interval %.3f - %.3f',
                     rho_q[2], rho_q[1], rho_q[3])

  if(bf10 >= 10){
    mess <- paste0('Preliminary analysis found strong evidence of intra-litter correlation (Bayes factor ',
                   fmt_bf(log_bf10), ' in favour of correlation; ', rho_txt,
                   '). Models accounting for the litter effect are recommended.')
  }else if(bf10 <= 1/10){
    mess <- paste0('Preliminary analysis found strong evidence of no intra-litter correlation (Bayes factor ',
                   fmt_bf(-log_bf10), ' in favour of no correlation; ', rho_txt,
                   '). Models without litter effect should be used.')
  }else{
    mess <- paste0('Preliminary analysis found inconclusive evidence for intra-litter correlation (Bayes factor ',
                   format(signif(bf10, 3)), ' in favour of correlation; ', rho_txt,
                   '). Accounting for the litter effect is the conservative choice.')
  }

  list(bf10 = bf10,
       log_bf10 = log_bf10,
       bf01 = 1/bf10,
       rho = rho_q,
       logml = logml,
       diagnostics = diagn,
       bf.message = mess)
}


#' Preliminary test for intra-litter correlation (litter effect)
#'
#' @description Bayes factor for the presence of intra-litter correlation, comparing a saturated model
#'              (a separate mean or probability per dose group) with and without correlation between
#'              observations from the same litter. The marginal likelihoods of both models are computed with
#'              bridge sampling. The test is meant as a preliminary check before the BMD analysis: the result
#'              is reported, and it is up to the user to decide whether models accounting for the litter effect
#'              are used.
#'
#'              \code{anycorrelationC} is used for continuous individual-level data. Within a litter, observations
#'              are multivariate normal with exchangeable correlation \eqn{\rho} (as in the clustered continuous models);
#'              the model without correlation has \eqn{\rho = 0}. Responses are standardized before fitting;
#'              this does not affect the Bayes factor.
#'
#'              \code{anycorrelationQ} is used for quantal data with one row per litter. The model without
#'              correlation is binomial; the model with correlation is beta-binomial with intra-litter correlation
#'              \eqn{\rho} (as in the clustered quantal models).
#'
#' @param data a dataframe with individual-level data, columns in the order dose, response, litter
#' @param log.transform logical, should the responses be log-transformed before testing (default FALSE)
#' @param dose.a vector of doses, one element per litter
#' @param y.a vector with the number of affected per litter
#' @param n.a vector with the litter sizes
#' @param prior.rho shape parameters of the beta prior on the intra-litter correlation \eqn{\rho} (default c(1,1), a uniform prior)
#' @param prior.p shape parameters of the beta prior on the probability of response per dose group (default c(1,1))
#' @param nrchains number of MCMC chains
#' @param nriterations number of MCMC iterations per chain
#' @param warmup number of MCMC iterations for warmup
#' @param delta adapt_delta value for the HMC in stan
#' @param treedepth max_treedepth value for the HMC in stan
#' @param seed random seed
#'
#' @details A Bayes factor of at least 10 is reported as strong evidence of intra-litter correlation, and a Bayes factor
#'          of at most 1/10 as strong evidence of no correlation. Note that a Bayes factor for a point null hypothesis
#'          (\eqn{\rho = 0}) depends on the prior on \eqn{\rho}: a prior that puts more mass on large correlations
#'          gives more support to the model without correlation when the true correlation is small.
#'
#' @examples
#' \dontrun{
#' # continuous: individual data (dose, response, litter)
#' anycorrelationC(data.frame(dose = das$dose, response = das$weight, litter = das$litter))
#'
#' # quantal: one row per litter
#' anycorrelationQ(dose.a = dat$dose, y.a = dat$y, n.a = dat$n)
#' }
#'
#' @return `bf10` Bayes factor in favour of intra-litter correlation
#' @return `log_bf10` its logarithm
#' @return `bf01` Bayes factor in favour of no correlation
#' @return `rho` posterior median and 90% credible interval of the intra-litter correlation
#' @return `logml` log marginal likelihoods of the models without and with correlation
#' @return `diagnostics` bridge sampling error and convergence diagnostics of both models
#' @return `bf.message` message summarizing the result
#'
#' @export anycorrelationC
#'
anycorrelationC <- function(data, log.transform = FALSE, prior.rho = c(1, 1),
                            nrchains = 3, nriterations = 3000, warmup = 1000,
                            delta = 0.95, treedepth = 12, seed = 123){

  d <- data.frame(dose = data[[1]], y = data[[2]], litter = data[[3]])
  d <- d[stats::complete.cases(d), ]

  if(log.transform){
    if(any(d$y <= 0)) stop('log.transform = TRUE requires strictly positive responses')
    d$y <- log(d$y)
  }

  ## standardize: a constant Jacobian, identical for both models, so it cancels in the Bayes factor
  ctr <- mean(d$y)
  scl <- stats::sd(d$y)
  if(!is.finite(scl) || scl == 0) stop('the responses show no variation')
  d$z <- (d$y - ctr)/scl

  doses <- sort(unique(d$dose))
  d$dose_id <- match(d$dose, doses)
  d$cluster <- interaction(d$dose_id, d$litter, drop = TRUE)   # litter within dose group

  sp <- split(d$z, d$cluster)
  nl <- vapply(sp, length, integer(1))
  s1 <- vapply(sp, sum, numeric(1))
  s2 <- vapply(sp, function(v) sum(v^2), numeric(1))
  dose_of <- as.integer(tapply(d$dose_id, d$cluster, function(v) v[1]))

  if(all(nl == 1)) stop('all litters have size 1: intra-litter correlation cannot be estimated')

  L <- length(nl)
  Ndose <- length(doses)
  sdat <- list(Ndose = Ndose, L = L,
               dose = array(dose_of, dim = L), nl = array(as.integer(nl), dim = L),
               s1 = array(unname(s1), dim = L), s2 = array(unname(s2), dim = L),
               prior_mu_mean = 0, prior_mu_sd = 5,          # standardized scale
               prior_lsigma_mean = 0, prior_lsigma_sd = 2,
               a_rho = prior.rho[1], b_rho = prior.rho[2])

  ## starting values
  mu0 <- as.numeric(tapply(d$z, d$dose_id, mean))
  ls0 <- log(max(stats::sd(d$z - mu0[d$dose_id]), 1e-3))
  init_fun <- function(est_rho){
    function(){
      list(mu = array(mu0 + stats::rnorm(Ndose, 0, 0.01), dim = Ndose),
           log_sigma = ls0 + stats::rnorm(1, 0, 0.01),
           rho = array(if(est_rho == 1) 0.1 else numeric(0), dim = est_rho))
    }
  }

  fits <- .fit_litter_pair(stanmodels$mLitterN, sdat, init_fun,
                           nrchains, nriterations, warmup, delta, treedepth, seed)

  .litter_result(fits)
}


#' @rdname anycorrelationC
#' @export
anycorrelationQ <- function(dose.a, y.a, n.a, prior.rho = c(1, 1), prior.p = c(1, 1),
                            nrchains = 3, nriterations = 3000, warmup = 1000,
                            delta = 0.95, treedepth = 12, seed = 123){

  d <- data.frame(dose = dose.a, y = y.a, n = n.a)
  d <- d[stats::complete.cases(d), ]

  if(any(d$y < 0 | d$n < 0 | d$y > d$n)) stop('y.a must be between 0 and n.a')
  if(any(abs(d$y - round(d$y)) > 1e-8 | abs(d$n - round(d$n)) > 1e-8)) stop('y.a and n.a must be integers')
  if(all(d$n <= 1)) stop('all litters have size 1: intra-litter correlation cannot be estimated')

  doses <- sort(unique(d$dose))
  dose_id <- match(d$dose, doses)
  L <- nrow(d)
  Ndose <- length(doses)

  sdat <- list(Ndose = Ndose, L = L,
               dose = array(as.integer(dose_id), dim = L),
               n = array(as.integer(round(d$n)), dim = L),
               y = array(as.integer(round(d$y)), dim = L),
               a_p = prior.p[1], b_p = prior.p[2],
               a_rho = prior.rho[1], b_rho = prior.rho[2])

  ## starting values
  p0 <- as.numeric(tapply(d$y, dose_id, sum) / tapply(d$n, dose_id, sum))
  p0 <- pmin(pmax(p0, 0.02), 0.98)
  init_fun <- function(est_rho){
    function(){
      list(p = array(pmin(pmax(p0 + stats::rnorm(Ndose, 0, 0.005), 0.01), 0.99), dim = Ndose),
           rho = array(if(est_rho == 1) 0.1 else numeric(0), dim = est_rho))
    }
  }

  fits <- .fit_litter_pair(stanmodels$mLitterQ, sdat, init_fun,
                           nrchains, nriterations, warmup, delta, treedepth, seed)

  .litter_result(fits)
}
