# The stan models add their prior densities with target += (normal_lpdf, uniform_lpdf and the truncation
# term), so the log density is fully normalised. This is required for bridge sampling: marginal likelihoods
# (and Bayes factors) of different models are only comparable when no normalising constant is dropped.
# The reference densities are calculated independently in R. (Abal et al. 2017, tetrodotoxin lethality.)

test_that("stan log densities are fully normalised (saturated and inverse exponential quantal models)", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("rstan")

  stanmods <- utils::getFromNamespace("stanmodels", "BMABMDR")

  TTX <- data.frame(xx  = c(25, 75, 125, 250, 500, 1000),
                    yy  = c(0, 0, 0, 4, 4, 3),
                    n.a = c(9, 9, 9, 7, 5, 3))
  qdat <- PREP_DATA_QA(data = TTX, sumstats = TRUE, q = 0.10)

  # fully normalised modified PERT log density
  dpert_log <- function(x, lb, md, ub, gama){
    alpha <- 1 + gama * (md - lb) / (ub - lb)
    beta  <- 1 + gama * (ub - md) / (ub - lb)
    dbeta((x - lb) / (ub - lb), shape1 = alpha, shape2 = beta, log = TRUE) - log(ub - lb)
  }

  ## saturated model ---------------------------------------------------------------------
  y <- TTX$yy; n <- TTX$n.a; K <- length(y)
  p_obs <- y / n
  lb <- .Machine$double.xmin
  ub <- min(1.5 * prop.test(y[1], n[1])$conf.int[2], 1 - 1 / (10 * n[1]))
  md <- max(p_obs[1], 1 / (5 * n[1]))
  inc_ub <- min(max(abs(diff(p_obs))) * 10, 1)

  dat_SM <- list(N = K, Ndose = K, n_litter = rep(1L, K), maxl = 1L,
                 n = matrix(as.integer(n), ncol = 1), y = matrix(as.integer(y), ncol = 1),
                 use_data = matrix(1L, nrow = K, ncol = 1),
                 priormu = c(md, 0), priorlb = lb, priorub = c(ub, inc_ub), priorgama = 4,
                 eps = .Machine$double.xmin, is_bin = 1L, is_betabin = 0L, force_monotone = 0L)
  SM0 <- rstan::sampling(stanmods$mSM_Q, data = dat_SM, chains = 0, refresh = 0)

  theta <- c(0.05, 0, 0, 0.50, 0.30, 0.10)
  lp_stan_SM <- rstan::log_prob(SM0, upars = theta, adjust_transform = FALSE)

  p <- cumsum(theta)
  p[p <= 0] <- 0.0001
  p[p >= 1] <- 0.9999
  lp_ref_SM <- dpert_log(theta[1], lb, md, ub, 4) +
    sum(dunif(theta[-1], min = -inc_ub, max = inc_ub, log = TRUE)) +
    sum(dbinom(y, n, p, log = TRUE))

  expect_equal(unname(lp_stan_SM), lp_ref_SM, tolerance = 1e-8)

  ## inverse exponential model (normal prior on d, truncated) ------------------------------
  dat_IE <- qdat$data
  IE0 <- rstan::sampling(stanmods$mIE4_Q, data = dat_IE, chains = 0, refresh = 0)

  a <- 0.025; k <- 0.17; z <- 1
  lp_stan_IE <- rstan::log_prob(IE0, upars = c(qlogis(a), log(k), z), adjust_transform = FALSE)

  mu <- dat_IE$priormu[3]; sig <- dat_IE$priorSigma[3, 3]; upper <- dat_IE$truncd
  lp_z <- dnorm(z, mean = mu, sd = sig, log = TRUE) - pnorm(upper, mean = mu, sd = sig, log.p = TRUE)

  d <- exp(z)
  b <- -exp(log(k) * d) * log(dat_IE$q)
  pp <- a + (1 - a) * exp(-b * dat_IE$x^(-d))
  ll_IE <- sum(lchoose(dat_IE$n, dat_IE$y) + dat_IE$y * log(pp + dat_IE$eps) +
                 (dat_IE$n - dat_IE$y) * log(1 - pp + dat_IE$eps))

  lp_ref_IE <- dpert_log(a, dat_IE$priorlb[1], dat_IE$priormu[1], dat_IE$priorub[1], dat_IE$priorgama[1]) +
    dpert_log(k, dat_IE$priorlb[2], dat_IE$priormu[2], dat_IE$priorub[2], dat_IE$priorgama[2]) +
    lp_z + ll_IE

  expect_equal(unname(lp_stan_IE), lp_ref_IE, tolerance = 1e-8)
})
