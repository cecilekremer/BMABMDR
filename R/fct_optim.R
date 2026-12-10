
#' Check whether an optimization result is usable
#'
#' Internal helper that tests whether the output of
#' \code{rstan::optimizing()} (possibly wrapped in \code{try()}) is a
#' converged fit with a valid matrix of approximate posterior draws. It never
#' throws an error, so it is safe to use in \code{while} and \code{if}
#' conditions.
#'
#' @param o Result of \code{try(rstan::optimizing(...), silent = TRUE)}. This
#'   can be a list, a \code{"try-error"} object, or any other object.
#' @param ndraws Integer. Number of draws requested from
#'   \code{rstan::optimizing()} (argument \code{draws}). The element
#'   \code{theta_tilde} must have exactly this many rows.
#'
#' @return A single logical value: \code{TRUE} if \code{o} is a list with
#'   \code{return_code == 0} and a matrix \code{theta_tilde} with
#'   \code{ndraws} rows, and \code{FALSE} otherwise.
#'
#' @keywords internal
#' @noRd
opt_ok <- function(o, ndraws) {
  is.list(o) && !inherits(o, "try-error") &&
    !is.null(o$return_code) && isTRUE(o$return_code == 0) &&
    is.matrix(o$theta_tilde) && nrow(o$theta_tilde) == ndraws
}

#' Check that starting values lie inside the domain of the Stan program
#'
#' Internal helper. Starting \code{rstan::optimizing()} at a point where the
#' model throws (e.g. \code{inv_Phi}, \code{logit} or \code{log} of an
#' invalid argument) can abort the R session in some rstan builds, so inits are
#' validated in R before Stan is called.
#'
#' @param svh Named list of initial values (par1, par2, pars3i, pars3d, par4, ...).
#' @param data Stan data list.
#'
#' @return \code{TRUE} if the inits are finite and inside the parameter bounds.
#'
#' @keywords internal
#' @noRd
init_valid <- function(svh, data) {
  if (!is.list(svh)) return(FALSE)
  allv <- suppressWarnings(as.numeric(unlist(svh)))
  if (length(allv) == 0 || any(!is.finite(allv))) return(FALSE)
  if (any(svh$par1 <= 0) || any(svh$par2 <= 0)) return(FALSE)
  if (length(svh$pars3i) && any(svh$pars3i <= 0)) return(FALSE)
  if (length(svh$pars3d) && any(svh$pars3d <= 0 | svh$pars3d >= 1)) return(FALSE)
  if (!is.null(data$data_type) && (data$data_type == 2 || data$data_type == 4)) {
    shift <- if (is.null(data$shift)) 0 else data$shift
    if (any(log(svh$par1) - shift <= 0)) return(FALSE)
  }
  TRUE
}


#' Check starting values for the quantal-response (Q) models
#'
#' Internal helper: \code{par1} (background) must lie in (0, 1), \code{par2}
#' (BMD) must be positive, \code{rho} (if present) must lie in (0, 1) and all
#' values must be finite. See
#' \code{init_valid}.
#'
#' @param svh Named list of initial values (par1, par2, par3, ...).
#'
#' @return \code{TRUE} if the inits are inside the parameter bounds.
#'
#' @keywords internal
#' @noRd
init_valid_Q <- function(svh) {
  if (!is.list(svh)) return(FALSE)
  allv <- suppressWarnings(as.numeric(unlist(svh)))
  if (length(allv) == 0 || any(!is.finite(allv))) return(FALSE)
  if (any(svh$par1 <= 0 | svh$par1 >= 1)) return(FALSE)
  if (any(svh$par2 <= 0)) return(FALSE)
  if (length(svh$rho) && any(svh$rho <= 0 | svh$rho >= 1)) return(FALSE)
  TRUE
}

#' Function to perform Laplace approximation for a given dose-response model (used internally).
#'
#' @param mod stan model
#' @param data list containing the data to be passed to the stan model
#' @param stv list of starting values
#' @param ndraws number of draws to be made from the posterior distribution
#' @param seed random seed for reproducibility
#' @param pvec probability vector to compute credible interval for the BMD
#'
#' @examples
#' \dontrun{
#' fun_optim(stanmodels$mE4, data, start, 30000, 123, c(0.05,0.5,0.95))
#' }
#'
#' @return a stan results object, which is a list containing point estimates, value of the log-posterior, value of the return code from the optimizer, Hessian matrix, matrix of parameter draws
#'
#' @export fun_optim
#'
fun_optim = function(mod, data, stv,
                     ndraws,seed,pvec){

  opt <- NA
  if(init_valid(stv, data)){
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=stv, hessian=TRUE),silent=T)
  }
  # (no fallback call without init: starting Stan at a random point can abort R)
  # if(class(opt) == 'try-error'){
  #   opt = c(NA, NA, NA)
  # }
  n.attempts <- 1
  # while((opt$return_code != 0 || is.null(opt)) && n.attempts < 100){
  while(!opt_ok(opt, ndraws) && n.attempts < 100){
    svh=stv
    par = unname(unlist(svh))

    if(data$is_informative_a == 1){
      par[1] = runif(1, data$priorlb[1], data$priorub[1])
    }else{
      par[1] = par[1] + rnorm(1, sd = 0.01*abs(par[1]))
    }
    if(data$is_informative_c == 1){
      if(data$is_increasing == 1){
        par[3] = runif(1, data$priorlb[3] - data$L, data$priorub[3] - data$L)
      }else{
        par[3] = runif(1, data$priorlb[3] / data$U, data$priorub[3] / data$U)
      }
    }else{
      par[3] = par[3] + rnorm(1, sd = 0.01*abs(par[3]))
    }

    ## for decreasing, par[3] < 1
    if(data$is_decreasing == 1 & par[3] > 1){
      par[3] = 0.9999
    }

    if(data$is_informative_BMD == 1){
      par[2] = runif(1, data$priorlb[2], data$priorub[2])
    }else{
      par[2] = par[2] + rnorm(1, sd = 0.01*abs(par[2]))
    }
    par[4:5] = par[4:5] + rnorm(2, sd = 0.01*abs(par[4:5]))

    ## BMD between 0 and 1
    # if(par[2] > 1) par[2] = 0.9

    if(data$data_type==1|data$data_type==2){
      pars3d = numeric()
      pars3i = par[3]
      dim(pars3d)=0
      dim(pars3i)=1
      svh = list(par1=par[1],par2=par[2],pars3i=pars3i,pars3d=pars3d,par4=par[4],par5=par[5])
    }else if(data$data_type==3|data$data_type==4){
      pars3d = par[3]
      pars3i = numeric()
      dim(pars3d)=1
      dim(pars3i)=0
      svh = list(par1=par[1],par2=par[2],pars3i=pars3i,pars3d=pars3d,par4=par[4],par5=par[5])
    }
    if(!init_valid(svh, data)){ # never start Stan at an invalid point
      n.attempts <- n.attempts + 1
      next
    }
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=svh,hessian=TRUE),silent=T)

    n.attempts <- n.attempts + 1
  }

  good <- is.list(opt) && !inherits(opt, "try-error") &&
    is.matrix(opt$theta_tilde) && nrow(opt$theta_tilde) == ndraws
  if(!good){
    opt = c(NA, NA, NA)
  }else{
    attr(opt, "class") <- "stanfitOptim"
  }

  return(opt)

}
#' @rdname fun_optim
#' @export
fun_optimC = function(mod, data, stv,
                      ndraws,seed,pvec){

  # opt_ok <- function(o) {
  #   is.list(o) && !inherits(o, "try-error") &&
  #     !is.null(o$return_code) && isTRUE(o$return_code == 0)
  # }

  opt <- NA
  if(init_valid(stv, data)){
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=stv, hessian=TRUE),silent=T)
  }
  # (no fallback call without init: starting Stan at a random point can abort R)
  # if(class(opt) == 'try-error'){
  #   opt = c(NA, NA, NA)
  # }
  n.attempts <- 1
  while(!opt_ok(opt, ndraws) && n.attempts < 100){
    svh=stv
    par = unname(unlist(svh))

    if(data$is_informative_a == 1){
      par[1] = runif(1, data$priorlb[1], data$priorub[1])
    }else{
      par[1] = par[1] + rnorm(1, sd = 0.01*abs(par[1]))
    }
    if(data$is_informative_c == 1){
      if(data$is_increasing == 1){
        par[3] = runif(1, data$priorlb[3] - data$L, data$priorub[3] - data$L)
      }else{
        par[3] = runif(1, data$priorlb[3] / data$U, data$priorub[3] / data$U)
      }
    }else{
      par[3] = par[3] + rnorm(1, sd = 0.01*abs(par[3]))
    }

    ## for decreasing, par[3] < 1
    if(data$is_decreasing == 1 & par[3] > 1){
      par[3] = 0.9999
    }

    if(data$is_informative_BMD == 1){
      par[2] = runif(1, data$priorlb[2], data$priorub[2])
    }else{
      par[2] = par[2] + rnorm(1, sd = 0.01*abs(par[2]))
    }
    par[4:6] = par[4:6] + rnorm(3, sd = 0.01*abs(par[4:5]))

    ## BMD between 0 and 1
    # if(par[2] > 1) par[2] = 0.9

    if(data$data_type==1|data$data_type==2){
      pars3d = numeric()
      pars3i = par[3]
      dim(pars3d)=0
      dim(pars3i)=1
      svh = list(par1=par[1],par2=par[2],pars3i=pars3i,pars3d=pars3d,par4=par[4],par5=par[5],par6=par[6])
    }else if(data$data_type==3|data$data_type==4){
      pars3d = par[3]
      pars3i = numeric()
      dim(pars3d)=1
      dim(pars3i)=0
      svh = list(par1=par[1],par2=par[2],pars3i=pars3i,pars3d=pars3d,par4=par[4],par5=par[5],par6=par[6])
    }
    if(!init_valid(svh, data)){ # never start Stan at an invalid point
      n.attempts <- n.attempts + 1
      next
    }
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=svh,hessian=TRUE),silent=T)
    n.attempts <- n.attempts + 1
  }

  good <- is.list(opt) && !inherits(opt, "try-error") &&
    is.matrix(opt$theta_tilde) && nrow(opt$theta_tilde) == ndraws
  if(!good){
    opt = c(NA, NA, NA)
  }else{
    attr(opt, "class") <- "stanfitOptim"
  }

  return(opt)

}
#' @rdname fun_optim
#' @export
fun_optimQ = function(mod, data, stv,
                      ndraws, seed, pvec){

  # only start Stan from a valid point (an invalid start can abort R)
  opt <- NA
  if(init_valid_Q(stv)){
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=stv, hessian=TRUE),silent=T)
  }
  # (no fallback call without init: starting Stan at a random point can abort R)

  n.attempts <- 1
  while(!opt_ok(opt, ndraws) && n.attempts < 100){ # set limit at 100 because takes longer if there are difficulties
    n.attempts <- n.attempts + 1
    svh = stv
    par = unname(unlist(svh))

    if(data$is_informative_a == 1){
      par[1] = runif(1, data$priorlb[1], data$priorub[1])
    }else{
      par[1] = par[1] + rnorm(1, sd = 0.01*abs(par[1]))
    }
    if(data$is_informative_BMD == 1){
      par[2] = runif(1, data$priorlb[2], data$priorub[2])
    }else{
      par[2] = par[2] + rnorm(1, sd = 0.01*abs(par[2]))
    }
    par[3] = par[3] + rnorm(1, sd = 0.01*abs(par[3]))

    svh = list(par1=par[1], par2=par[2], par3=par[3])
    if(!init_valid_Q(svh)) next   # never start Stan at an invalid point

    opt=try(rstan::optimizing(mod,data = data, init = svh,
                              seed=as.integer(seed), draws=ndraws, hessian=TRUE),silent=T)
  }

  good <- is.list(opt) && !inherits(opt, "try-error") &&
    is.matrix(opt$theta_tilde) && nrow(opt$theta_tilde) == ndraws
  if(!good){
    opt = c(NA, NA, NA)
  }else{
    attr(opt, "class") <- "stanfitOptim"
  }

  return(opt)

}
#' @rdname fun_optim
#' @export
fun_optimCov = function(mod, data, stv,
                        ndraws,seed,pvec){

  # --- helpers -------------------------------------------------------------
  # assemble a Stan init list with the right dimensions
  build_init <- function(a, bmd, p3, d, s, data) {
    if (data$data_type == 1 | data$data_type == 2) {
      pars3i <- as.numeric(p3); pars3d <- numeric()
    } else {
      pars3d <- as.numeric(p3); pars3i <- numeric()
    }
    svh <- list(par1 = a, par2 = bmd, pars3i = pars3i,
                pars3d = pars3d, par4 = d, par5 = s)
    dim(svh$par1)   <- data$nlevels_a
    dim(svh$par2)   <- data$nlevels_BMD
    dim(svh$pars3i) <- length(pars3i)
    dim(svh$pars3d) <- length(pars3d)
    dim(svh$par4)   <- data$nlevels_d
    dim(svh$par5)   <- data$nlevels_sigma
    svh
  }

  run_opt <- function(init) {
    try(rstan::optimizing(mod, data = data,
                          seed = as.integer(seed), draws = ndraws,
                          init = init, hessian = TRUE), silent = TRUE)
  }

  # --- first attempt: user start values, only if valid ----------------------
  opt <- NA
  if (init_valid(stv, data)) opt <- run_opt(stv)
  # NOTE: no fallback call to optimizing() without init: it starts Stan at
  # a random point and can abort the R session.

  # --- restart from the optimum found, read by parameter name ---------------
  if (is.list(opt) && !inherits(opt, "try-error") && !opt_ok(opt, ndraws)) {
    par <- opt$par
    pick <- function(nm) unname(par[grepl(paste0("^", nm, "\\["), names(par))])
    p3 <- if (data$data_type == 1 | data$data_type == 2) pick("pars3i") else pick("pars3d")
    svh <- build_init(pick("par1"), pick("par2"), p3, pick("par4"), pick("par5"), data)
    if (init_valid(svh, data)) opt <- run_opt(svh)
  }

  # --- jittered restarts, skipping invalid inits -----------------------------
  n.attempts <- 1
  while(!opt_ok(opt, ndraws) && n.attempts < 10){
    n.attempts <- n.attempts + 1
    par = unname(unlist(stv))

    a = par[1:data$nlevels_a]
    bmd = par[(data$nlevels_a+1):(data$nlevels_a+data$nlevels_BMD)]
    c = par[(data$nlevels_a+data$nlevels_BMD+1):(data$nlevels_a+data$nlevels_BMD+1)]
    d = par[(data$nlevels_a+data$nlevels_BMD+2):(data$nlevels_a+data$nlevels_BMD+1+data$nlevels_d)]
    s = par[(data$nlevels_a+data$nlevels_BMD+1+data$nlevels_d+1):(length(par))]

    if(data$is_informative_a == 1){
      a = runif(length(a), data$priorlb[1], data$priorub[1])
    }else{
      a = a + rnorm(length(a), sd = 0.01*abs(a))
    }

    if(data$is_informative_c == 1){
      if(data$is_increasing == 1){
        c = runif(1, data$priorlb[3] - data$L, data$priorub[3] - data$L)
      }else{
        c = runif(1, data$priorlb[3] / data$U, data$priorub[3] / data$U)
      }
    }else{
      c = c + rnorm(1, sd = 0.01*abs(c))
    }

    ## for decreasing, par[3] < 1
    if(data$is_decreasing == 1 && c > 1){
      c = 0.9999
    }

    if(data$is_informative_BMD == 1){
      bmd = runif(length(bmd), data$priorlb[2], data$priorub[2])
    }else{
      bmd = bmd + rnorm(length(bmd), sd = 0.01*abs(bmd))
    }

    d = d + rnorm(length(d), sd = 0.01*abs(d))
    s = s + rnorm(length(s), sd = 0.01*abs(s))

    svh <- build_init(a, bmd, c, d, s, data)
    if (!init_valid(svh, data)) next   # never start Stan at an invalid point

    opt <- run_opt(svh)
  }

  good <- opt_ok(opt, ndraws)
  if(!good){
    opt = c(NA, NA, NA)
  }else{
    attr(opt, "class") <- "stanfitOptim"
  }

  return(opt)

}
#' @rdname fun_optim
#' @export
fun_optimQCov = function(mod, data, stv,
                         ndraws,seed,pvec){

  # opt_ok <- function(o) {
  #   is.list(o) && !inherits(o, "try-error") &&
  #     !is.null(o$return_code) && isTRUE(o$return_code == 0)
  # }

  opt <- NA
  if(init_valid_Q(stv)){
    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=stv, hessian=TRUE),silent=T)
  }
  # (no fallback call without init: starting Stan at a random point can abort R)
  # if(class(opt) == 'try-error'){
  #   opt = c(NA, NA, NA)
  # }
  if(is.list(opt) && !inherits(opt, "try-error")){
    if(!opt_ok(opt, ndraws)){

      par = opt$par

      a = par[1:data$nlevels_a]
      bmd = par[(data$nlevels_a+1):(data$nlevels_a+data$nlevels_BMD)]
      d = par[(data$nlevels_a+data$nlevels_BMD+1):(data$nlevels_a+data$nlevels_BMD+data$nlevels_d)]

      svh = list(par1=a,par2=bmd,par3=d)

      dim(svh$par2) <- data$nlevels_BMD
      dim(svh$par1) <- data$nlevels_a
      dim(svh$par3) <- data$nlevels_d

      if(init_valid_Q(svh)){
        opt=try(rstan::optimizing(mod,data = data,
                                  seed=as.integer(seed),draws=ndraws,
                                  init=svh,hessian=TRUE),silent=T)
      }
    }
  }
  # if(class(opt) == 'try-error'){
  #   opt = c(NA, NA, NA)
  # }
  n.attempts <- 1
  while(!opt_ok(opt, ndraws) && n.attempts < 10){

    svh=stv
    par = unname(unlist(svh))

    a = par[1:data$nlevels_a]
    bmd = par[(data$nlevels_a+1):(data$nlevels_a+data$nlevels_BMD)]
    d = par[(data$nlevels_a+data$nlevels_BMD+1):(data$nlevels_a+data$nlevels_BMD+data$nlevels_d)]

    if(data$is_informative_a == 1){
      a = runif(length(a), data$priorlb[1], data$priorub[1])
    }else{
      a = a + rnorm(length(a), sd = 0.01*abs(a))
    }

    if(data$is_informative_BMD == 1){
      bmd = runif(length(bmd), data$priorlb[2], data$priorub[2])
    }else{
      bmd = bmd + rnorm(length(bmd), sd = 0.01*abs(bmd))
    }

    d = d + rnorm(length(d), sd = 0.01*abs(d))

    svh = list(par1=a,par2=bmd,par3=d)


    dim(svh$par2) <- data$nlevels_BMD
    dim(svh$par1) <- data$nlevels_a
    dim(svh$par3) <- data$nlevels_d

    n.attempts <- n.attempts + 1
    if(!init_valid_Q(svh)) next   # never start Stan at an invalid point

    opt=try(rstan::optimizing(mod,data = data,
                              seed=as.integer(seed),draws=ndraws,
                              init=svh,hessian=TRUE),silent=T)
  }

  good <- is.list(opt) && !inherits(opt, "try-error") &&
    is.matrix(opt$theta_tilde) && nrow(opt$theta_tilde) == ndraws
  if(!good){
    opt = c(NA, NA, NA)
  }else{
    attr(opt, "class") <- "stanfitOptim"
  }

  return(opt)

}
