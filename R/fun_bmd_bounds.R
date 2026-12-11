
## Internal helpers: keep model-averaged BMD draws within the support of the BMD prior -----------

# Draws of the BMD (on the scaled dose axis, dose/maxDose) above the upper bound of the BMD prior
# are impossible under the posterior. They can occur with the Laplace (normal) approximation, because
# stan only declares the BMD as positive and the upper bound comes from the PERT prior. Such draws are
# set to the upper bound. With MCMC they cannot occur, so this is only a safety check there.
# The upper bound is data$priorub[2]: 1 (extended = FALSE), extended.value (extended = TRUE) or
# prior.BMD[3]/maxDose (user-specified), on the scaled axis.
.cap_bmd_draws <- function(draws, data){
  ub <- data$priorub[2]
  if(is.null(ub) || length(ub) == 0 || !is.finite(ub)) return(list(draws = draws, msg = ''))
  out <- !is.na(draws) & draws > ub
  if(!any(out)) return(list(draws = draws, msg = ''))
  msg <- sprintf('%.2f%% of the model-averaged BMD draws exceeded the upper bound of the BMD prior (%s) and were set to that bound; check the BMDU estimate.',
                 100*mean(out), format(signif(ub*data$maxD, 4)))
  draws[out] <- ub
  list(draws = draws, msg = msg)
}

# add a message (with label) to the existing p.msg and issue it as a warning
.add_bmd_msg <- function(p.msg, label, msg){
  if(!nzchar(msg)) return(p.msg)
  msg <- if(nzchar(label)) paste0(label, ': ', msg) else msg
  warning(msg, call. = FALSE)
  if(nzchar(p.msg)) paste(p.msg, msg) else msg
}
