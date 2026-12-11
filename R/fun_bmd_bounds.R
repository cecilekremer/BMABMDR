
## Internal helpers: keep model-averaged BMD draws within the support of the BMD prior -----------

# Draws of the BMD (on the scaled dose axis, dose/maxDose) above the upper bound of the BMD prior
# are impossible under the posterior. They can occur with the Laplace (normal) approximation, because
# stan only declares the BMD as positive and the upper bound comes from the PERT prior. Such draws are
# set to the upper bound. With MCMC they cannot occur, so this is only a safety check there.
# The upper bound is data$priorub[2]: 1 (extended = FALSE), extended.value (extended = TRUE) or
# prior.BMD[3]/maxDose (user-specified), on the scaled axis.
# A message (and warning) is only given when the share of capped draws is at least 0.01% (as printed);
# smaller exceedances (e.g. a single draw) are capped without message, as they do not affect the
# reported BMDL/BMD/BMDU.
.cap_bmd_draws <- function(draws, data, min.pct = 0.01){
  ub <- data$priorub[2]
  if(is.null(ub) || length(ub) == 0 || !is.finite(ub)) return(list(draws = draws, msg = ''))
  # small tolerance so that draws equal to the bound up to floating-point error are not counted
  out <- !is.na(draws) & draws > ub * (1 + 1e-8)
  if(!any(out)) return(list(draws = draws, msg = ''))
  draws[out] <- ub
  pct <- round(100*mean(out), 2)
  if(pct < min.pct) return(list(draws = draws, msg = ''))
  msg <- sprintf('%.2f%% of the model-averaged BMD draws exceeded the upper bound of the BMD prior (%s) and were set to that bound; check the BMDU estimate.',
                 pct, format(signif(ub*data$maxD, 4)))
  list(draws = draws, msg = msg)
}

# add a message (with label) to the existing p.msg and issue it as a warning
.add_bmd_msg <- function(p.msg, label, msg){
  if(!nzchar(msg)) return(p.msg)
  msg <- if(nzchar(label)) paste0(label, ': ', msg) else msg
  warning(msg, call. = FALSE)
  if(nzchar(p.msg)) paste(p.msg, msg) else msg
}
