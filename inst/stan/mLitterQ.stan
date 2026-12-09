// Saturated model for quantal litter data, used to test for intra-litter
// correlation (anycorrelationQ).
// est_rho = 0: binomial (no correlation)
// est_rho = 1: beta-binomial with intra-litter correlation rho
// All densities are added with target += so that normalising constants are kept
// (needed to compare marginal likelihoods with bridge sampling).
data {
  int<lower=1> Ndose;                       // number of dose groups
  int<lower=1> L;                           // number of litters
  array[L] int<lower=1, upper=Ndose> dose;  // dose group of each litter
  array[L] int<lower=0> n;                  // litter size
  array[L] int<lower=0> y;                  // number of affected per litter
  real<lower=0> a_p;                        // beta prior on the probability per dose group
  real<lower=0> b_p;
  real<lower=0> a_rho;                      // beta prior on rho
  real<lower=0> b_rho;
  int<lower=0, upper=1> est_rho;
}
parameters {
  vector<lower=0, upper=1>[Ndose] p;        // probability of response per dose group
  array[est_rho] real<lower=0, upper=1> rho;
}
model {
  target += beta_lpdf(p | a_p, b_p);

  if (est_rho == 1) {
    real phi = 1 / rho[1] - 1;              // alpha + beta of the beta-binomial
    target += beta_lpdf(rho[1] | a_rho, b_rho);
    for (l in 1:L) {
      target += beta_binomial_lpmf(y[l] | n[l], p[dose[l]] * phi, (1 - p[dose[l]]) * phi);
    }
  } else {
    target += binomial_lpmf(y | n, p[dose]);
  }
}
