// Saturated model for continuous individual data with litters, used to test for
// intra-litter correlation (anycorrelationC). Responses are standardized in R.
// est_rho = 0: independent observations (rho = 0)
// est_rho = 1: exchangeable (compound symmetry) correlation rho within litters
// All densities are added with target += so that normalising constants are kept
// (needed to compare marginal likelihoods with bridge sampling).
data {
  int<lower=1> Ndose;                       // number of dose groups
  int<lower=1> L;                           // number of litters
  array[L] int<lower=1, upper=Ndose> dose;  // dose group of each litter
  array[L] int<lower=1> nl;                 // litter size
  vector[L] s1;                             // sum of (standardized) responses per litter
  vector[L] s2;                             // sum of squared (standardized) responses per litter
  real prior_mu_mean;
  real<lower=0> prior_mu_sd;
  real prior_lsigma_mean;                   // prior on log(sigma)
  real<lower=0> prior_lsigma_sd;
  real<lower=0> a_rho;                      // beta prior on rho
  real<lower=0> b_rho;
  int<lower=0, upper=1> est_rho;
}
parameters {
  vector[Ndose] mu;                         // mean per dose group
  real log_sigma;                           // log of the residual sd
  array[est_rho] real<lower=0, upper=1> rho;
}
model {
  real r = 0;
  real sig2 = exp(2 * log_sigma);

  target += normal_lpdf(mu | prior_mu_mean, prior_mu_sd);
  target += normal_lpdf(log_sigma | prior_lsigma_mean, prior_lsigma_sd);
  if (est_rho == 1) {
    r = rho[1];
    target += beta_lpdf(rho[1] | a_rho, b_rho);
  }

  // multivariate normal per litter with covariance sig2 * ((1 - r) I + r J), in closed form
  for (l in 1:L) {
    real n = nl[l];
    real m = mu[dose[l]];
    real Tsum = s1[l] - n * m;                         // sum of residuals
    real Qsum = s2[l] - 2 * m * s1[l] + n * square(m); // sum of squared residuals
    target += -0.5 * n * log(2 * pi()) - n * log_sigma
              - 0.5 * (n - 1) * log1m(r) - 0.5 * log1p((n - 1) * r)
              - 0.5 / (sig2 * (1 - r)) * (Qsum - r / (1 + (n - 1) * r) * square(Tsum));
  }
}
