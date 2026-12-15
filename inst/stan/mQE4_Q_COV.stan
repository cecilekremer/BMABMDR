functions {
  real pert_dist_lpdf(real theta, real lb, real md, real ub, real gama) {
    real x1;
    real x2;
    real x3;
    real x4;
    real alpha;
    real beta;
    
    alpha = 1 + gama * (md - lb) / (ub - lb);
    beta = 1 + gama * (ub - md) / (ub - lb);
    
    x1 = (alpha - 1) * log(theta - lb);
    x2 = (beta - 1) * log(ub - theta);
    x3 = (alpha + beta - 1) * log(ub - lb);
    x4 = lbeta(alpha, beta);
    return x1 + x2 - x3 - x4;
  }
}
data {
  int N; // the total number of distinct dose group
  int nlevels;
  int nlevels_a;
  int nlevels_BMD;
  int nlevels_d;
  int nlevels_b;
  vector[N] n; // the sample size for each dose group
  vector[N] x; // the dose level of each dose group
  vector[N] y; // the number of adverse events for each dose group
  matrix[N, nlevels] trt_ind;
  real q; // the BMR
  matrix[4, nlevels] priormuQ;
  matrix[4, nlevels] priorlb; //lower bound
  matrix[4, nlevels] priorub; //upper bound
  matrix[2, nlevels] priorgama;
  real eps;
  cov_matrix[3] priorSigmaQ;
  real truncdQ;
}
parameters {
  array[nlevels_a] real<lower=0, upper=1> par1; // 1
  array[nlevels_BMD] real<lower=0> par2; // BMD
  array[nlevels_d] real par3; // d on a log scale
}
transformed parameters {
  array[nlevels_a] real a;
  array[nlevels_b] real b;
  array[nlevels_d] real d;
  array[nlevels_BMD] real k;
  //  real m[N];
  array[nlevels_BMD] real<lower=0> BMD;
  
  for (mn in 1 : nlevels_BMD) {
    BMD[mn] = par2[mn];
    k[mn] = log(par2[mn]);
  }
  
  for (mn in 1 : nlevels_a) {
    a[mn] = par1[mn];
  }
  
  for (mn in 1 : nlevels_d) {
    d[mn] = exp(par3[mn]);
  }
  
  if (nlevels_a == 1 && nlevels_d == 1 && nlevels_BMD == 1) {
    for (mn in 1 : nlevels_b) {
      b[mn] = (-log(1 - q))
              / (exp(k[1]) + ((exp(k[1]) * (exp(k[1]) - 1)) / exp(d[1])));
    }
  } else if (nlevels_a > 1 && nlevels_d == 1 && nlevels_BMD == 1) {
    for (mn in 1 : nlevels_b) {
      b[mn] = (-log(1 - q))
              / (exp(k[1]) + ((exp(k[1]) * (exp(k[1]) - 1)) / exp(d[1])));
    }
  } else if (nlevels_a == 1 && nlevels_d > 1 && nlevels_BMD > 1) {
    for (mn in 1 : nlevels_b) {
      b[mn] = (-log(1 - q))
              / (exp(k[mn]) + ((exp(k[mn]) * (exp(k[mn]) - 1)) / exp(d[mn])));
    }
  } else if (nlevels_a > 1 && nlevels_d > 1 && nlevels_BMD > 1) {
    for (mn in 1 : nlevels_b) {
      b[mn] = (-log(1 - q))
              / (exp(k[mn]) + ((exp(k[mn]) * (exp(k[mn]) - 1)) / exp(d[mn])));
    }
  }
}
model {
  // a prior
  for (i in 1 : nlevels_a) {
    par1[i] ~ pert_dist(priorlb[1, i], priormuQ[1, i], priorub[1, i],
                        priorgama[1, i]);
  }
  
  // BMD prior
  for (i in 1 : nlevels_BMD) {
    par2[i] ~ pert_dist(priorlb[2, i], priormuQ[2, i], priorub[2, i],
                        priorgama[2, i]);
  }
  
  // d prior
  for (i in 1 : nlevels_d) {
    target += (par3[i] > truncdQ) ? negative_infinity() : (normal_lpdf(par3[i] | priormuQ[3, i], priorSigmaQ[3, 3]) - normal_lcdf(truncdQ | priormuQ[3, i], priorSigmaQ[3, 3]));
  }
  
  if (nlevels_d > 1 && nlevels_BMD > 1 && nlevels_a == 1) {
    for (i in 1 : N) {
      for (mn in 1 : nlevels) {
        if (x[i] == 0) {
          target += (lchoose(n[i], y[i]) + y[i] * log(a[1] + eps)
                     + (n[i] - y[i]) * log(1 - a[1] + eps))
                    * trt_ind[i, mn];
        } else if (x[i] > 0) {
          target += (lchoose(n[i], y[i])
                     + y[i]
                       * log(
                             (a[1]
                              + (1 - a[1])
                                * (1
                                   - exp(
                                         -b[mn] * x[i]
                                         - ((b[mn] / exp(d[mn])) * x[i]
                                            * (x[i] - 1)))))
                             + eps)
                     + (n[i] - y[i])
                       * log(
                             1
                             - (a[1]
                                + (1 - a[1])
                                  * (1
                                     - exp(
                                           -b[mn] * x[i]
                                           - ((b[mn] / exp(d[mn])) * x[i]
                                              * (x[i] - 1)))))
                             + eps))
                    * trt_ind[i, mn];
        }
      }
    }
  } else if (nlevels_a > 1 && nlevels_d == 1 && nlevels_BMD == 1) {
    for (i in 1 : N) {
      for (mn in 1 : nlevels) {
        if (x[i] == 0) {
          target += (lchoose(n[i], y[i]) + y[i] * log(a[mn] + eps)
                     + (n[i] - y[i]) * log(1 - a[mn] + eps))
                    * trt_ind[i, mn];
        } else if (x[i] > 0) {
          target += (lchoose(n[i], y[i])
                     + y[i]
                       * log(
                             (a[mn]
                              + (1 - a[mn])
                                * (1
                                   - exp(
                                         -b[1] * x[i]
                                         - ((b[1] / exp(d[1])) * x[i]
                                            * (x[i] - 1)))))
                             + eps)
                     + (n[i] - y[i])
                       * log(
                             1
                             - (a[mn]
                                + (1 - a[mn])
                                  * (1
                                     - exp(
                                           -b[1] * x[i]
                                           - ((b[1] / exp(d[1])) * x[i]
                                              * (x[i] - 1)))))
                             + eps))
                    * trt_ind[i, mn];
        }
      }
    }
  } else if (nlevels_a > 1 && nlevels_d > 1 && nlevels_BMD > 1) {
    for (i in 1 : N) {
      for (mn in 1 : nlevels) {
        if (x[i] == 0) {
          target += (lchoose(n[i], y[i]) + y[i] * log(a[mn] + eps)
                     + (n[i] - y[i]) * log(1 - a[mn] + eps))
                    * trt_ind[i, mn];
        } else if (x[i] > 0) {
          target += (lchoose(n[i], y[i])
                     + y[i]
                       * log(
                             (a[mn]
                              + (1 - a[mn])
                                * (1
                                   - exp(
                                         -b[mn] * x[i]
                                         - ((b[mn] / exp(d[mn])) * x[i]
                                            * (x[i] - 1)))))
                             + eps)
                     + (n[i] - y[i])
                       * log(
                             1
                             - (a[mn]
                                + (1 - a[mn])
                                  * (1
                                     - exp(
                                           -b[mn] * x[i]
                                           - ((b[mn] / exp(d[mn])) * x[i]
                                              * (x[i] - 1)))))
                             + eps))
                    * trt_ind[i, mn];
        }
      }
    }
  } else if (nlevels_a == 1 && nlevels_d == 1 && nlevels_BMD == 1) {
    for (i in 1 : N) {
      for (mn in 1 : nlevels) {
        if (x[i] == 0) {
          target += (lchoose(n[i], y[i]) + y[i] * log(a[1] + eps)
                     + (n[i] - y[i]) * log(1 - a[1] + eps))
                    * trt_ind[i, mn];
        } else if (x[i] > 0) {
          target += (lchoose(n[i], y[i])
                     + y[i]
                       * log(
                             (a[1]
                              + (1 - a[1])
                                * (1
                                   - exp(
                                         -b[1] * x[i]
                                         - ((b[1] / exp(d[1])) * x[i]
                                            * (x[i] - 1)))))
                             + eps)
                     + (n[i] - y[i])
                       * log(
                             1
                             - (a[1]
                                + (1 - a[1])
                                  * (1
                                     - exp(
                                           -b[1] * x[i]
                                           - ((b[1] / exp(d[1])) * x[i]
                                              * (x[i] - 1)))))
                             + eps))
                    * trt_ind[i, mn];
        }
      }
    }
  }
}


