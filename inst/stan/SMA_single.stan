/*
   Meta-analysis of single-arm studies (e.g. proportions, prevalences, means or rates)
   Dataset needed is one-row-per-study format
*/

data {
  // num of studies
  int<lower=1> Nobs;

  // link function (1=normal, 2=binary, 3=poisson)
  int<lower=1,upper=3> link;

  // normal data, link=identity=1
  vector[Nobs] y;
  vector[Nobs] y_se;

  // binomial data, link=logit=2
  array[Nobs] int<lower=0> r;
  array[Nobs] int<lower=1> n;

  // count data, link=log=3
  array[Nobs] int<lower=0> count;
  vector[Nobs]    exposure;                  // on the log scale (offset)

  // Priors
  vector[2] theta_prior;
  real tau_prior;
  int tau_prior_dist;                        // (1=half-normal, 2=uniform, 3=half-cauchy)
  vector[2] beta_prior;

  // Fixed-effects or Random-effects model: (0: fe, 1: re)
  int<lower=0,upper=1> re;

  // non-centered parametrization: (0: NO, 1: YES)
  int<lower=0,upper=1> ncp;

  // meta-regression: (0: NO, 1: YES)
  int<lower=0,upper=1> mreg;
  int<lower=0> ncov;
  matrix[ncov,Nobs] cov;
}

parameters {
  real theta;                                // pooled log odds, mean or log rate
  array[re] vector[Nobs] u;                  // random effects
  array[re] real<lower=0> tau;               // heterogeneity stdev.
  array[mreg] vector[ncov] beta;             // meta-regression coefficients
}

transformed parameters {
  vector[Nobs] d = rep_vector(theta, Nobs);  // study-specific parameters

  if(re)    d = ncp ? theta + tau[1] * u[1] : u[1];
  if(mreg)  d += cov' * beta[1];
}

model {
  // random effects
  if(re) {
    if(ncp) u[1] ~ normal(0, 1);
    else    u[1] ~ normal(theta, tau[1]);

    if(tau_prior_dist == 1)  tau[1] ~ normal(0, tau_prior)T[0,];
    if(tau_prior_dist == 2)  tau[1] ~ uniform(0, tau_prior);
    if(tau_prior_dist == 3)  tau[1] ~ cauchy(0, tau_prior)T[0,];
  }

  // prior distributions
  theta ~ normal(theta_prior[1], theta_prior[2]);
  if(mreg)  beta[1] ~ normal(beta_prior[1], beta_prior[2]);

  // likelihood
  if(link == 1) y ~ normal(d, y_se);
  if(link == 2) r ~ binomial_logit(n, d);
  if(link == 3) count ~ poisson_log(exposure + d);
}

generated quantities {
  vector[Nobs] log_lik;                      // pointwise log-likelihood contribution
  array[re] real theta_pred;                 // prediction for the new study

  for (s in 1:Nobs) {
    if(link == 1)  log_lik[s] = normal_lpdf(y[s] | d[s], y_se[s]);
    if(link == 2)  log_lik[s] = binomial_logit_lpmf(r[s] | n[s], d[s]);
    if(link == 3)  log_lik[s] = poisson_log_lpmf(count[s] | exposure[s] + d[s]);
  }

  if(re) theta_pred[1] = normal_rng(theta, tau[1]);
}
