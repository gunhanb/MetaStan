/*
   Pairwise meta-analysis of binomial data on the (log) relative risk or the risk
   difference scale. Dataset needed is one-row-per-arm format

   Event probabilities must be between 0 and 1. Hence, the range of the baseline mu
   depends on the treatment effect of the study, and the prior of mu is truncated to it.
*/

functions {
  // study-specific treatment effects, except of the centered parametrization
  vector study_effects(int Nst, real theta, array[] vector u, array[] real tau,
                       array[] vector beta, matrix cov) {
    vector[Nst] effect = rep_vector(theta, Nst);
    if(size(u) == 1)     effect += tau[1] * u[1];
    if(size(beta) == 1)  effect += cov' * beta[1];
    return effect;
  }

  // Limits of mu, such that the probabilities of both arms are between 0 and 1
  // (on the log scale for link = 4)
  vector mu_lower(vector effect, real w, int link) {
    int N = num_elements(effect);
    vector[N] limit = rep_vector(negative_infinity(), N);
    if(link == 5)
      for(i in 1:N) limit[i] = fmax(w * effect[i], -(1 - w) * effect[i]);
    return limit;
  }
  vector mu_upper(vector effect, real w, int link) {
    int N = num_elements(effect);
    vector[N] limit;
    for(i in 1:N)
      limit[i] = (link == 5) + fmin(w * effect[i], -(1 - w) * effect[i]);
    return limit;
  }
}

data {
  // num of observations
  int<lower=1> Nobs;

  // treatment arm indicator (0=control, 1=experimental)
  vector[Nobs] t;

  // Study number for each observation
  array[Nobs] int<lower=1> st;

  // link function (4=log, 5=identity)
  int<lower=4,upper=5> link;

  // binomial data
  array[Nobs] int<lower=0> r;
  array[Nobs] int<lower=1> n;

  // Share of the treatment effect assigned to the control arm
  // (0.5: Smith parametrization, 0: Higgins parametrization)
  real<lower=0,upper=0.5> w;

  // Priors
  vector[2] mu_prior;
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
  matrix[ncov,max(st)] cov;
}

transformed data {
  int Nst = max(st);

  // Centered parametrization: the event probabilities of both arms are the parameters, and
  // the treatment effects are derived from them. Otherwise, it is the other way round.
  int centered = re && !ncp;
  int Nmu   = centered ? 0 : Nst;
  int Nprob = centered ? Nst : 0;
}

parameters {
  // treatment effect: log relative risk or risk difference
  real<lower=(link == 5 ? -1 : negative_infinity()),
       upper=(link == 5 ?  1 : positive_infinity())> theta;
  array[re && ncp] vector[Nst] u;            // standardized random effects
  array[re] real<lower=0> tau;               // heterogeneity stdev.
  array[mreg] vector[ncov] beta;             // meta-regression coefficients

  // baseline (log) risks
  vector<lower=head(mu_lower(study_effects(Nst, theta, u, tau, beta, cov), w, link), Nmu),
         upper=head(mu_upper(study_effects(Nst, theta, u, tau, beta, cov), w, link), Nmu)>[Nmu] mu_raw;

  // log odds of the events (centered parametrization)
  vector[Nprob] logit_control;
  vector[Nprob] logit_treatment;
}

transformed parameters {
  vector[Nst] mu;                            // baseline (log) risks
  vector[Nst] effect;                        // study-specific treatment effects
  vector<lower=0,upper=1>[Nobs] p;           // event probabilities

  {
    vector[Nst] control;                     // (log) risks
    vector[Nst] treatment;
    if(centered) {
      control   = link == 4 ? log_inv_logit(logit_control)   : inv_logit(logit_control);
      treatment = link == 4 ? log_inv_logit(logit_treatment) : inv_logit(logit_treatment);
      effect    = treatment - control;
      mu        = control + w * effect;
    } else {
      effect    = study_effects(Nst, theta, u, tau, beta, cov);
      mu        = mu_raw;
      control   = mu - w * effect;
      treatment = mu + (1 - w) * effect;
    }
    for(i in 1:Nobs) {
      real d = t[i] == 0 ? control[st[i]] : treatment[st[i]];
      // limits are exact up to rounding errors
      p[i] = fmin(1, fmax(0, link == 4 ? exp(d) : d));
    }
  }
}

model {
  // random effects
  if(centered) {
    effect ~ normal(study_effects(Nst, theta, u, tau, beta, cov), tau[1]);
    // Jacobian: from log odds to (log) risks. The one from the (log) risks of
    // both arms to mu and effect is constant.
    target += log1m_inv_logit(logit_control) + log1m_inv_logit(logit_treatment);
    if(link == 5)
      target += log_inv_logit(logit_control) + log_inv_logit(logit_treatment);
  }
  if(re) {
    if(ncp) u[1] ~ normal(0, 1);

    if(tau_prior_dist == 1)  tau[1] ~ normal(0, tau_prior)T[0,];
    if(tau_prior_dist == 2)  tau[1] ~ uniform(0, tau_prior);
    if(tau_prior_dist == 3)  tau[1] ~ cauchy(0, tau_prior)T[0,];
  }

  // prior distributions
  theta ~ normal(theta_prior[1], theta_prior[2]);
  if(mreg)  beta[1] ~ normal(beta_prior[1], beta_prior[2]);

  // truncated normal prior: the limits depend on parameters, hence normalize
  mu ~ normal(mu_prior[1], mu_prior[2]);
  {
    vector[Nst] lim_low = mu_lower(effect, w, link);
    vector[Nst] lim_up = mu_upper(effect, w, link);
    for(j in 1:Nst) {
      if(link == 4)
        target += -normal_lcdf(lim_up[j] | mu_prior[1], mu_prior[2]);
      else
        target += -log_diff_exp(normal_lcdf(lim_up[j] | mu_prior[1], mu_prior[2]),
                                normal_lcdf(lim_low[j] | mu_prior[1], mu_prior[2]));
    }
  }

  // likelihood
  r ~ binomial(n, p);
}

generated quantities {
  vector[Nobs] log_lik;                      // pointwise log-likelihood contribution
  array[re] real theta_pred;                 // predicted effect for the new study

  for (s in 1:Nobs)
    log_lik[s] = binomial_lpmf(r[s] | n[s], p[s]);

  if(re) theta_pred[1] = normal_rng(theta, tau[1]);
}
