
functions {
  vector seir_age(real t, vector y, real beta, real sigma, real gamma,
                  int A, matrix C, vector N_a) {
    vector[A] S = y[1:A];
    vector[A] E = y[(A + 1):(2 * A)];
    vector[A] I = y[(2 * A + 1):(3 * A)];
    vector[A] lambda = beta * (C * (I ./ N_a));
    vector[A] dS = -S .* lambda;
    vector[A] dE =  S .* lambda - sigma * E;
    vector[A] dI =  sigma * E - gamma * I;
    vector[A] dR =  gamma * I;
    vector[A] dC =  sigma * E;
    return append_row(append_row(append_row(append_row(dS, dE), dI), dR), dC);
  }
  vector weekly_inc(array[] vector y_sol, int A, int T) {
    vector[T] inc;
    vector[A] C_prev = rep_vector(0.0, A);
    for (k in 1:T) {
      vector[A] C_now = y_sol[k][(4 * A + 1):(5 * A)];
      vector[A] d = C_now - C_prev;
      for (a in 1:A) if (d[a] < 0) d[a] = 0;
      inc[k] = sum(d);
      C_prev = C_now;
    }
    return inc;
  }
}
data {
  int<lower=1> A;
  int<lower=1> T;
  vector[A] N_a;
  array[T] int<lower=0> cases;
  array[T] real ts;
  real t0;

  matrix[A, A] C_prem;
  matrix[A, A] C_conmat;
  int<lower=2> K;
  vector[K] rho_grid;
}
parameters {
  real<lower=1.0, upper=5.0>  R0;
  real<lower=2.0, upper=10.0> latent_period;
  real<lower=3.0, upper=14.0> infectious_period;
  real<lower=0, upper=1>      rho;
  real<lower=0>               phi_inv;
  real<lower=-20, upper=-5>   log_I0_frac;

  real<lower=0, upper=1> pi;
}
transformed parameters {
  real sigma = 1.0 / latent_period;
  real gamma = 1.0 / infectious_period;
  real phi   = 1.0 / phi_inv;
  real I0_frac = exp(log_I0_frac);
  vector[A] I0 = I0_frac * N_a;
  vector[5 * A] y0 = append_row(append_row(append_row(append_row(N_a - 2 * I0, I0), I0),
                                           rep_vector(0.0, A)), rep_vector(0.0, A));

  matrix[A, A] C_use = pi * C_conmat + (1 - pi) * C_prem;
  real rho_C = rho_grid[K];
  real beta;
  for (k in 1:(K - 1)) {
    real lo = (k - 1.0) / (K - 1);
    real hi = (1.0 * k) / (K - 1);
    if (pi >= lo && pi <= hi) {
      real w = (pi - lo) * (K - 1);
      rho_C = (1 - w) * rho_grid[k] + w * rho_grid[k + 1];
    }
  }
  beta = R0 * gamma / rho_C;
}
model {
  pi ~ beta(1, 1);
  R0                ~ normal(2.5, 0.6);
  latent_period     ~ normal(5.2, 1.0);
  infectious_period ~ normal(6.5, 1.5);
  rho               ~ beta(2, 8);
  phi_inv           ~ exponential(1);
  log_I0_frac       ~ normal(-12, 1.5);
  {
    vector[T] inc = weekly_inc(ode_rk45_tol(seir_age, y0, t0, ts, 1e-5, 1e-5, 5000,
                                            beta, sigma, gamma, A, C_use, N_a), A, T);
    cases ~ neg_binomial_2(rho * inc + 1e-6, phi);
  }
}
generated quantities {
  vector[T] incidence_pred = weekly_inc(ode_rk45_tol(seir_age, y0, t0, ts, 1e-5, 1e-5, 5000,
                                        beta, sigma, gamma, A, C_use, N_a), A, T);
  array[T] int cases_rep;
  vector[T] log_lik;
  for (k in 1:T) {
    real mu = rho * incidence_pred[k] + 1e-6;
    cases_rep[k] = neg_binomial_2_rng(mu, phi);
    log_lik[k] = neg_binomial_2_lpmf(cases[k] | mu, phi);
  }
}

