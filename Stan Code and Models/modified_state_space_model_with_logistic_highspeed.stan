data {
  int<lower=0> n_all;
  int<lower=0> n_cd;
  int<lower=0> n_d;
  vector[n_d] ww;
  array[n_cd] int<lower=0> nd;
  array[n_cd] int<lower=0> n_count;
  array[n_d] int<lower=1, upper=n_all> row_d;
  array[n_cd] int<lower=1, upper=n_all> row_cd;
}

parameters {
  //vector[n_all] mu;
  real mu1;
  real slope1;
  vector[n_all-2] z;
  real<lower=0> s1;
  real<lower=0> s2;
  real c1;
  //real c2;
  real<lower=0> c2;
}

transformed parameters {
	//print("mu1= ",mu1 ,"| slope1= ",slope1, " | s1= ",s1, " | s2= ",s2," | c1= ",c1," | c2= ",c2);
	vector[n_all] mu;
	mu[1] = mu1;
	mu[2] = mu1 + slope1;
	for(t in 3:n_all) {
		mu[t] = 2*mu[t-1] - mu[t-2] + s1*z[t-2];
	}
}

model {
  // Priors matching Section 2.4 of Ando & Reynolds (2026)
  s1 ~ normal(0, 1.5);   // half-normal(0, 1.5^2) via <lower=0>
  s2 ~ normal(0, 1.5);   // half-normal(0, 1.5^2) via <lower=0>
  c1 ~ normal(-10, 10);
  c2 ~ normal(3, 5);

  // Prior on initial states only (avoids double-prior shrinkage across all days)
  //mu[1:2] ~ normal(3, 5);
  mu1 ~ normal(3,5);
  slope1 ~ normal(0,0.5);
  z ~ std_normal();

  // Second-order trend state equation (Eq. 1.A)
  //mu[3:n_all] ~ normal(2 * mu[2:(n_all - 1)] - mu[1:(n_all - 2)], s1);

  // Vectorized observation likelihoods (Eq. 1.B - 1.D)
  ww ~ normal(mu[row_d], s2);
  nd ~ binomial_logit(n_count, c1 + c2 * mu[row_cd]);
}

generated quantities {
  // Predicted wastewater concentration with measurement error
  vector[n_all] generated_ww_observed;
  for (k in 1:n_all) {
    generated_ww_observed[k] = normal_rng(mu[k], s2);
  }
}
