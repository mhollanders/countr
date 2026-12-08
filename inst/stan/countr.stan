functions {
  #include coefficients.stanfunctions
  #include random.stanfunctions
  #include geometric_poisson.stanfunctions
  #include partial.stanfunctions
  #include util.stanfunctions
}
data {
  // dimensions, sites, times, and detection history
  int<lower=1> N, I, K, IK, J, S;
  array[I] vector[2] XY;
  array[K] real<lower=0> seasons;
  vector<lower=0>[IK - I] tau;
  vector<lower=0, upper=1>[N] Delta;
  array[N, S] int<lower=0> y;
  array[IK, S] int<lower=0> Q;

  // site, season, and survey indices
  int<lower=1, upper=J> J2;
  array[J2] real<lower=0> surveys;
  array[I] int<lower=1, upper=K> K_i;
  array[K] int<lower=1> J_k, J2_k;
  array[IK] int<lower=1, upper=J> J_ik;
  array[IK] int<lower=1, upper=I> i_k;
  array[IK] int<lower=1, upper=K> k_i;
  array[J2] int<lower=1, upper=J> j2;
  array[N] int<lower=1, upper=J> j_ik;

  // region indices
  int<lower=1> R;
  array[R] int<lower=1, upper=I> I_r;
  array[I] int<lower=1, upper=R> region;
  array[K] int<lower=1, upper=R> R_k;
  array[J2] int<lower=1, upper=R> R_kj;
  array[sum(R_k)] int<lower=1, upper=R> r_k;
  array[sum(R_kj)] int<lower=1, upper=R> r_kj;
  
  // continuous preds for site occ. and site and survey det.
  array[3] int<lower=0> P, P_aug, P_r;
  array[3, max(P_r)] int<lower=0, upper=max(P)> P_r_idx;
  matrix[IK, P[1]] X1;
  matrix[IK, P[2]] X2;
  matrix[N, P[3]] X3;
  
  // categorical preds for site occ. and site and survey det.
  array[3] int<lower=0> P_cat, P_cat_r, C_max, C_sum;
  array[3, max(P_cat)] int<lower=0, upper=max(C_max)> C;
  array[3, max(P_cat_r)] int<lower=0, upper=max(P_cat)> P_cat_r_idx;
  array[IK, P_cat[1]] int<lower=1> X_cat1;
  array[IK, P_cat[2]] int<lower=1> X_cat2;
  array[N, P_cat[3]] int<lower=1> X_cat3;
  
  // ordinal preds for site occ. and site and survey det.
  array[3] int<lower=0> P_ord, P_ord_r, O_max, O_sum;
  array[3, max(P_ord)] int<lower=0, upper=max(O_max)> O;
  array[3, max(P_ord_r)] int<lower=0, upper=max(P_ord)> P_ord_r_idx;
  array[IK, P_ord[1]] int<lower=1> X_ord1;
  array[IK, P_ord[2]] int<lower=1> X_ord2;
  array[N, P_ord[3]] int<lower=1> X_ord3;

  // averaged augmented designs and their pseudo-inverses
  matrix[I, P_aug[1]] X1_mean;
  matrix[I, P_aug[2]] X2_mean;
  matrix[J2, P_aug[3]] X3_mean;
  matrix[P_aug[1], I] X1_plus;
  matrix[P_aug[2], I] X2_plus;
  matrix[P_aug[3], J2] X3_plus;

  // exposures
  int<lower=0> P_exp, I2, E, I_spat;
  array[P_exp] int<lower=0, upper=I2> I2_p;
  array[sum(I2_p)] int<lower=0, upper=I2> i2_p;
  array[P_exp] int<lower=0, upper=E> E_p;
  array[E] int<lower=1, upper=P_exp> p_e;
  array[E, 2] int<lower=1, upper=J> e_f_l;
  array[E] int<lower=1, upper=I2> I2_e;
  array[sum(I2_e)] int<lower=1, upper=I2> i2_e;
  array[I_spat] int<lower=0, upper=I2> I_e;
  array[sum(I_e)] int<lower=1, upper=I2> i_e;
  array[P_exp] int<lower=0> L_p;
  vector<lower=0>[sum(L_p)] ell_p;
  array[J, E] int<lower=0> ell_idx;
  matrix<lower=0>[I, I2] dist;
  matrix<lower=0>[I2, E] X_exp;
  array[P_exp] int<lower=0, upper=1> E_delay, E_spatial;
  
  // random effects
  array[5] int<lower=0, upper=1> random;
  array[6] int<lower=0, upper=3> kernel;
  real<lower=0> period;
  
  // indicators
  int<lower=0, upper=3> OD; // overdispersion (Poisson, OLRE, negbin, geopois)
  int<lower=0, upper=2> PPC;  // ppc indicator (none, y, Q)
  int<lower=0, upper=1> dirichlet, // var. decomp. (logi-norm or Dirichlet)
                        dyn, // dynamic occupancy
                        A_r, // region-level intercepts
                        J_r, // region-level survey effects
                        OD_r, // region-level overdispersion
                        nc;  // non-centering indicator
  array[2] int<lower=0, upper=1> K_r; // region-level season effects
  int<lower=0, upper=I> grainsize; // grainsize for threading
  int<lower=0> D; // Monte Carlo draws for LOO
  
  // prior hyperparameters
  vector<lower=0>[2] psi_bar_beta, // mean occupancy (probability scale)
                     q_bar_gamma, // mean transitions (rate scale)
                     mu_bar_gamma, // mean detetection (rate scale)
                     psi_R2_beta, // occupancy R2
                     mu_R2_beta, // detection R2
                     psi_theta_gamma, // occupancy variance partition scale
                     mu_theta_gamma, // detection variance partition scale
                     psi_iota_ell_inv_gamma, // occupancy site GP length scale
                     psi_nu_ell_inv_gamma, // occupancy season GP length scale
                     iota_ell_inv_gamma, // site GP length scale
                     nu_ell_inv_gamma, // season GP length scale
                     kappa_ell_inv_gamma, // survey GP length scale
                     kappa_ell_periodic_inv_gamma, // periodic GP length scale
                     kappa_phi_dirichlet, // survey GP variance partitions
                     epsilon_ell_inv_gamma;  // OLRE GP length scale
  real<lower=0> sigma_bar_lambda, sigma_W_exponential, alpha_O_LKJ, 
    psi_beta_s_O_LKJ, psi_beta_r_O_LKJ, beta_s_O_LKJ, beta_r_O_LKJ, 
    gamma_s_O_LKJ, gamma_r_O_LKJ, psi_iota_O_LKJ, psi_nu_O_LKJ, iota_O_LKJ, 
    nu_O_LKJ, kappa_O_LKJ, epsilon_O_LKJ;
  
  // exposures hyperparameters
  vector<lower=0>[2] delta_normal, // coefficients
                     tau_temp_gamma, // temporal exponential decay mean lifetime
                     omega_gamma,  // temporal gamma decay shape
                     ell_star_gamma,  // temporal gamma decay mode
                     tau_spat_gamma; // spatial exponential decay mean lifetime
  real<lower=0> delta_tau_exponential, tau_temp_tau_exponential,
    omega_tau_exponential, ell_star_tau_exponential, tau_spat_tau_exponential;
}
transformed data {
  int MS = S > 1, periodic = kernel[5] > 0 && period > 0, OLRE = OD == 1, 
      NB = OD == 2, GP = OD == 3, 
      MC = (D > 0) && (random[1] || random[3]), Km1 = K - 1, 
      ImR = I - R, J2m1 = J2 - 1, J2mK = J2 - K, J_max = max(J_k), Rm1 = R - 1, 
      Sm1 = S - 1, L_sum = sum(L_p), n_delay = sum(E_delay), 
      n_spatial = sum(E_spatial);
  real log_D = log(D), lambda_scale = sqrt(log(0.5 * (1 + sqrt(5))));
  vector[N] log_Delta = log(Delta);
  array[K] int J2_km1 = J2_k;
  for (k in 1:K) {
    J2_km1[k] -= 1;
  }
  array[3] int P_sum, P_rsum;
  for (d in 1:3) {
    P_sum[d] = P[d] + P_cat[d] + P_ord[d];
    P_rsum[d] = P_r[d] + P_cat_r[d] + P_ord_r[d];
  }
  array[R] int I_rm1 = I_r;
  for (r in 1:R) {
    I_rm1[r] -= 1;
  }
  int I_max = max(I_rm1), R_km1_sum = sum(R_k) - K, R_kjm1_sum = sum(R_kj) - J2;
  
  // site and region
  array[I] int sites = linspaced_int_array(I, 1, I);
  array[R] int regions = linspaced_int_array(R, 1, R);
  
  // variance partitions
  int psi_V = MS + (1 + MS) * (A_r + P_sum[1] + P_rsum[1] + 
        sum(random[:2]) + K_r[1]), 
      mu_V = MS + (1 + MS) * (A_r + sum(P_sum[2:3]) + sum(P_rsum[2:3]) + 
        sum(random[3:]) + J_r + K_r[2] + OLRE);
  
  // categorical levels
  array[3] int C_rsum;
  for (d in 1:3) {
    C_rsum[d] = sum(C[d, P_cat_r_idx[d, :P_cat_r[d]]]);
  }
  
  // orthonormal scales
  real k_scale = K > 1 ? sqrt(K * inv(Km1)) : 0.,
       r_scale = R > 1 ? sqrt(R * inv(Rm1)) : 0.,
       s_scale = MS ? sqrt(S * inv(Sm1)) : 0., 
       ks_scale = k_scale * s_scale,
       rs_scale = r_scale * s_scale,
       j_scale = sqrt(J2 * inv(J2m1));
  vector[K] j_scale_k = sqrt(to_vector(J2_k) .* inv(to_vector(J2_km1)));
  vector[J2m1] j_scales = helmert_scales(J2);
  vector[Sm1] s_scales = helmert_scales(S);
  vector[Km1] k_scales = helmert_scales(K);
  vector[Rm1] r_scales = helmert_scales(R);
}
parameters {
  // intercepts by species and region
  real<lower=0, upper=1> psi_bar;
  vector<lower=0>[dyn * 2] q_bar;
  real<lower=0> mu_bar;
  cholesky_factor_corr[MS * 2] alpha_O_L;
  array[MS * 2] sum_to_zero_vector[S] alpha_s_z;
  array[A_r * 2] sum_to_zero_vector[R] alpha_r_z;
  array[MS * A_r * 2] sum_to_zero_matrix[R, S] alpha_rs_z;
  
  // factor loadings and variance partitions
  vector[dyn * 3] lambda_bar_z;
  array[MS * dyn * 3] sum_to_zero_vector[S] lambda_s_z;
  array[MS] simplex[2] lambda_phi;
  
  // total variances, partition sparsity, and unconstrained variance partitions
  vector<lower=0, upper=1>[psi_V > 0] psi_R2;
  vector<lower=0>[psi_V > 1] psi_theta;
  array[psi_V > 1] sum_to_zero_vector[psi_V > 1 ? psi_V : 1] psi_phi_z;
  vector<lower=0, upper=1>[mu_V > 0] mu_R2;
  vector<lower=0>[mu_V > 1] mu_theta;
  array[mu_V > 1] sum_to_zero_vector[mu_V > 1 ? mu_V : 1] mu_phi_z;
  
  // correlation matrices
  array[MS && P_sum[1]] corr_matrix[S] psi_beta_s_O;
  array[P_rsum[1] > 0] corr_matrix[R] psi_beta_r_O;
  array[MS && P_sum[2]] corr_matrix[S] beta_s_O;
  array[P_rsum[2] > 0] corr_matrix[R] beta_r_O;
  array[MS && P_sum[3]] corr_matrix[S] gamma_s_O;
  array[P_rsum[3] > 0] corr_matrix[R] gamma_r_O;
  array[MS && random[1]] corr_matrix[S] psi_iota_O;
  array[MS && random[2]] corr_matrix[S] psi_nu_O;
  array[MS && random[3]] corr_matrix[S] iota_O;
  array[MS && random[4]] corr_matrix[S] nu_O;
  array[MS && random[5]] corr_matrix[S] kappa_O;
  array[MS && OLRE] corr_matrix[S] epsilon_O;
  
  // coefficients for continuous predictors
  vector[P[1]] psi_beta_bar_z;
  matrix[Sm1, P[1]] psi_beta_s_u;
  matrix[Rm1, P_r[1]] psi_beta_r_u;
  matrix[P_r[1] * Rm1, Sm1] psi_beta_rs_u;
  vector[P[2]] beta_bar_z;
  matrix[Sm1, P[2]] beta_s_u;
  matrix[Rm1, P_r[2]] beta_r_u;
  matrix[P_r[2] * Rm1, Sm1] beta_rs_u;
  vector[P[3]] gamma_bar_z;
  matrix[Sm1, P[3]] gamma_s_u;
  matrix[Rm1, P_r[3]] gamma_r_u;
  matrix[P_r[3] * Rm1, Sm1] gamma_rs_u;
  
  // unconstrained coefficients for categorical predictors
  vector[C_sum[1] - P_cat[1]] psi_beta_cat_bar_u;
  matrix[C_sum[1] - P_cat[1], Sm1] psi_beta_cat_s_u;
  matrix[C_rsum[1] - P_cat_r[1], Rm1] psi_beta_cat_r_u;
  matrix[(C_rsum[1] - P_cat_r[1]) * Rm1, Sm1] psi_beta_cat_rs_u;
  vector[C_sum[2] - P_cat[2]] beta_cat_bar_u;
  matrix[C_sum[2] - P_cat[2], Sm1] beta_cat_s_u;
  matrix[C_rsum[2] - P_cat_r[2], Rm1] beta_cat_r_u;
  matrix[(C_rsum[2] - P_cat_r[2]) * Rm1, Sm1] beta_cat_rs_u;
  vector[C_sum[3] - P_cat[3]] gamma_cat_bar_u;
  matrix[C_sum[3] - P_cat[3], Sm1] gamma_cat_s_u;
  matrix[C_rsum[3] - P_cat_r[3], Rm1] gamma_cat_r_u;
  matrix[(C_rsum[3] - P_cat_r[3]) * Rm1, Sm1] gamma_cat_rs_u;
  
  // coefficients for ordinal predictors
  vector[P_ord[1]] psi_beta_ord_bar_z;
  matrix[Sm1, P_ord[1]] psi_beta_ord_s_u;
  matrix[Rm1, P_ord_r[1]] psi_beta_ord_r_u;
  matrix[P_ord_r[1] * Rm1, Sm1] psi_beta_ord_rs_u;
  vector[O_sum[1] - 2 * P_ord[1]] psi_beta_ord_c_u;
  vector[P_ord[2]] beta_ord_bar_z;
  matrix[Sm1, P_ord[2]] beta_ord_s_u;
  matrix[Rm1, P_ord_r[2]] beta_ord_r_u;
  matrix[P_ord_r[2] * Rm1, Sm1] beta_ord_rs_u;
  vector[O_sum[2] - 2 * P_ord[2]] beta_ord_c_u;
  vector[P_ord[3]] gamma_ord_bar_z;
  matrix[Sm1, P_ord[3]] gamma_ord_s_u;
  matrix[Rm1, P_ord_r[3]] gamma_ord_r_u;
  matrix[P_ord_r[3] * Rm1, Sm1] gamma_ord_rs_u;
  vector[O_sum[3] - 2 * P_ord[3]] gamma_ord_c_u;
  
  // exposure predictors (distributed lag with gamma decay)
  vector[P_exp] delta_bar;
  vector<lower=0>[MS * P_exp] delta_tau;
  array[MS * P_exp] sum_to_zero_vector[S] delta_z;
  vector<lower=0>[P_exp - n_delay] tau_temp_bar;
  vector<lower=0>[MS * (P_exp - n_delay)] tau_temp_tau;
  array[MS * (P_exp - n_delay)] sum_to_zero_vector[S] tau_temp_z;
  vector<lower=0>[n_delay] omega_bar, ell_star_bar;
  vector<lower=0>[MS * n_delay] omega_tau, ell_star_tau;
  array[MS * n_delay] sum_to_zero_vector[S] omega_z, ell_star_z;
  vector<lower=0>[n_spatial] tau_spat_bar;
  vector<lower=0>[MS * n_spatial] tau_spat_tau;
  array[MS * n_spatial] sum_to_zero_vector[S] tau_spat_z;

  // site effects on occupancy
  vector[random[1] * ImR] psi_iota_bar_u;
  matrix[random[1] * ImR, MS * Sm1] psi_iota_s_u;
  array[MS * random[1]] simplex[S] psi_iota_s_phi;
  vector<lower=0>[(kernel[1] > 0)] psi_iota_ell;

  // season effects on occupancy
  vector[random[2] * Km1] psi_nu_bar_u;
  matrix[random[2] * Km1, Sm1] psi_nu_s_u;
  array[MS * random[2]] simplex[S] psi_nu_s_phi;
  vector[K_r[1] * R_km1_sum] psi_nu_r_u;
  matrix[K_r[1] * R_km1_sum, Sm1] psi_nu_rs_u;
  array[MS * K_r[1]] simplex[S] psi_nu_r_phi;
  vector<lower=0>[(kernel[2] > 0)] psi_nu_ell;

  // site effects on detection
  vector[random[3] * ImR] iota_bar_u;
  matrix[random[3] * ImR, MS * Sm1] iota_s_u;
  array[MS * random[3]] simplex[S] iota_s_phi;
  vector<lower=0>[(kernel[3] > 0)] iota_ell;

  // season effects on detection
  vector[random[4] * Km1] nu_bar_u;
  matrix[random[4] * Km1, Sm1] nu_s_u;
  array[MS * random[4]] simplex[S] nu_s_phi;
  vector[K_r[2] * R_km1_sum] nu_r_u;
  matrix[K_r[2] * R_km1_sum, Sm1] nu_rs_u;
  array[MS * K_r[2]] simplex[S] nu_r_phi;
  vector<lower=0>[(kernel[4] > 0)] nu_ell;
  
  // survey effects
  vector[random[5] * (random[4] && !periodic ? J2mK : J2m1)] kappa_bar_u;
  matrix[random[5] * (random[4] && !periodic ? J2mK : J2m1), Sm1] kappa_s_u;
  vector[J_r * R_kjm1_sum] kappa_r_u;
  matrix[J_r * R_kjm1_sum, Sm1] kappa_rs_u;
  array[MS * random[5]] simplex[S] kappa_s_phi;
  array[J_r] simplex[S] kappa_r_phi;
  vector<lower=0>[(kernel[5] > 0) + periodic] kappa_ell;
  array[periodic] simplex[2] kappa_phi;
  
  // negative binomial or geometric Poisson overdispersion or OLRE residuals
  vector<lower=0>[NB || GP] sigma_bar;
  vector<lower=0>[(NB || GP) * (MS || OD_r)] sigma_W;
  array[(NB || GP) * (MS && OD_r)] simplex[3] sigma_phi;
  array[(NB || GP) * MS] sum_to_zero_vector[S] sigma_s_z;
  array[(NB || GP) * OD_r] sum_to_zero_vector[R] sigma_r_z;
  array[(NB || GP) * MS * OD_r] sum_to_zero_matrix[R, S] sigma_rs_z;
  vector[OLRE * (N - IK)] epsilon_bar_u;
  matrix[OLRE * (N - IK), Sm1] epsilon_s_u;
  array[MS * OLRE] simplex[S] epsilon_phi;
  vector<lower=0>[kernel[6] > 0] epsilon_ell;
}
transformed parameters {
  // occupancy log odds variance partitions
  vector[psi_V > 0] psi_W, psi_pseudovar;
  vector[psi_V] psi_phi, psi_tau;
  if (psi_V) {
    psi_W[1] = psi_R2[1] / (1 - psi_R2[1]);
    psi_pseudovar[1] = 1 / (psi_bar * (1 - psi_bar));
    if (psi_V > 1) {
      psi_phi = dirichlet ? sum_to_zero_simplex_jacobian(psi_phi_z[1])
        : softmax(nc ? psi_theta[1] * psi_phi_z[1] : psi_phi_z[1]);
      psi_tau = sqrt(psi_W[1] * psi_pseudovar[1] * psi_phi);
    } else {
      psi_phi[1] = 1;
      psi_tau[1] = sqrt(psi_W[1] * psi_pseudovar[1]);
    }
  }
  
  // log detection variance partitions
  vector[mu_V > 0] mu_W, mu_pseudovar;
  vector[mu_V] mu_phi, mu_tau;
  if (mu_V) {
    mu_W[1] = mu_R2[1] / (1 - mu_R2[1]);
    mu_pseudovar[1] = inv(mu_bar);
    if (NB) {
      mu_pseudovar[1] += square(sigma_bar[1]);
    }
    if (GP) {
      mu_pseudovar[1] *= 1. + square(sigma_bar[1]);
    }
    if (mu_V > 1) {
      mu_phi = dirichlet ? sum_to_zero_simplex_jacobian(mu_phi_z[1])
        : softmax(nc ? mu_theta[1] * mu_phi_z[1] : mu_phi_z[1]);
      mu_tau = sqrt(mu_W[1] * mu_pseudovar[1] * mu_phi);
    } else {
      mu_phi[1] = 1;
      mu_tau[1] = sqrt(mu_W[1] * mu_pseudovar[1]);
    }
  }
  
  // intercepts
  vector[dyn ? 4 : 2] alpha_bar;
  alpha_bar[1] = logit(psi_bar);
  if (dyn) {
    alpha_bar[2:3] = log(q_bar);
  }
  alpha_bar[dyn ? 4 : 2] = log(mu_bar);
  matrix[2, MS * S] alpha_s;
  matrix[R, A_r * 2] alpha_r;
  array[MS * A_r * 2] matrix[R, S] alpha_rs;
  array[2] matrix[A_r ? R : 1, S] alpha = rep_array(
    rep_matrix(0, A_r ? R : 1, S), 2);
  if (dyn) {
    alpha[2] += alpha_bar[4];
  } else {
    for (d in 1:2) {
      alpha[d] += alpha_bar[d];
    }
  }
  
  // factor loadings (ensure positivity and Var(lambda) = 1)
  vector[dyn * 3] lambda_bar;
  vector[dyn * MS * 2] lambda_t;
  matrix[dyn * 3, S] lambda;
  if (dyn) {
    if (MS) {
      lambda_t = sqrt(lambda_phi[1]) * lambda_scale;
      vector[3] log_lambda_bar = lambda_bar_z;
      if (nc) {
        log_lambda_bar *= lambda_t[1];
      }
      matrix[3, S] log_lambda_s = to_matrix(lambda_s_z)';
      if (nc) {
        log_lambda_s *= lambda_t[2];
      }
      lambda_bar = exp(log_lambda_bar);
      lambda = exp(rep_matrix(log_lambda_bar, S) + log_lambda_s);
    } else {
      lambda_bar = exp(nc ? lambda_scale * lambda_bar_z : lambda_bar_z);
      lambda[:, 1] = lambda_bar;
    }
  }
  
  // continuous predictor coefficients
  vector[P[1]] psi_beta_bar;
  matrix[P[1], MS * S] psi_beta_s;
  matrix[R, P_r[1]] psi_beta_r;
  array[MS * P_r[1]] matrix[R, S] psi_beta_rs;
  array[P_r[1] ? R : 1] matrix[P[1], S] psi_beta;
  vector[P[2]] beta_bar;
  matrix[P[2], MS * S] beta_s;
  matrix[R, P_r[2]] beta_r;
  array[MS * P_r[2]] matrix[R, S] beta_rs;
  array[P_r[2] ? R : 1] matrix[P[2], S] beta;
  vector[P[3]] gamma_bar;
  matrix[P[3], MS * S] gamma_s;
  matrix[R, P_r[3]] gamma_r;
  array[MS * P_r[3]] matrix[R, S] gamma_rs;
  array[P_r[3] ? R : 1] matrix[P[3], S] gamma;
  
  // categorical predictor coefficients
  matrix[C_max[1], P_cat[1]] psi_beta_cat_bar;
  array[MS * P_cat[1]] matrix[C_max[1], S] psi_beta_cat_s;
  array[P_cat_r[1]] matrix[C_max[1], R] psi_beta_cat_r;
  array[P_cat_r[1], C_max[1]] matrix[R, S] psi_beta_cat_rs;
  array[P_cat_r[1] ? R : 1, P_cat[1]] matrix[C_max[1], S] psi_beta_cat;
  matrix[C_max[2], P_cat[2]] beta_cat_bar;
  array[MS * P_cat[2]] matrix[C_max[2], S] beta_cat_s;
  array[P_cat_r[2]] matrix[C_max[2], R] beta_cat_r;
  array[P_cat_r[2], C_max[2]] matrix[R, S] beta_cat_rs;
  array[P_cat_r[2] ? R : 1, P_cat[2]] matrix[C_max[2], S] beta_cat;
  matrix[C_max[3], P_cat[3]] gamma_cat_bar;
  array[MS * P_cat[3]] matrix[C_max[3], S] gamma_cat_s;
  array[P_cat_r[3]] matrix[C_max[3], R] gamma_cat_r;
  array[P_cat_r[3], C_max[3]] matrix[R, S] gamma_cat_rs;
  array[P_cat_r[3] ? R : 1, P_cat[3]] matrix[C_max[3], S] gamma_cat;
  
  // ordinal predictor coefficients
  vector[P_ord[1]] psi_beta_ord_bar;
  matrix[P_ord[1], MS * S] psi_beta_ord_s;
  matrix[R, P_ord_r[1]] psi_beta_ord_r;
  array[MS * P_ord_r[1]] matrix[R, S] psi_beta_ord_rs;
  array[P_ord_r[1] ? R : 1] matrix[P_ord[1], S] psi_beta_ord;
  matrix[P_ord[1] ? O_max[1] - 1 : 0, P_ord[1]] psi_beta_ord_cs;
  array[P_ord_r[1] ? R : 1, P_ord[1]] matrix[O_max[1], S] psi_beta_ord_realised;
  vector[P_ord[2]] beta_ord_bar;
  matrix[P_ord[2], MS * S] beta_ord_s;
  matrix[R, P_ord_r[2]] beta_ord_r;
  array[MS * P_ord_r[2]] matrix[R, S] beta_ord_rs;
  array[P_ord_r[2] ? R : 1] matrix[P_ord[2], S] beta_ord;
  matrix[P_ord[2] ? O_max[2] - 1 : 0, P_ord[2]] beta_ord_cs;
  array[P_ord_r[2] ? R : 1, P_ord[2]] matrix[O_max[2], S] beta_ord_realised;
  vector[P_ord[3]] gamma_ord_bar;
  matrix[P_ord[3], MS * S] gamma_ord_s;
  matrix[R, P_ord_r[3]] gamma_ord_r;
  array[MS * P_ord_r[3]] matrix[R, S] gamma_ord_rs;
  array[P_ord_r[3] ? R : 1] matrix[P_ord[3], S] gamma_ord;
  matrix[P_ord[3] ? O_max[3] - 1 : 0, P_ord[3]] gamma_ord_cs;
  array[P_ord_r[3] ? R : 1, P_ord[3]] matrix[O_max[3], S] gamma_ord_realised;
  
  // distributed lag gamma decay parameters
  matrix[S, P_exp] delta = rep_matrix(0, S, P_exp), 
    tau_temp = rep_matrix(0, S, P_exp), 
    omega = rep_matrix(0, S, P_exp), 
    ell_star = rep_matrix(0, S, P_exp), 
    tau_spat = rep_matrix(0, S, P_exp);
  
  // site effect scales
  vector[random[1]] psi_iota_bar_t;
  vector[MS * random[1] * S] psi_iota_s_t;
  vector[random[3]] iota_bar_t;
  vector[MS * random[3] * S] iota_s_t;
  
  // season effects
  vector[random[2] * K] psi_nu_bar;
  matrix[random[2] * K, MS * S] psi_nu_s;
  matrix[K_r[1] * R, K] psi_nu_r = rep_matrix(0, K_r[1] * R, K);
  array[K_r[1] * R] matrix[K, MS * S] psi_nu_rs;
  array[random[2] * (K_r[1] ? R : 1)] matrix[K, S] psi_nu;
  vector[random[4] * K] nu_bar;
  matrix[random[4] * K, MS * S] nu_s;
  matrix[K_r[2] * R, K] nu_r = rep_matrix(0, K_r[2] * R, K);
  array[K_r[2] * R] matrix[K, MS * S] nu_rs;
  array[random[4] * (K_r[2] ? R : 1)] matrix[K, S] nu;
  
  // survey effects
  vector[random[5] * J2] kappa_bar;
  matrix[random[5] * J2, MS * S] kappa_s;
  matrix[J_r * R, J2] kappa_r = rep_matrix(0, J_r * R, J2);
  array[J_r * J2] matrix[R, MS * S] kappa_rs = rep_array(
    rep_matrix(0, R, MS * S), J_r * J2);
  array[random[5] * (J_r ? R : 1)] matrix[J, S] kappa = rep_array(rep_matrix(
    0, J, S), random[5] * (J_r ? R : 1));
  
  // overdispersion
  matrix[OD_r ? R : 1, (NB || GP) * S] sigma;
  matrix[OD_r ? R : 1, NB * S] phi;
  matrix[OD_r ? R : 1, GP * S] theta;
  vector[OLRE * MS * N] epsilon_bar;
  matrix[OLRE * N, MS * S] epsilon_s;
  matrix[OLRE * N, S] epsilon;
  
  profile("transformed_parameters") {
    // intercepts
    int idx = 1;
    if (MS) {
      alpha_s = alpha_O_L * to_matrix(alpha_s_z)';
      if (nc) {
        alpha_s = diag_pre_multiply([psi_tau[idx], mu_tau[idx]], alpha_s);
      }
      for (d in 1:2) {
        alpha[d] += rep_matrix(alpha_s[d], A_r ? R : 1);
      }
      idx += 1;
    }
    if (A_r) {
      alpha_r = to_matrix(alpha_r_z);
      if (nc) {
        alpha_r = diag_post_multiply(alpha_r, [psi_tau[idx], mu_tau[idx]]);
      }
      idx += 1;
      if (MS) {
        for (d in 1:2) {
          alpha_rs[d] = alpha_rs_z[d];
          if (nc) {
            alpha_rs[d] *= d == 1 ? psi_tau[idx] : mu_tau[idx];
          }
          alpha[d] += rep_matrix(alpha_r[:, d], S) + alpha_rs[d];
        }
        idx += 1;
      } else {
        for (d in 1:2) {
          alpha[d, :, 1] += alpha_r[:, d];
        }
      }
    }
    int psi_idx = idx, mu_idx = idx;

    // occupancy predictors species and region correlations
    matrix[(P_sum[1] > 0) * Sm1, Sm1] psi_beta_s_O_L;
    if (P_sum[1] && MS) {
      psi_beta_s_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        psi_beta_s_O[1], s_scales), 1e-9));
    }
    matrix[(P_rsum[1] > 0) * Rm1, Rm1] psi_beta_r_O_L;
    if (P_rsum[1]) {
      psi_beta_r_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        psi_beta_r_O[1], r_scales), 1e-9));
    }
    
    // occupancy continuous coefficients
    if (P[1]) {
      int n = (P[1] + P_r[1]) * (1 + MS);
      tuple(vector[P[1]], matrix[P[1], MS * S], matrix[R, P_r[1]], 
        array[MS * P_r[1]] matrix[R, S], array[P_r[1] ? R : 1] matrix[P[1], S]) 
        coef = coef_cont(P_r_idx[1, :P_r[1]], nc, segment(psi_tau, psi_idx, n), 
          psi_beta_r_O_L, psi_beta_bar_z, 
          s_scale * psi_beta_s_O_L * psi_beta_s_u, r_scale * psi_beta_r_u, 
          rs_scale * psi_beta_rs_u * psi_beta_s_O_L');
      psi_beta_bar = coef.1;
      if (MS) {
        psi_beta_s = coef.2;
      }
      if (P_r[1]) {
        psi_beta_r = coef.3;
        if (MS) {
          psi_beta_rs = coef.4;
        }
      }
      psi_beta = coef.5;
      psi_idx += n;
    }
    
    // occupancy categorical coefficients
    if (P_cat[1]) {
      int P_c = P_cat[1], P_c_r = P_cat_r[1], n = (P_c + P_c_r) * (1 + MS),
          C_m = max(C[1, :P_c]);
      tuple(matrix[C_m, P_c], array[P_c] matrix[C_m, MS * S], 
        array[P_c_r] matrix[C_m, R], array[P_c_r, C_m] matrix[R, S],
        array[P_c_r ? R : 1, P_c] matrix[C_m, S]) coef = coef_cat(C[1, :P_c], 
          P_cat_r_idx[1, :P_c_r], nc, segment(psi_tau, psi_idx, n), 
          psi_beta_r_O_L, psi_beta_cat_bar_u, 
          s_scale * psi_beta_cat_s_u * psi_beta_s_O_L', 
          r_scale * psi_beta_cat_r_u, 
          rs_scale * psi_beta_cat_rs_u * psi_beta_s_O_L');
      psi_beta_cat_bar = coef.1;
      if (MS) {
        psi_beta_cat_s = coef.2;
      }
      if (P_c_r) {
        psi_beta_cat_r = coef.3;
        if (MS) {
          psi_beta_cat_rs = coef.4;
        }
      }
      psi_beta_cat = coef.5;
      psi_idx += n;
    }
    
    // occupancy ordinal coefficients
    if (P_ord[1]) {
      int P_o = P_ord[1], P_o_r = P_ord_r[1], n = (P_o + P_o_r) * (1 + MS),
        O_m = max(O[1, :P_o]);
      tuple(vector[P_o], matrix[P_o, MS * S], matrix[R, P_o_r], 
        array[MS * P_o_r] matrix[R, S], array[P_o_r ? R : 1] matrix[P_o, S]) 
          coef = coef_cont(P_ord_r_idx[1, :P_o_r], nc,
            segment(psi_tau, psi_idx, n), psi_beta_r_O_L, psi_beta_ord_bar_z, 
            s_scale * psi_beta_s_O_L * psi_beta_ord_s_u, 
            r_scale * psi_beta_ord_r_u, 
            rs_scale * psi_beta_ord_rs_u * psi_beta_s_O_L');
      psi_beta_ord_bar = coef.1;
      if (MS) {
        psi_beta_ord_s = coef.2;
      }
      if (P_o_r) {
        psi_beta_ord_r = coef.3;
        if (MS) {
          psi_beta_ord_rs = coef.4;
        }
      }
      psi_beta_ord = coef.5;
      tuple(matrix[O_m, P_o], array[P_o_r ? R : 1, P_o] matrix[O_m + 1, S]) 
        simp = simp_ord_jacobian(O[1, :P_o], psi_beta_ord_c_u, psi_beta_ord);
      psi_beta_ord_cs = simp.1;
      psi_beta_ord_realised = simp.2;
      psi_idx += n;
    }

    // detection site predictors species and region correlations
    matrix[(P_sum[2] > 0) * Sm1, Sm1] beta_s_O_L;
    if (P_sum[2] && MS) {
      beta_s_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        beta_s_O[1], s_scales), 1e-9));
    }
    matrix[(P_rsum[2] > 0) * Rm1, Rm1] beta_r_O_L;
    if (P_rsum[2]) {
      beta_r_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        beta_r_O[1], r_scales), 1e-9));
    }
    
    // detection continuous coefficients (site-level)
    if (P[2]) {
      int n = (P[2] + P_r[2]) * (1 + MS);
      tuple(vector[P[2]], matrix[P[2], MS * S], matrix[R, P_r[2]], 
        array[P_r[2] * MS] matrix[R, S], array[P_r[2] ? R : 1] matrix[P[2], S]) 
          coef = coef_cont(P_r_idx[2, :P_r[2]], nc, segment(mu_tau, mu_idx, n), 
            beta_r_O_L, beta_bar_z, s_scale * beta_s_O_L * beta_s_u, 
            r_scale * beta_r_u, rs_scale * beta_rs_u * beta_s_O_L');
      beta_bar = coef.1;
      if (MS) {
        beta_s = coef.2;
      }
      if (P_r[2]) {
        beta_r = coef.3;
        if (MS) {
          beta_rs = coef.4;
        }
      }
      beta = coef.5;
      mu_idx += n;
    }
    
    // detection categorical coefficients (site-level)
    if (P_cat[2]) {
      int P_c = P_cat[2], P_c_r = P_cat_r[2], n = (P_c + P_c_r) * (1 + MS),
        C_m = max(C[2, :P_c]);
      tuple(matrix[C_m, P_c], array[P_c] matrix[C_m, MS * S], 
        array[P_c_r] matrix[C_m, R], array[P_c_r, C_m] matrix[R, S], 
        array[P_c_r ? R : 1, P_c] matrix[C_m, S]) coef = coef_cat(C[2, :P_c], 
          P_cat_r_idx[2, :P_c_r], nc, segment(mu_tau, mu_idx, n), beta_r_O_L, 
          beta_cat_bar_u, s_scale * beta_cat_s_u * beta_s_O_L', 
          r_scale * beta_cat_r_u, rs_scale * beta_cat_rs_u * beta_s_O_L');
      beta_cat_bar = coef.1;
      if (MS) {
        beta_cat_s = coef.2;
      }
      if (P_c_r) {
        beta_cat_r = coef.3;
        if (MS) {
          beta_cat_rs = coef.4;
        }
      }
      beta_cat = coef.5;
      mu_idx += n;
    }
    
    // detection ordinal coefficients (site-level)
    if (P_ord[2]) {
      int P_o = P_ord[2], P_o_r = P_ord_r[2], n = (P_o + P_o_r) * (1 + MS),
        O_m = max(O[2, :P_o]);
      tuple(vector[P_o], matrix[P_o, MS * S], matrix[R, P_o_r], 
        array[MS * P_o_r] matrix[R, S], array[P_o_r ? R : 1] matrix[P_o, S]) 
          coef = coef_cont(P_ord_r_idx[2, :P_o_r], nc, 
            segment(mu_tau, mu_idx, n), beta_r_O_L, beta_ord_bar_z, 
            s_scale * beta_s_O_L * beta_ord_s_u, r_scale * beta_ord_r_u, 
            rs_scale * beta_ord_rs_u * beta_s_O_L');
      beta_ord_bar = coef.1;
      if (MS) {
        beta_ord_s = coef.2;
      }
      if (P_o_r) {
        beta_ord_r = coef.3;
        if (MS) {
          beta_ord_rs = coef.4;
        }
      }
      beta_ord = coef.5;
      tuple(matrix[O_m, P_o], array[P_o_r ? R : 1, P_o] matrix[O_m + 1, S]) 
        simp = simp_ord_jacobian(O[2, :P_o], beta_ord_c_u, beta_ord);
      beta_ord_cs = simp.1;
      beta_ord_realised = simp.2;
      mu_idx += n;
    }

    // detection surveys predictors species and region correlations
    matrix[(P_sum[3] > 0) * Sm1, Sm1] gamma_s_O_L;
    if (P_sum[3] && MS) {
      gamma_s_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        gamma_s_O[1], s_scales), 1e-9));
    }
    matrix[(P_rsum[3] > 0) * Rm1, Rm1] gamma_r_O_L;
    if (P_rsum[3]) {
      gamma_r_O_L = cholesky_decompose(add_diag(quad_form_helmert_schur(
        gamma_r_O[1], r_scales), 1e-9));
    }
    
    // detection continuous coefficients (site-by-survey level)
    if (P[3]) {
      int n = (P[3] + P_r[3]) * (1 + MS);      
      tuple(vector[P[3]], matrix[P[3], MS * S], matrix[R, P_r[3]], 
        array[P_r[3] * MS] matrix[R, S], array[P_r[3] ? R : 1] matrix[P[3], S]) 
          coef = coef_cont(P_r_idx[3, :P_r[3]], nc, segment(mu_tau, mu_idx, n), 
            gamma_r_O_L, gamma_bar_z, s_scale * gamma_s_O_L * gamma_s_u, 
            r_scale * gamma_r_u, rs_scale * gamma_rs_u * gamma_s_O_L');
      gamma_bar = coef.1;
      if (MS) {
        gamma_s = coef.2;
      }
      if (P_r[3]) {
        gamma_r = coef.3;
        if (MS) {
          gamma_rs = coef.4;
        }
      }
      gamma = coef.5;
      mu_idx += n;
    }
    
    // detection categorical coefficients (site-by-survey level)
    if (P_cat[3]) {
      int P_c = P_cat[3], P_c_r = P_cat_r[3], n = (P_c + P_c_r) * (1 + MS),
        C_m = max(C[3, :P_c]);
      tuple(matrix[C_m, P_c], array[P_c] matrix[C_m, MS * S],
        array[P_c_r] matrix[C_m, R], array[P_c_r, C_m] matrix[R, S], 
        array[P_c_r ? R : 1, P_c] matrix[C_m, S]) coef = coef_cat(C[3, :P_c], 
          P_cat_r_idx[3, :P_c_r], nc, segment(mu_tau, mu_idx, n), gamma_r_O_L, 
          gamma_cat_bar_u, s_scale * gamma_cat_s_u * gamma_s_O_L', 
          r_scale * gamma_cat_r_u, rs_scale * gamma_cat_rs_u * gamma_s_O_L');
      gamma_cat_bar = coef.1;
      if (MS) {
        gamma_cat_s = coef.2;
      }
      if (P_c_r) {
        gamma_cat_r = coef.3;
        if (MS) {
          gamma_cat_rs = coef.4;
        }
      }
      gamma_cat = coef.5;
      mu_idx += n;
    }
    
    // detection ordinal coefficients (site-by-survey level)
    if (P_ord[3]) {
      int P_o = P_ord[3], P_o_r = P_ord_r[3], n = (P_o + P_o_r) * (1 + MS),
        O_m = max(O[3, :P_o]);
      tuple(vector[P_o], matrix[P_o, MS * S], matrix[R, P_o_r], 
        array[MS * P_o_r] matrix[R, S], array[P_o_r ? R : 1] matrix[P_o, S]) 
          coef = coef_cont(P_ord_r_idx[3, :P_o_r], nc, 
            segment(mu_tau, mu_idx, n), gamma_r_O_L, gamma_ord_bar_z, 
            s_scale * gamma_ord_s_u * gamma_s_O_L', r_scale * gamma_ord_r_u, 
            rs_scale * gamma_ord_rs_u *  gamma_s_O_L');
      gamma_ord_bar = coef.1;
      if (MS) {
        gamma_ord_s = coef.2;
      }
      if (P_o_r) {
        gamma_ord_r = coef.3;
        if (MS) {
          gamma_ord_rs = coef.4;
        }
      }
      gamma_ord = coef.5;
      tuple(matrix[O_m, P_o], array[P_o_r ? R : 1, P_o] matrix[O_m + 1, S]) 
        simp = simp_ord_jacobian(O[3, :P_o], gamma_ord_c_u, gamma_ord);
      gamma_ord_cs = simp.1;
      gamma_ord_realised = simp.2;
      mu_idx += n;
    }
    
    // distributed lag coefficients
    if (P_exp) {
      matrix[S, P_exp - n_delay] tau_temp_;
      matrix[S, n_delay] omega_, ell_star_;
      matrix[S, n_spatial] tau_spat_;
      if (MS) {
        matrix[S, P_exp] delta_s = to_matrix(delta_z);
        if (nc) {
          delta_s = diag_post_multiply(delta_s, delta_tau);
        }
        delta = rep_matrix(delta_bar', S) + delta_s;
        if (P_exp - n_delay) {
          matrix[S, P_exp - n_delay] tau_temp_s = to_matrix(tau_temp_z);
          if (nc) {
            tau_temp_s = diag_post_multiply(tau_temp_s, tau_temp_tau);
          }
          tau_temp_ = rep_matrix(tau_temp_bar', S) .* bisoftplus(tau_temp_s);
        } 
        if (n_delay) {
          matrix[S, n_delay] omega_s = to_matrix(omega_z), 
            ell_star_s = to_matrix(ell_star_z);
          if (nc) {
            omega_s = diag_post_multiply(omega_s, omega_tau);
            ell_star_s = diag_post_multiply(ell_star_s, ell_star_tau);
          }
          omega_ = rep_matrix(omega_bar', S) .* bisoftplus(omega_s);
          ell_star_ = rep_matrix(ell_star_bar', S) .* bisoftplus(ell_star_s);
        }
        if (n_spatial) {
          matrix[S, n_spatial] tau_spat_s = to_matrix(tau_spat_z);
          if (nc) {
            tau_spat_s = diag_post_multiply(tau_spat_s, tau_spat_tau);
          }
          tau_spat_ = rep_matrix(tau_spat_bar', S) .* bisoftplus(tau_spat_s);
        }
      } else {
        delta[1] = delta_bar';
        if (P_exp - n_delay) {
          tau_temp_[1] = tau_temp_bar';
        } 
        if (n_delay) {
          omega_[1] = omega_bar';
          ell_star_[1] = ell_star_bar';
        }
        if (n_spatial) {
          tau_spat_[1] = tau_spat_bar';
        }
      }
      int exponential_idx = 0, gamma_idx = 0, spatial_idx = 0;
      for (p in 1:P_exp) {
        if (E_delay[p]) {
          gamma_idx += 1;
          omega[:, p] = omega_[:, gamma_idx];
          ell_star[:, p] = ell_star_[:, gamma_idx];
          tau_temp[:, p] = (ell_star[:, p] + 1) .* square(omega[:, p]);
        } else {
          exponential_idx += 1;
          tau_temp[:, p] = tau_temp_[:, exponential_idx];
        }
        if (E_spatial[p]) {
          spatial_idx += 1;
          tau_spat[:, p] = tau_spat_[:, spatial_idx];
        }
      }
    }
    
    // random site effect scales
    if (random[1]) {
      psi_iota_bar_t[1] = psi_tau[psi_idx];
      if (MS) {
        psi_iota_s_t = sqrt(psi_iota_s_phi[1]);
        if (nc) {
          psi_iota_s_t *= psi_tau[psi_idx + 1];
        }
      }
      psi_idx += 1 + MS;
    }
    if (random[3]) {
      iota_bar_t[1] = mu_tau[mu_idx];
      if (MS) {
        iota_s_t = sqrt(iota_s_phi[1]);
        if (nc) {
          iota_s_t *= mu_tau[mu_idx + 1];
        }
      }
      mu_idx += 1 + MS;
    }

    // random season effects on occupancy
    if (random[2]) {
      int n = (1 + K_r[1]) * (1 + MS);
      matrix[(kernel[2] > 0) * Km1, Km1] psi_nu_L;
      if (kernel[2]) {
        psi_nu_L = season_kernels(seasons, kernel[2], k_scales, psi_nu_ell[1]);
      }
      matrix[MS * Sm1, Sm1] psi_nu_O_U;
      if (MS) {
        psi_nu_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          psi_nu_O[1], s_scales), 1e-9))';
      } 
      tuple(vector[K], matrix[K, MS * S], matrix[K_r[1] * R, K],
            array[K_r[1] * R] matrix[K, MS * S], 
            array[K_r[1] ? R : 1] matrix[K, S]) 
        effects = season_effects(R_k, r_k, nc, segment(psi_tau, psi_idx, n), 
          psi_nu_L, k_scale * psi_nu_bar_u, psi_nu_s_phi, 
          ks_scale * psi_nu_s_u * psi_nu_O_U, psi_nu_r_u, psi_nu_r_phi, 
          s_scale * psi_nu_rs_u * psi_nu_O_U);
      psi_nu_bar = effects.1;
      if (MS) {
        psi_nu_s = effects.2;
      }
      if (K_r[1]) {
        psi_nu_r = effects.3;
        if (MS) {
          psi_nu_rs = effects.4;
        }
      }
      psi_nu = effects.5;
    }
    
    // random season effects on detection
    if (random[4]) {
      int n = (1 + K_r[2]) * (1 + MS);
      matrix[(kernel[4] > 0) * Km1, Km1] nu_L;
      if (kernel[4]) {
        nu_L = season_kernels(seasons, kernel[4], k_scales, nu_ell[1]);
      }
      matrix[MS * Sm1, Sm1] nu_O_U;
      if (MS) {
        nu_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          nu_O[1], s_scales), 1e-9))';
      }
      tuple(vector[K], matrix[K, MS * S], matrix[K_r[2] * R, K], 
        array[K_r[2] * R] matrix[K, MS * S], 
        array[K_r[2] ? R : 1] matrix[K, S]) effects = season_effects(R_k, r_k, 
          nc, segment(mu_tau, mu_idx, n), nu_L, k_scale * nu_bar_u, nu_s_phi, 
          ks_scale * nu_s_u * nu_O_U, nu_r_u, nu_r_phi, 
          s_scale * nu_rs_u * nu_O_U);
      nu_bar = effects.1;
      if (MS) {
        nu_s = effects.2;
      }
      if (K_r[2]) {
        nu_r = effects.3;
        if (MS) {
          nu_rs = effects.4;
        }
      }
      nu = effects.5;
      mu_idx += n;
    }
    
    // survey effects
    if (random[5]) {

      // scales and covariance
      real kappa_bar_t = nc ? mu_tau[mu_idx] : 1.;
      vector[MS * S] kappa_s_t;
      matrix[Sm1, Sm1] kappa_O_U;
      matrix[random[4] && !periodic ? J2mK : J2m1, Sm1] kappa_s_U;
      if (MS) {
        kappa_s_t = s_scale * sqrt(kappa_s_phi[1]);
        if (nc) {
          kappa_s_t *= mu_tau[mu_idx + 1];
        }
        kappa_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          kappa_O[1], s_scales), 1e-9))';
        kappa_s_U = kappa_s_u * kappa_O_U;
      }
      mu_idx += 1 + MS;
      vector[1 + periodic] kappa_v = periodic ? sqrt(kappa_phi[1]) 
        : ones_vector(1);
      
      // construct global covariance matrix
      matrix[kernel[5] ? J2 : 0, J2] kappa_K;
      if (random[4]) {
        if (kernel[5]) {
          kappa_K = rep_matrix(0, J2, J2);
        }
        int j_idx = 0;
        for (k in 1:K) {
          int J2_kk = J2_k[k];
          if (J2_kk) {
            array[J2_kk] int j = linspaced_int_array(
              J2_kk, j_idx + 1, j_idx + J2_kk);
            if (kernel[5]) {
              kappa_K[j, j] = survey_kernels(
                surveys[j], kernel[5], kappa_v[1], kappa_ell[1]);
            }
          }
          j_idx += J2_kk;
        }
      } else {
        kappa_K = survey_kernels(surveys, kernel[5], kappa_v[1], kappa_ell[1]); 
      }
      if (periodic) {
        kappa_K += gp_periodic_cov(surveys, kappa_v[2], kappa_ell[2], period);
      }

      // zero-sum within season if non-periodic with season effects
      if (random[4] && !periodic) {
        int j_idx = 0, u_idx = 0;
        for (k in 1:K) {
          int J2_kk = J2_k[k], J2_kkm1 = J2_km1[k];
          if (J2_kkm1) {
            array[J2_kk] int j = linspaced_int_array(
              J2_kk, j_idx + 1, j_idx + J2_kk);
            array[J2_kkm1] int u = linspaced_int_array(
              J2_kkm1, u_idx + 1, u_idx + J2_kkm1);
            matrix[kernel[5] ? J2_kkm1 : 0, J2_kkm1] kappa_L;
            if (kernel[5]) {
              kappa_L = cholesky_decompose(add_diag(
                quad_form_helmert_schur(kappa_K[j, j], j_scales[:J2_kkm1]),
                1e-9));
            }
            kappa_bar[j] = j_scale_k[k] * kappa_bar_t * sum_to_zero_constrain(
              kernel[5] ? kappa_L * kappa_bar_u[u] : kappa_bar_u[u]);
            if (MS) {
              kappa_s[j] = diag_post_multiply(sum_to_zero_constrain(
                kernel[5] ? kappa_L * kappa_s_U[u] : kappa_s_U[u]), 
                j_scale_k[k] * kappa_s_t);
            }
          }
          j_idx += J2_kk;
          u_idx += J2_kkm1;
        }
      } else {
        matrix[kernel[5] ? J2m1 : 0, J2m1] kappa_L;
        if (kernel[5]) {
          kappa_L = cholesky_decompose(add_diag(
            quad_form_helmert_schur(kappa_K, j_scales), 1e-9));
        }
        kappa_bar = j_scale * kappa_bar_t * sum_to_zero_constrain(
          kernel[5] ? kappa_L * kappa_bar_u : kappa_bar_u);
        if (MS) {
          kappa_s = diag_post_multiply(sum_to_zero_constrain(
            kernel[5] ? kappa_L * kappa_s_U : kappa_s_U), j_scale * kappa_s_t);
        }
      }

      // build kappa
      if (MS) {
        kappa[:, j2] = rep_array(
          rep_matrix(kappa_bar, S) + kappa_s, J_r ? R : 1);   
      } else {
         kappa[:, j2, 1] = rep_array(kappa_bar, J_r ? R : 1);
      }

      // increment zero-sum region offsets
      if (J_r) {
        vector[R_kjm1_sum] kappa_r_u_t = kappa_r_u;
        if (nc) {
          kappa_r_u_t *= mu_tau[mu_idx];
        }
        vector[MS * S] kappa_rs_t;
        matrix[R_kjm1_sum, Sm1] kappa_rs_U;
        if (MS) {
          kappa_rs_t = sqrt(kappa_r_phi[1]);
          if (nc) {
            kappa_rs_t *= mu_tau[mu_idx + 1];
          }
          kappa_rs_U = s_scale * kappa_rs_u * kappa_O_U;
        }
        mu_idx += 1 + MS;
        int r_idx = 0, u_idx = 0;
        for (j in 1:J2) {
          int R_kjj = R_kj[j], R_kjm1 = R_kjj - 1, jj = j2[j];
          if (R_kjm1) {
            real rr_scale = sqrt(R_kjj * inv(R_kjm1));
            array[R_kjj] int r = r_kj[r_idx + 1:r_idx + R_kjj];
            array[R_kjm1] int u = linspaced_int_array(
              R_kjm1, u_idx + 1, u_idx + R_kjm1);
            kappa_r[r, j] = rr_scale * sum_to_zero_constrain(kappa_r_u_t[u]);
            if (MS) {
              kappa_rs[j, r] = diag_post_multiply(sum_to_zero_constrain(
                kappa_rs_U[u]), rr_scale * kappa_rs_t);
            }
            for (rr in r) {
              kappa[rr, j2[j]] += kappa_r[rr, j];
              if (MS) {
                kappa[rr, j2[j]] += kappa_rs[j, rr];
              }
            }
          }
          r_idx += R_kjj;
          u_idx += R_kjm1;
        }
      }
    }

    // overdispersion
    if (NB || GP) {
      if (MS || OD_r) {
        vector[nc * (MS && OD_r ? 3 : 1)] sigma_tau;
        if (MS && OD_r) {
          if (nc) {
            sigma_tau = sqrt(sigma_W[1] * sigma_phi[1]);
          }
          sigma = sigma_bar[1] * 
            (bisoftplus((nc ? sigma_tau[1] : 1.) * sigma_r_z[1]) * 
              bisoftplus((nc ? sigma_tau[2] : 1.) * sigma_s_z[1])') .*
            bisoftplus((nc ? sigma_tau[3] : 1.) * sigma_rs_z[1]);
        } else {
          if (nc) {
            sigma_tau[1] = sqrt(sigma_W[1]);
          }
          if (MS) {
            sigma[1] = sigma_bar[1] * bisoftplus(
              (nc ? sigma_tau[1] : 1.) * sigma_s_z[1])'; 
          } else {
            sigma[:, 1] = sigma_bar[1] * bisoftplus(
              (nc ? sigma_tau[1] : 1.) * sigma_r_z[1]);
          }
        }
        matrix[OD_r ? R : 1, S] sigma_sq = square(sigma);
        if (NB) {
          // sigma = 1 / sqrt(phi)
          phi = inv(sigma_sq);  
        } else {
          // sigma = sqrt(2 * theta / (1 - theta))
          theta = sigma_sq ./ (2 + sigma_sq);  
        }
      } else {
        sigma[1, 1] = sigma_bar[1];
        real sigma_bar_sq = square(sigma_bar[1]);
        if (NB) {
          phi[1, 1] = inv(sigma_bar_sq);
        } else {
          theta[1, 1] = sigma_bar_sq / (2 + sigma_bar_sq);
        }
      }
    }
    if (OLRE) {
      vector[MS * S] epsilon_s_t;
      matrix[MS * Sm1, Sm1] epsilon_O_U;
      if (MS) {
        epsilon_s_t = sqrt(epsilon_phi[1]);
        if (nc) {
          epsilon_s_t *= mu_tau[mu_idx + 1];
        }
        epsilon_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          epsilon_O[1], s_scales), 1e-9))';
      }
      tuple(vector[N], matrix[N, MS * S], matrix[N, S]) effects = 
        observation_effects(J_ik, j_ik, surveys, kernel[6], j_scales,
          nc ? mu_tau[mu_idx] * epsilon_bar_u : epsilon_bar_u, epsilon_s_t,
          s_scale * epsilon_s_u * epsilon_O_U, epsilon_ell);
      if (MS) {
        epsilon_bar = effects.1;
        epsilon_s = effects.2;
      }
      epsilon = effects.3;
    }
  }
  
  // priors
  real lprior = beta_lpdf(psi_bar | psi_bar_beta[1], psi_bar_beta[2]) + 
    gamma_lpdf(mu_bar | mu_bar_gamma[1], mu_bar_gamma[2]);
  if (dyn) {
    lprior += gamma_lpdf(q_bar | q_bar_gamma[1], q_bar_gamma[2]);
  }
  if (psi_V) {
    lprior += beta_lpdf(psi_R2[1] | psi_R2_beta[1], psi_R2_beta[2]);
    if (psi_V > 1) {
      lprior += gamma_lpdf(psi_theta[1] | psi_theta_gamma[1], 
        psi_theta_gamma[2]);
    }
  }
  if (mu_V) {
    lprior += beta_lpdf(mu_R2[1] | mu_R2_beta[1], mu_R2_beta[2]);
    if (mu_V > 1) {
      lprior += gamma_lpdf(mu_theta[1] | mu_theta_gamma[1], mu_theta_gamma[2]);
    }
  }
  if (P_exp) {
    lprior += normal_lpdf(delta_bar | delta_normal[1], delta_normal[2]) +
      gamma_lpdf(tau_temp_bar | tau_temp_gamma[1], tau_temp_gamma[2]) +
      gamma_lpdf(omega_bar | omega_gamma[1], omega_gamma[2]) +
      gamma_lpdf(ell_star_bar | ell_star_gamma[1], ell_star_gamma[2]) +
      gamma_lpdf(tau_spat_bar | tau_spat_gamma[1], tau_spat_gamma[2]);
    if (MS) {
      lprior += exponential_lpdf(delta_tau | delta_tau_exponential) +
        exponential_lpdf(tau_temp_tau | tau_temp_tau_exponential) +
        exponential_lpdf(omega_tau | omega_tau_exponential) +
        exponential_lpdf(ell_star_tau | ell_star_tau_exponential) +
        exponential_lpdf(tau_spat_tau | tau_spat_tau_exponential);
    }
  }
  if (kernel[1]) {
    lprior += inv_gamma_lpdf(psi_iota_ell | psi_iota_ell_inv_gamma[1],
      psi_iota_ell_inv_gamma[2]);
  }
  if (kernel[2]) {
    lprior += inv_gamma_lpdf(psi_nu_ell | psi_nu_ell_inv_gamma[1],
      psi_nu_ell_inv_gamma[2]);
  }
  if (kernel[3]) {
    lprior += inv_gamma_lpdf(iota_ell | iota_ell_inv_gamma[1], 
      iota_ell_inv_gamma[2]);
  }
  if (kernel[4]) {
    lprior += inv_gamma_lpdf(nu_ell | nu_ell_inv_gamma[1], nu_ell_inv_gamma[2]);
  }
  if (kernel[5]) {
    lprior += inv_gamma_lpdf(kappa_ell[1] | kappa_ell_inv_gamma[1], 
      kappa_ell_inv_gamma[2]);
    if (periodic) {
      lprior += inv_gamma_lpdf(kappa_ell[2] | 
        kappa_ell_periodic_inv_gamma[1], kappa_ell_periodic_inv_gamma[2]) +
        dirichlet_lpdf(kappa_phi | kappa_phi_dirichlet);
    }
  }
  if (MS) {
    lprior += lkj_corr_cholesky_lpdf(alpha_O_L | alpha_O_LKJ);
    if (P_sum[1]) {
      lprior += lkj_corr_lpdf(psi_beta_s_O[1] | psi_beta_s_O_LKJ);
    }
    if (P_sum[2]) {
      lprior += lkj_corr_lpdf(beta_s_O[1] | beta_s_O_LKJ);
    }
    if (P_sum[3]) {
      lprior += lkj_corr_lpdf(gamma_s_O[1] | gamma_s_O_LKJ);
    }
    if (random[1]) {
      lprior += lkj_corr_lpdf(psi_iota_O[1] | psi_iota_O_LKJ);
    }
    if (random[2]) {
      lprior += lkj_corr_lpdf(psi_nu_O[1] | psi_nu_O_LKJ);
    }
    if (random[3]) {
      lprior += lkj_corr_lpdf(iota_O[1] | iota_O_LKJ);
    }
    if (random[4]) {
      lprior += lkj_corr_lpdf(nu_O[1] | nu_O_LKJ);
    }
    if (random[5]) {
      lprior += lkj_corr_lpdf(kappa_O[1] | kappa_O_LKJ);
    }
    if (OLRE) {
      lprior += lkj_corr_lpdf(epsilon_O[1] | epsilon_O_LKJ);
    }
  }
  if (P_rsum[1]) {
    lprior += lkj_corr_lpdf(psi_beta_r_O[1] | psi_beta_r_O_LKJ);
  }
  if (P_rsum[2]) {
    lprior += lkj_corr_lpdf(beta_r_O[1] | beta_r_O_LKJ);
  }
  if (P_rsum[3]) {
    lprior += lkj_corr_lpdf(gamma_r_O[1] | gamma_r_O_LKJ);
  }
  if (NB || GP) {
    lprior += NB ? exponential_lpdf(sigma_bar[1] | sigma_bar_lambda) 
      : rayleigh_lpdf(sigma_bar[1] | inv_sqrt(sigma_bar_lambda));
    if (MS || OD_r) {
      lprior += exponential_lpdf(sigma_W[1] | sigma_W_exponential);
    }
  } else if (kernel[6]) {
    lprior += inv_gamma_lpdf(epsilon_ell[1] | epsilon_ell_inv_gamma[1],
      epsilon_ell_inv_gamma[2]);
  }
}
model {
  profile("priors") {
    target += lprior;
    if (nc) {
      if (dyn) {
        target += std_normal_lupdf(lambda_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(to_matrix(lambda_s_z)));
        }
      }
      if (psi_V > 1) {
        target += dirichlet ? 
          dirichlet_lupdf(psi_phi | rep_vector(inv(psi_theta[1]), psi_V))
          : std_normal_lupdf(psi_phi_z[1]);
      }
      if (mu_V > 1) {
        target += dirichlet ? 
          dirichlet_lupdf(mu_phi | rep_vector(inv(mu_theta[1]), mu_V))
          : std_normal_lupdf(mu_phi_z[1]);
      }
      if (MS) {
        target += std_normal_lupdf(to_vector(to_matrix(alpha_s_z)));
      }
      if (A_r) {
        target += std_normal_lupdf(to_vector(to_matrix(alpha_r_z)));
        if (MS) {
          for (d in 1:2) {
            target += std_normal_lupdf(to_vector(alpha_rs_z[d]));
          }
        }
      }
      if (P[1]) {
        target += std_normal_lupdf(psi_beta_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(psi_beta_s_u));
        }
        if (P_r[1]) {
          target += std_normal_lupdf(to_vector(psi_beta_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(psi_beta_rs_u));
          }
        }
      }
      if (P_cat[1]) {
        target += std_normal_lupdf(psi_beta_cat_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(psi_beta_cat_s_u));
        }
        if (P_cat_r[1]) {
          target += std_normal_lupdf(to_vector(psi_beta_cat_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(psi_beta_cat_rs_u));
          }
        }
      }
      if (P_ord[1]) {
        target += std_normal_lupdf(psi_beta_ord_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(psi_beta_ord_s_u));
        }
        if (P_ord_r[1]) {
          target += std_normal_lupdf(to_vector(psi_beta_ord_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(psi_beta_ord_rs_u));
          }
        }
      }
      if (P[2]) {
        target += std_normal_lupdf(beta_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(beta_s_u));
        }
        if (P_r[2]) {
          target += std_normal_lupdf(to_vector(beta_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(beta_rs_u));
          }
        }
      }
      if (P_cat[2]) {
        target += std_normal_lupdf(beta_cat_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(beta_cat_s_u));
        }
        if (P_cat_r[2]) {
          target += std_normal_lupdf(to_vector(beta_cat_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(beta_cat_rs_u));
          }
        }
      }
      if (P_ord[2]) {
        target += std_normal_lupdf(beta_ord_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(beta_ord_s_u));
        }
        if (P_ord_r[2]) {
          target += std_normal_lupdf(to_vector(beta_ord_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(beta_ord_rs_u));
          }
        }
      }
      if (P[3]) {
        target += std_normal_lupdf(gamma_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(gamma_s_u));
        }
        if (P_r[3]) {
          target += std_normal_lupdf(to_vector(gamma_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(gamma_rs_u));
          }
        }
      }
      if (P_cat[3]) {
        target += std_normal_lupdf(gamma_cat_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(gamma_cat_s_u));
        }
        if (P_cat_r[3]) {
          target += std_normal_lupdf(to_vector(gamma_cat_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(gamma_cat_rs_u));
          }
        }
      }
      if (P_ord[3]) {
        target += std_normal_lupdf(gamma_ord_bar_z);
        if (MS) {
          target += std_normal_lupdf(to_vector(gamma_ord_s_u));
        }
        if (P_ord_r[3]) {
          target += std_normal_lupdf(to_vector(gamma_ord_r_u));
          if (MS) {
            target += std_normal_lupdf(to_vector(gamma_ord_rs_u));
          }
        }
      }
      if (P_exp && MS) {
        target += std_normal_lupdf(to_vector(to_matrix(delta_z))) +
          std_normal_lupdf(to_vector(to_matrix(tau_temp_z))) +
          std_normal_lupdf(to_vector(to_matrix(omega_z))) +
          std_normal_lupdf(to_vector(to_matrix(ell_star_z))) +
          std_normal_lupdf(to_vector(to_matrix(tau_spat_z)));
      }
      if (random[1]) {
        target += std_normal_lupdf(psi_iota_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(psi_iota_s_u));
        }
      }
      if (random[2]) {
        target += std_normal_lupdf(psi_nu_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(psi_nu_s_u));
        }
        if (K_r[1]) {
          target += std_normal_lupdf(psi_nu_r_u);
          if (MS) {
            target += std_normal_lupdf(to_vector(psi_nu_rs_u));
          }
        }
      }
      if (random[3]) {
        target += std_normal_lupdf(iota_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(iota_s_u));
        }
      }
      if (random[4]) {
        target += std_normal_lupdf(nu_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(nu_s_u));
        }
        if (K_r[2]) {
          target += std_normal_lupdf(nu_r_u);
          if (MS) {
            target += std_normal_lupdf(to_vector(nu_rs_u));
          }
        }
      }
      if (random[5]) {
        target += std_normal_lupdf(kappa_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(kappa_s_u));
        }
        if (J_r) {
          target += std_normal_lupdf(kappa_r_u);
          if (MS) {
            target += std_normal_lupdf(to_vector(kappa_rs_u));
          }
        }
      }
      if (NB || GP) {
        if (MS) {
          target += std_normal_lupdf(sigma_s_z[1]);
        }
        if (OD_r) {
          target += std_normal_lupdf(sigma_r_z[1]);
        }
        if (MS && OD_r) {
          target += std_normal_lupdf(to_vector(sigma_rs_z[1]));
        } 
      }
      if (OLRE) {
        target += std_normal_lupdf(epsilon_bar_u);
        if (MS) {
          target += std_normal_lupdf(to_vector(epsilon_s_u));
        }
      }
    } else {
      if (dyn) {
        if (MS) {
          target += normal_lupdf(lambda_bar_z | 0, lambda_t[1]) +
            normal_lupdf(to_vector(to_matrix(lambda_s_z)) | 0, lambda_t[2]);
        } else {
          target += normal_lupdf(lambda_bar_z | 0, lambda_scale);
        }
      }
      if (psi_V > 1) {
        target += dirichlet ?
          dirichlet_lupdf(psi_phi | rep_vector(inv(psi_theta[1]), psi_V))
          : normal_lupdf(psi_phi_z[1] | 0, psi_theta[1]);
      }
      if (mu_V > 1) {
        target += dirichlet ?
          dirichlet_lupdf(mu_phi | rep_vector(inv(mu_theta[1]), mu_V))
          : normal_lupdf(mu_phi_z[1] | 0, mu_theta[1]);
      }
      int idx = 1;
      if (MS) {
        target += normal_lupdf(to_vector(alpha_s[1]) | 0, psi_tau[idx]) +
          normal_lupdf(to_vector(alpha_s[2]) | 0, mu_tau[idx]);
        idx += 1;
      }
      if (A_r) {
        target += normal_lupdf(alpha_r_z[1] | 0, psi_tau[idx]) +
          normal_lupdf(alpha_r_z[2] | 0, mu_tau[idx]);
        idx += 1;
        if (MS) {
          target += normal_lupdf(to_vector(alpha_rs_z[1]) | 0, psi_tau[idx]) +
            normal_lupdf(to_vector(alpha_rs_z[2]) | 0, mu_tau[idx]);
          idx += 1;
        }
      }
      int psi_idx = idx, mu_idx = idx;
      if (P[1]) {
        target += normal_lupdf(psi_beta_bar_z | 0,
          psi_tau[psi_idx:psi_idx + P[1] - 1]);
        if (MS) {
          for (p in 1:P[1]) {
            target += normal_lupdf(psi_beta_s_u[:, p] | 0, 
              psi_tau[psi_idx + P[1] + p - 1]);
          }
        }
        psi_idx += (1 + MS) * P[1];
        if (P_r[1]) {
          int u_idx = 0;
          for (p in 1:P_r[1]) {
            target += normal_lupdf(psi_beta_r_u[:, p] | 0, 
              psi_tau[psi_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(psi_beta_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                psi_tau[psi_idx + P_r[1] + p - 1]);
              u_idx += Rm1;
            }
          }
          psi_idx += (1 + MS) * P_r[1];
        }
      }
      if (P_cat[1]) {
        int u_idx = 0;
        for (p in 1:P_cat[1]) {
          int C_p = C[1, p], Cm1 = C_p - 1;
          array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
          target += normal_lupdf(psi_beta_cat_bar_u[u] | 0, 
            psi_tau[psi_idx + p - 1]);
          if (MS) {
            target += normal_lupdf(to_vector(psi_beta_cat_s_u[u]) | 0,
              psi_tau[psi_idx + P_cat[1] + p - 1]);
          }
          u_idx += Cm1;
        }
        psi_idx += (1 + MS) * P_cat[1];
        if (P_cat_r[1]) {
          int c_idx = 0;
          u_idx = 0;
          for (p in 1:P_cat_r[1]) {
            int pp = P_cat_r_idx[1, p], C_p = C[1, pp], Cm1 = C_p - 1;
            array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
            target += normal_lupdf(to_vector(psi_beta_cat_r_u[u]) | 0,
              psi_tau[psi_idx + p - 1]);
            if (MS) {
              for (c in 1:Cm1) {
                target += normal_lupdf(
                  to_vector(psi_beta_cat_rs_u[c_idx + 1:c_idx + Rm1]) | 0,
                    psi_tau[psi_idx + P_cat_r[1] + p - 1]);
                c_idx += Rm1;
              }
            }
            u_idx += Cm1;
          }
          psi_idx += (1 + MS) * P_cat_r[1];
        }
      }
      if (P_ord[1]) {
        target += normal_lupdf(psi_beta_ord_bar_z | 0,
          psi_tau[psi_idx:psi_idx + P_ord[1] - 1]);
        if (MS) {
          for (p in 1:P_ord[1]) {
            target += normal_lupdf(psi_beta_ord_s_u[:, p] | 0,
              psi_tau[psi_idx + P_ord[1] + p - 1]);
          }
        }
        psi_idx += (1 + MS) * P_ord[1];
        if (P_ord_r[1]) {
          int u_idx = 0;
          for (p in 1:P_ord_r[1]) {
            target += normal_lupdf(psi_beta_ord_r_u[:, p] | 0,
              psi_tau[psi_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(psi_beta_ord_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                psi_tau[psi_idx + P_ord_r[1] + p - 1]);
              u_idx += Rm1;
            }
          }
          psi_idx += (1 + MS) * P_ord_r[1];
        }
      }
      if (P[2]) {
        target += normal_lupdf(beta_bar_z | 0,
          mu_tau[mu_idx:mu_idx + P[2] - 1]);
        if (MS) {
          for (p in 1:P[2]) {
            target += normal_lupdf(beta_s_u[:, p] | 0, 
              mu_tau[mu_idx + P[2] + p - 1]);
          }
        }
        mu_idx += (1 + MS) * P[2];
        if (P_r[2]) {
          int u_idx = 0;
          for (p in 1:P_r[2]) {
            target += normal_lupdf(beta_r_u[:, p] | 0, mu_tau[mu_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(beta_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                mu_tau[mu_idx + P_r[2] + p - 1]);
              u_idx += Rm1;
            }
          }
          mu_idx += (1 + MS) * P_r[2];
        }
      }
      if (P_cat[2]) {
        int u_idx = 0;
        for (p in 1:P_cat[2]) {
          int C_p = C[2, p], Cm1 = C_p - 1;
          array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
          target += normal_lupdf(beta_cat_bar_u[u] | 0, 
            mu_tau[mu_idx + p - 1]);
          if (MS) {
            target += normal_lupdf(to_vector(beta_cat_s_u[u]) | 0,
              mu_tau[mu_idx + P_cat[2] + p - 1]);
          }
          u_idx += Cm1;
        }
        mu_idx += (1 + MS) * P_cat[2];
        if (P_cat_r[2]) {
          int c_idx = 0;
          u_idx = 0;
          for (p in 1:P_cat_r[2]) {
            int pp = P_cat_r_idx[2, p], C_p = C[2, pp], Cm1 = C_p - 1;
            array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
            target += normal_lupdf(to_vector(beta_cat_r_u[u]) | 0, 
              mu_tau[mu_idx + p - 1]);
            if (MS) {
              for (c in 1:Cm1) {
                target += normal_lupdf(
                  to_vector(beta_cat_rs_u[c_idx + 1:c_idx + Rm1]) | 0,
                  mu_tau[mu_idx + P_cat_r[2] + p - 1]);
                c_idx += Rm1;
              }
            }
            u_idx += Cm1;
          }
          mu_idx += (1 + MS) * P_cat_r[2];
        }
      }
      if (P_ord[2]) {
        target += normal_lupdf(beta_ord_bar_z | 0,
          mu_tau[mu_idx:mu_idx + P_ord[2] - 1]);
        if (MS) {
          for (p in 1:P_ord[2]) {
            target += normal_lupdf(beta_ord_s_u[:, p] | 0,
              mu_tau[mu_idx + P_ord[2] + p - 1]);
          }
        }
        mu_idx += (1 + MS) * P_ord[2];
        if (P_ord_r[2]) {
          int u_idx = 0;
          for (p in 1:P_ord_r[2]) {
            target += normal_lupdf(beta_ord_r_u[:, p] | 0, 
              mu_tau[mu_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(beta_ord_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                mu_tau[mu_idx + P_ord_r[2] + p - 1]);
              u_idx += Rm1;
            }
          }
          mu_idx += (1 + MS) * P_ord_r[2];
        }
      }
      if (P[3]) {
        target += normal_lupdf(gamma_bar_z | 0,
          mu_tau[mu_idx:mu_idx + P[3] - 1]);
        if (MS) {
          for (p in 1:P[3]) {
            target += normal_lupdf(gamma_s_u[:, p] | 0,
              mu_tau[mu_idx + P[3] + p - 1]);
          }
        }
        mu_idx += (1 + MS) * P[3];
        if (P_r[3]) {
          int u_idx = 0;
          for (p in 1:P_r[3]) {
            target += normal_lupdf(gamma_r_u[:, p] | 0, mu_tau[mu_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(gamma_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                mu_tau[mu_idx + P_r[3] + p - 1]);
              u_idx += Rm1;
            }
          }
          mu_idx += (1 + MS) * P_r[3];
        }
      }
      if (P_cat[3]) {
        int u_idx = 0;
        for (p in 1:P_cat[3]) {
          int C_p = C[3, p], Cm1 = C_p - 1;
          array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
          target += normal_lupdf(gamma_cat_bar_u[u] | 0,
            mu_tau[mu_idx + p - 1]);
          if (MS) {
            target += normal_lupdf(to_vector(gamma_cat_s_u[u]) | 0,
              mu_tau[mu_idx + P_cat[3] + p - 1]);
          }
          u_idx += Cm1;
        }
        mu_idx += (1 + MS) * P_cat[3];
        if (P_cat_r[3]) {
          int c_idx = 0;
          u_idx = 0;
          for (p in 1:P_cat_r[3]) {
            int pp = P_cat_r_idx[3, p], C_p = C[3, pp], Cm1 = C_p - 1;
            array[Cm1] int u = linspaced_int_array(Cm1, u_idx + 1, u_idx + Cm1);
            target += normal_lupdf(to_vector(gamma_cat_r_u[u]) | 0,
              mu_tau[mu_idx + p - 1]);
            if (MS) {
              for (c in 1:Cm1) {
                target += normal_lupdf(
                  to_vector(gamma_cat_rs_u[c_idx + 1:c_idx + Rm1]) | 0,
                  mu_tau[mu_idx + P_cat_r[3] + p - 1]);
                c_idx += Rm1;
              }
            }
            u_idx += Cm1;
          }
          mu_idx += (1 + MS) * P_cat_r[3];
        }
      }
      if (P_ord[3]) {
        target += normal_lupdf(gamma_ord_bar_z | 0,
          mu_tau[mu_idx:mu_idx + P_ord[3] - 1]);
        if (MS) {
          for (p in 1:P_ord[3]) {
            target += normal_lupdf(gamma_ord_s_u[:, p] | 0,
              mu_tau[mu_idx + P_ord[3] + p - 1]);
          }
        }
        mu_idx += (1 + MS) * P_ord[3];
        if (P_ord_r[3]) {
          int u_idx = 0;
          for (p in 1:P_ord_r[3]) {
            target += normal_lupdf(gamma_ord_r_u[:, p] | 0,
              mu_tau[mu_idx + p - 1]);
            if (MS) {
              target += normal_lupdf(
                to_vector(gamma_ord_rs_u[u_idx + 1:u_idx + Rm1]) | 0,
                mu_tau[mu_idx + P_ord_r[3] + p - 1]);
              u_idx += Rm1;
            }
          }
          mu_idx += (1 + MS) * P_ord_r[3];
        }
      }
      if (P_exp && MS) {
        for (p in 1:P_exp) {
          target += normal_lupdf(delta_z[p] | 0, delta_tau[p]);
        }
        for (p in 1:(P_exp - n_delay)) {
          target += normal_lupdf(tau_temp_z[p] | 0, tau_temp_tau[p]);
        }
        for (p in 1:n_delay) {
          target += normal_lupdf(omega_z[p] | 0, omega_tau[p]) +
            normal_lupdf(ell_star_z[p] | 0, ell_star_tau[p]);
        }
        for (p in 1:n_spatial) {
          target += normal_lupdf(tau_spat_z[p] | 0, tau_spat_tau[p]);
        }
      }
      if (random[1]) {
        target += normal_lupdf(psi_iota_bar_u | 0, psi_tau[psi_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(psi_iota_s_u) | 0, 
            psi_tau[psi_idx + 1]);
        }
        psi_idx += 1 + MS;
      }
      if (random[2]) {
        target += normal_lupdf(psi_nu_bar_u | 0, psi_tau[psi_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(psi_nu_s_u) | 0, 
            psi_tau[psi_idx + 1]);
        }
        psi_idx += 1 + MS;
        if (K_r[1]) {
          target += normal_lupdf(psi_nu_r_u | 0, psi_tau[psi_idx]);
          if (MS) {
            target += normal_lupdf(to_vector(psi_nu_rs_u) | 0, 
              psi_tau[psi_idx + 1]);
          }
          psi_idx += 1 + MS;
        }
      }
      if (random[3]) {
        target += normal_lupdf(iota_bar_u | 0, mu_tau[mu_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(iota_s_u) | 0, mu_tau[mu_idx + 1]);
        }
        mu_idx += 1 + MS;
      }
      if (random[4]) {
        target += normal_lupdf(nu_bar_u | 0, mu_tau[mu_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(nu_s_u) | 0, mu_tau[mu_idx + 1]);
        }
        mu_idx += 1 + MS;
        if (K_r[2]) {
          target += normal_lupdf(nu_r_u | 0, mu_tau[mu_idx]);
          if (MS) {
            target += normal_lupdf(to_vector(nu_rs_u) | 0, mu_tau[mu_idx + 1]);
          }
          mu_idx += 1 + MS;
        }
      }
      if (random[5]) {
        target += normal_lupdf(kappa_bar_u | 0, mu_tau[mu_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(kappa_s_u) | 0, mu_tau[mu_idx + 1]);
        }
        mu_idx += 1 + MS;
        if (J_r) {
          target += normal_lupdf(kappa_r_u | 0, mu_tau[mu_idx]);
          if (MS) {
            target += normal_lupdf(to_vector(kappa_rs_u) | 0, mu_tau[mu_idx + 1]);
          }
          mu_idx += 1 + MS;
        }
      }
      if (NB || GP) {
        if (MS || OD_r) {
          vector[MS && OD_r ? 3 : 1] sigma_tau;
          if (MS && OD_r) {
            sigma_tau = sqrt(sigma_W[1] * sigma_phi[1]);
            target += normal_lupdf(sigma_r_z[1] | 0, sigma_tau[1]) +
              normal_lupdf(sigma_s_z[1] | 0, sigma_tau[2]) +
              normal_lupdf(to_vector(sigma_rs_z[1]) | 0, sigma_tau[3]);
          } else {
            sigma_tau[1] = sqrt(sigma_W[1]);
            if (MS) {
              target += normal_lupdf(sigma_s_z[1] | 0, sigma_tau[1]);
            } else {
              target += normal_lupdf(sigma_r_z[1] | 0, sigma_tau[1]);
            }
          }
        }
      }
      if (OLRE) {
        target += normal_lupdf(epsilon_bar_u | 0, mu_tau[mu_idx]);
        if (MS) {
          target += normal_lupdf(to_vector(epsilon_s_u) | 0, 
            mu_tau[mu_idx + 1]);
        }
      }
    }
  }

  // temporal/spatial DLM coefficients
  array[P_exp ? E : 0] matrix[J, S] delta_g;
  if (P_exp) {
    profile("delta_g") {
      int u_idx = 0, e_idx = 1;
      for (p in 1:P_exp) {
        int L_pp = L_p[p];
        array[L_pp] int u = linspaced_int_array(L_pp, u_idx + 1, u_idx + L_pp);
        matrix[L_pp, S] delta_g_u = diag_post_multiply(E_delay[p] ? 
          g_scaled(ell_p[u], omega[:, p], ell_star[:, p]) 
          : exp(-ell_p[u] * inv(tau_temp[:, p])'), delta[:, p]);
        for (exposure in 1:E_p[p]) {
          int f = e_f_l[e_idx, 1], l = e_f_l[e_idx, 2];
          delta_g[e_idx, f:l] = delta_g_u[ell_idx[f:l, e_idx]];
          e_idx += 1;
        }
        u_idx += L_pp;
      }
    }
  }

  // transformed site effects
  vector[random[1] * ImR] psi_iota_bar_u_t;
  matrix[random[1] * ImR, Sm1] psi_iota_s_U;
  if (random[1]) {
    profile("transform_psi_iota") {
      psi_iota_bar_u_t = psi_iota_bar_u;
      if (nc) {
        psi_iota_bar_u_t *= psi_iota_bar_t[1];
      }
      if (MS) {
        psi_iota_s_U = s_scale * psi_iota_s_u * cholesky_decompose(add_diag(
          quad_form_helmert_schur(psi_iota_O[1], s_scales), 1e-9))';
      }
    }
  }
  vector[random[3] * ImR] iota_bar_u_t;
  matrix[random[3] * ImR, Sm1] iota_s_U;
  if (random[3]) {
    profile("transform_iota") {
      iota_bar_u_t = iota_bar_u;
      if (nc) {
        iota_bar_u_t *= iota_bar_t[1];
      }
      if (MS) {
        iota_s_U = s_scale * iota_s_u * cholesky_decompose(add_diag(
          quad_form_helmert_schur(iota_O[1], s_scales), 1e-9))';
      }
    }
  }
  
  // threading over regions
  profile("likelihood") {
    if (grainsize && R > 1) {
      target += reduce_sum(partial_regions_countr_lupmf, regions, grainsize, I_r, 
        XY, y, Q, tau, log_Delta, K_i, J_ik, i_k, k_i, j_ik, region, P, P_r, 
        P_cat, P_cat_r, P_ord, P_ord_r, random, kernel, X1, X_cat1, X_ord1, X2, 
        X_cat2, X_ord2, X3, X_cat3, X_ord3, I2_p, i2_p, E_p, I2_e, i2_e, I_e, 
        i_e, e_f_l, E_spatial, dist, X_exp, alpha_bar, alpha, lambda, psi_beta, 
        psi_beta_cat, psi_beta_ord_realised, beta, beta_cat, beta_ord_realised, 
        gamma, gamma_cat, gamma_ord_realised, delta_g, tau_spat, 
        psi_iota_bar_u_t, psi_iota_s_t, psi_iota_s_U, psi_iota_ell, psi_nu, 
        iota_bar_u_t, iota_s_t, iota_s_U, iota_ell, nu, kappa, epsilon, phi, 
        theta);
    } else {
      
      // random site effects on occupancy
      matrix[random[1] * I, S] psi_iota;
      if (random[1]) {
        profile("psi_iota") {
          array[(kernel[1] > 0) * R] matrix[I_max, I_max] psi_iota_L;
          if (kernel[1]) {
            psi_iota_L = site_kernels(I_r, XY, kernel[1], psi_iota_ell[1]);
          }
          psi_iota = site_effects(I_r, psi_iota_L, psi_iota_bar_u_t, 
            psi_iota_s_t, psi_iota_s_U).3;
        }
      }

      // random site effects on detection
      matrix[random[3] * I, S] iota;
      if (random[3]) {
        profile("iota") {
          array[(kernel[3] > 0) * R] matrix[I_max, I_max] iota_L;
          if (kernel[3]) {
            iota_L = site_kernels(I_r, XY, kernel[3], iota_ell[1]);
          }            
          iota = site_effects(I_r, iota_L, iota_bar_u_t, iota_s_t, iota_s_U).3;
        }
      }

      // threading over sites
      if (grainsize) {
        target += reduce_sum(partial_sites_countr_lupmf, sites, grainsize, y, Q, 
          tau, log_Delta, K_i, J_ik, i_k, k_i, j_ik, region, P, P_r, P_cat, 
          P_cat_r, P_ord, P_ord_r, random, X1, X_cat1, X_ord1, X2, X_cat2, 
          X_ord2, X3, X_cat3, X_ord3, I2_p, i2_p, E_p, I2_e, i2_e, I_e, i_e, 
          e_f_l, E_spatial, dist, X_exp, alpha_bar, alpha, lambda, psi_beta, 
          psi_beta_cat, psi_beta_ord_realised, beta, beta_cat, 
          beta_ord_realised, gamma, gamma_cat, gamma_ord_realised, delta_g, 
          tau_spat, psi_iota, psi_nu, iota, nu, kappa, epsilon, phi, theta);
      } else {

        // DLM effects
        array[P_exp && n_spatial ? I : 0] matrix[S, I2] h;
        array[P_exp ? I : 0] matrix[J, S] delta_realised = rep_array(rep_matrix(
          0, J, S), P_exp ? I : 0);
        if (P_exp) {
          profile("spatial_dlm") {
            int i2p_idx = 0, e_idx = 1, i2e_idx = 0, Ie_idx = 1, ie_idx = 0;
            for (p in 1:P_exp) {
              int I_pp = I2_p[p];
              if (E_spatial[p]) {
                array[I_pp] int i2_pp = i2_p[i2p_idx + 1:i2p_idx + I_pp];
                for (s in 1:S) {
                  matrix[I, I_pp] h_s = exp(-dist[:, i2_pp] / tau_spat[s, p]);
                  for (i in 1:I) {
                    h[i, s, i2_pp] = h_s[i];
                  }
                }
              }
              for (exposure in 1:E_p[p]) {
                int f = e_f_l[e_idx, 1], l = e_f_l[e_idx, 2], I2_ee = I2_e[e_idx];
                array[I2_ee] int i2_ee = i2_e[i2e_idx + 1:i2e_idx + I2_ee];
                if (E_spatial[p]) {
                  for (i in 1:I) {
                    int I_ee = I_e[Ie_idx];
                    if (I_ee) {
                      array[I_ee] int i_ee = i_e[ie_idx + 1:ie_idx + I_ee];
                      delta_realised[i, f:l] += diag_post_multiply(
                        delta_g[e_idx, f:l], h[i, :, i_ee] * X_exp[i_ee, e_idx]);
                    }
                    Ie_idx += 1;
                    ie_idx += I_ee;
                  }
                } else {
                  matrix[l - f + 1, S] delta_g_X = delta_g[e_idx, f:l] * 
                    X_exp[i2_ee[1], e_idx];
                  for (i in 1:I) {
                    delta_realised[i, f:l] += delta_g_X;
                  }
                }
                e_idx += 1;
                i2e_idx += I2_ee;
              }
              i2p_idx += I_pp;
            }
          }
        }

        // initialise site suitability
        matrix[IK, S] eta = A_r ? alpha[1, region[i_k]] 
          : rep_matrix(alpha[1, 1], IK);
        if (P[1] && !P_r[1]) {
          eta += X1 * psi_beta[1];
        }
        if (P_cat[1] && !P_cat_r[1]) {
          for (p in 1:P_cat[1]) {
            eta += psi_beta_cat[1, p, X_cat1[:, p]];
          }
        }
        if (P_ord[1] && !P_ord_r[1]) {
          for (p in 1:P_ord[1]) {
            eta += psi_beta_ord_realised[1, p, X_ord1[:, p]];
          }
        }
        if (random[1]) {
          eta += psi_iota[i_k];
        }
        if (random[2] && !K_r[1]) {
          eta += psi_nu[1, k_i];
        }
        
        // initialise site/season detection
        matrix[IK, S] log_mu_ik = A_r ? alpha[2, region[i_k]] 
          : rep_matrix(alpha[2, 1], IK), log_lik_y;
        if (P[2] && !P_r[2]) {
          log_mu_ik += X2 * beta[1];
        }
        if (P_cat[2] && !P_cat_r[2]) {
          for (p in 1:P_cat[2]) {
            log_mu_ik += beta_cat[1, p, X_cat2[:, p]];
          }
        }
        if (P_ord[2] && !P_ord_r[2]) {
          for (p in 1:P_ord[2]) {
            log_mu_ik += beta_ord_realised[1, p, X_ord2[:, p]];
          }
        }
        if (random[3]) {
          log_mu_ik += iota[i_k];
        }
        if (random[4] && !K_r[2]) {
          log_mu_ik += nu[1, k_i];
        }

        // initialise observation-level log detection
        matrix[N, S] log_mu = rep_matrix(log_Delta, S);
        if (GP && P[3] && !P_r[3]) {
          log_mu += X3 * gamma[1];
        }
        if (P_cat[3] && !P_cat_r[3]) {
          for (p in 1:P_cat[3]) {
            log_mu += gamma_cat[1, p, X_cat3[:, p]];
          }
        }
        if (P_ord[3] && !P_ord_r[3]) {
          for (p in 1:P_ord[3]) {
            log_mu += gamma_ord_realised[1, p, X_ord3[:, p]];
          }
        }
        if (random[5] && !J_r) {
          log_mu += kappa[1, j_ik];
        }
        if (OLRE) {
          log_mu += epsilon;
        }

        // increment region effects and observation likelihood
        int j = 0;
        for (ik in 1:IK) {
          int i = i_k[ik], r = region[i], k = k_i[ik], J_ikk = J_ik[ik];
          if (P_r[1]) {
            eta[ik] += X1[ik] * psi_beta[r];
          }
          if (P_cat_r[1]) {
            for (p in 1:P_cat[1]) {
              eta[ik] += psi_beta_cat[r, p, X_cat1[ik, p]];
            }
          }
          if (P_ord_r[1]) {
            for (p in 1:P_ord[1]) {
              eta[ik] += psi_beta_ord_realised[r, p, X_ord1[ik, p]];
            }
          }
          if (K_r[1]) {
            eta[ik] += psi_nu[r, k];
          }
          if (P_r[2]) {
            log_mu_ik[ik] += X2[ik] * beta[r];
          }
          if (P_cat_r[2]) {
            for (p in 1:P_cat[2]) {
              log_mu_ik[ik] += beta_cat[r, p, X_cat2[ik, p]];
            }
          }
          if (P_ord_r[2]) {
            for (p in 1:P_ord[2]) {
              log_mu_ik[ik] += beta_ord_realised[r, p, X_ord2[ik, p]];
            }
          }
          if (K_r[2]) {
            log_mu_ik[ik] += nu[r, k];
          }

          // survey-level detection
          array[J_ikk] int n = linspaced_int_array(J_ikk, j + 1, j + J_ikk);
          matrix[J_ikk, S] log_mu_j = rep_matrix(log_mu_ik[ik], J_ikk) + 
            log_mu[n];
          if (GP && P_r[3]) {
            log_mu_j += X3[n] * gamma[r];
          }
          if (P_cat_r[3]) {
            for (p in 1:P_cat[3]) {
              log_mu_j += gamma_cat[r, p, X_cat3[n, p]];
            }
          }
          if (P_ord_r[3]) {
            for (p in 1:P_ord[3]) {
              log_mu_j += gamma_ord_realised[r, p, X_ord3[n, p]];
            }
          }
          if (P_exp) {
            log_mu_j += delta_realised[i, j_ik[n]];
          }
          if (J_r) {
            log_mu_j += kappa[r, j_ik[n]];
          }
          int g_r = P_r[3] ? r : 1, o_r = OD_r ? r : 1;
          for (s in 1:S) {
            log_lik_y[ik, s] = NB ?
              neg_binomial_2_log_glm_lupmf(y[n, s] | X3[n], log_mu_j[:, s], 
                gamma[g_r, :, s], phi[o_r, s])
              : GP ? geometric_poisson_log_lpmf(y[n, s] | log_mu_j[:, s], 
                  theta[o_r, s])
                : poisson_log_glm_lupmf(y[n, s] | X3[n], log_mu_j[:, s], 
                    gamma[g_r, :, s]);
          }
          j += J_ikk;
        }
        
        // forward algorithm
        row_vector[S] logit_psi, log_psi;
        matrix[2, S] log_q, Omega;
        matrix[2, 2] log_P;
        int ik = 0, ikmi = 0;
        for (i in 1:I) {
          ik += 1;
          logit_psi = dyn ? alpha_bar[1] + lambda[1] .* eta[ik] : eta[ik];
          log_psi = log_inv_logit(logit_psi);
          for (s in 1:S) {
            Omega[1, s] = Q[ik, s] ? negative_infinity() : log_psi[s] - logit_psi[s];
          }
          Omega[2] = log_psi + log_lik_y[ik];
          for (k in 2:K_i[i]) {
            int ikm1 = ik;
            ik += 1;
            ikmi += 1;
            log_q[1] = alpha_bar[2] + lambda[2] .* eta[ik];
            log_q[2] = alpha_bar[3] - lambda[3] .* eta[ik];
            for (s in 1:S) {
              log_P = log_matrix_exp(log_q[:, s], tau[ikmi]);
              Omega[:, s] = Q[ik, s] ?
                [ negative_infinity(),
                  Q[ikm1, s] ? Omega[2, s] + log_P[2, 2]
                  : log_sum_exp(Omega[:, s] + log_P[:, 2]) ]'
                : Q[ikm1, s] ? Omega[2, s] + log_P[2]' 
                  : log_prod_exp(log_P', Omega[:, s]);
            }
            Omega[2] += log_lik_y[ik];
          }
          for (s in 1:S) {
            target += Q[ik, s] ? Omega[2, s] : log_sum_exp(Omega[:, s]);
          }
        }
      }
    }
  }
}
generated quantities {
  // correlations
  corr_matrix[MS * 2] alpha_O;
  if (MS) {
    alpha_O = multiply_lower_tri_self_transpose(alpha_O_L);
  }
  
  // site effects
  vector[random[1] * MS * I] psi_iota_bar;
  matrix[random[1] * I, MS * S] psi_iota_s;
  matrix[random[1] * I, S] psi_iota;
  vector[random[3] * MS * I] iota_bar;
  matrix[random[3] * I, MS * S] iota_s;
  matrix[random[3] * I, S] iota;
  
  // unconditional coefficients
  vector[random[1] * P[1]] psi_beta_bar2;
  matrix[random[1] * P[1], MS * S] psi_beta_s2;
  matrix[random[1] * C_max[1], P_cat[1]] psi_beta_cat_bar2;
  array[random[1] * MS * P_cat[1]] matrix[C_max[1], S] psi_beta_cat_s2;
  vector[random[1] * P_ord[1]] psi_beta_ord_bar2;
  matrix[random[1] * P_ord[1], MS * S] psi_beta_ord_s2;
  vector[random[3] * P[2]] beta_bar2;
  matrix[random[3] * P[2], MS * S] beta_s2;
  matrix[random[3] * C_max[2], P_cat[2]] beta_cat_bar2;
  array[random[3] * MS * P_cat[2]] matrix[C_max[2], S] beta_cat_s2;
  vector[random[3] * P_ord[2]] beta_ord_bar2;
  matrix[random[3] * P_ord[2], MS * S] beta_ord_s2;
  vector[random[5] * P[3]] gamma_bar2;
  matrix[random[5] * P[3], MS * S] gamma_s2;
  matrix[random[5] * C_max[3], P_cat[3]] gamma_cat_bar2;
  array[random[5] * MS * P_cat[3]] matrix[C_max[3], S] gamma_cat_s2;
  vector[random[5] * P_ord[3]] gamma_ord_bar2;
  matrix[random[5] * P_ord[3], MS * S] gamma_ord_s2;
  
  // log likelihood, latent occupancy, and posterior predictions
  matrix[P_exp ? N : 0, S] dlm;
  matrix[IK, S] eta;
  matrix[S, I] log_lik;
  matrix[S, dyn * IK] log_lik_ik;
  array[IK, S] int z = rep_array(1, IK, S);
  array[PPC == 1 ? N : PPC == 2 ? IK : 0, S] int yrep = 
    rep_array(0, PPC == 1 ? N : PPC == 2 ? IK : 0, S);
  
  profile("generated_quantities") {
    
    // DLM effects
    array[P_exp && n_spatial ? I : 0] matrix[S, I2] h;
    array[P_exp ? I : 0] matrix[J, S] delta_realised = rep_array(rep_matrix(
      0, J, S), P_exp ? I : 0);
    if (P_exp) {
      int u_idx = 0, i2p_idx = 0, e_idx = 1, i2e_idx = 0, Ie_idx = 1, 
          ie_idx = 0;
      for (p in 1:P_exp) {
        int L_pp = L_p[p], I_pp = I2_p[p];
        array[L_pp] int u = linspaced_int_array(L_pp, u_idx + 1, u_idx + L_pp);
        matrix[L_pp, S] delta_g_u = diag_post_multiply(E_delay[p] ? 
          g_scaled(ell_p[u], omega[:, p], ell_star[:, p]) 
          : exp(-ell_p[u] * inv(tau_temp[:, p])'), delta[:, p]);
        if (E_spatial[p]) {
          array[I_pp] int i2_pp = i2_p[i2p_idx + 1:i2p_idx + I_pp];
          for (s in 1:S) {
            matrix[I, I_pp] h_s = exp(-dist[:, i2_pp] / tau_spat[s, p]);
            for (i in 1:I) {
              h[i, s, i2_pp] = h_s[i];
            }
          }
        }
        for (exposure in 1:E_p[p]) {
          int f = e_f_l[e_idx, 1], l = e_f_l[e_idx, 2], I2_ee = I2_e[e_idx];
          array[I2_ee] int i2_ee = i2_e[i2e_idx + 1:i2e_idx + I2_ee];
          matrix[l - f + 1, S] delta_g = delta_g_u[ell_idx[f:l, e_idx]];
          if (E_spatial[p]) {
            for (i in 1:I) {
              int I_ee = I_e[Ie_idx];
              if (I_ee) {
                array[I_ee] int i_ee = i_e[ie_idx + 1:ie_idx + I_ee];
                delta_realised[i, f:l] += diag_post_multiply(delta_g, 
                  h[i, :, i_ee] * X_exp[i_ee, e_idx]);
              }
              Ie_idx += 1;
              ie_idx += I_ee;
            }
          } else {
            delta_g *= X_exp[i2_ee[1], e_idx];
            for (i in 1:I) {
              delta_realised[i, f:l] += delta_g;
            }
          }
          e_idx += 1;
          i2e_idx += I2_ee;
        }
        u_idx += L_pp;
        i2p_idx += I_pp;
      }
    }

    // occupancy site effects and unconditional coefficients
    array[(kernel[1] > 0) * R] matrix[I_max, I_max] psi_iota_L;
    matrix[random[1] * Sm1, Sm1] psi_iota_O_U;
    if (random[1]) {
      if (kernel[1]) {
        psi_iota_L = site_kernels(I_r, XY, kernel[1], psi_iota_ell[1]);
      }
      if (MS) {
        psi_iota_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          psi_iota_O[1], s_scales), 1e-9))';
      }
      tuple(vector[I], matrix[MS * I, S], matrix[I, S]) effects = site_effects(
        I_r, psi_iota_L, 
        nc ? psi_iota_bar_t[1] * psi_iota_bar_u : psi_iota_bar_u, psi_iota_s_t, 
        s_scale * psi_iota_s_u * psi_iota_O_U);
      if (MS) {
        psi_iota_bar = effects.1;
        psi_iota_s = effects.2;
      }
      psi_iota = effects.3;
      if (P_sum[1]) {
        tuple(vector[P[1]], matrix[P[1], MS * S], matrix[C_max[1], P_cat[1]],
          array[MS * P_cat[1]] matrix[C_max[1], S], vector[P_ord[1]], 
          matrix[P_ord[1], MS * S]) coef = uncondition(X1_plus, C[1, :P_cat[1]], 
            psi_beta_bar, psi_beta_s, psi_beta_cat_bar, psi_beta_cat_s, 
            psi_beta_ord_bar, psi_beta_ord_s, psi_iota_bar, psi_iota_s, 
            psi_iota);
        psi_beta_bar2 = coef.1;
        psi_beta_s2 = coef.2;
        psi_beta_cat_bar2 = coef.3;
        psi_beta_cat_s2 = coef.4;
        psi_beta_ord_bar2 = coef.5;
        psi_beta_ord_s2 = coef.6;
      }
    }

    // detection site effects and unconditional coefficients
    array[(kernel[3] > 0) * R] matrix[I_max, I_max] iota_L;
    matrix[random[3] * Sm1, Sm1] iota_O_U;
    if (random[3]) {
      if (kernel[3]) {
        iota_L = site_kernels(I_r, XY, kernel[3], iota_ell[1]);
      }
      if (MS) {
        iota_O_U = cholesky_decompose(add_diag(quad_form_helmert_schur(
          iota_O[1], s_scales), 1e-9))';
      }
      tuple(vector[I], matrix[MS * I, S], matrix[I, S]) effects = site_effects(
        I_r, iota_L, nc ? iota_bar_t[1] * iota_bar_u : iota_bar_u, iota_s_t, 
        s_scale * iota_s_u * iota_O_U);
      if (MS) {
        iota_bar = effects.1;
        iota_s = effects.2;
      }
      iota = effects.3;
      if (P_sum[2]) {
        tuple(vector[P[2]], matrix[P[2], MS * S], matrix[C_max[2], P_cat[2]],
          array[MS * P_cat[2]] matrix[C_max[2], S], vector[P_ord[2]], 
          matrix[P_ord[2], MS * S]) coef = uncondition(X2_plus, C[2, :P_cat[2]], 
            beta_bar, beta_s, beta_cat_bar, beta_cat_s, beta_ord_bar, 
            beta_ord_s, iota_bar, iota_s, iota);
        beta_bar2 = coef.1;
        beta_s2 = coef.2;
        beta_cat_bar2 = coef.3;
        beta_cat_s2 = coef.4;
        beta_ord_bar2 = coef.5;
        beta_ord_s2 = coef.6;
      }
    }

    // unconditional survey coefficients
    if (random[5] && P_sum[3]) {
      tuple(vector[P[3]], matrix[P[3], MS * S], matrix[C_max[3], P_cat[3]],
        array[MS * P_cat[3]] matrix[C_max[3], S], vector[P_ord[3]], 
        matrix[P_ord[3], MS * S]) coef = uncondition(X3_plus, C[3, :P_cat[3]], 
          gamma_bar, gamma_s, gamma_cat_bar, gamma_cat_s, gamma_ord_bar, 
          gamma_ord_s, kappa_bar, kappa_s, kappa[1, j2]);
      gamma_bar2 = coef.1;
      gamma_s2 = coef.2;
      gamma_cat_bar2 = coef.3;
      gamma_cat_s2 = coef.4;
      gamma_ord_bar2 = coef.5;
      gamma_ord_s2 = coef.6;
    }

    // reconstruct log likelihood and recover occupancy
    eta = A_r ? alpha[1, region[i_k]] : rep_matrix(alpha[1, 1], IK);
    if (P[1] && !P_r[1]) {
      eta += X1 * psi_beta[1];
    }
    if (P_cat[1] && !P_cat_r[1]) {
      for (p in 1:P_cat[1]) {
        eta += psi_beta_cat[1, p, X_cat1[:, p]];
      }
    }
    if (P_ord[1] && !P_ord_r[1]) {
      for (p in 1:P_ord[1]) {
        eta += psi_beta_ord_realised[1, p, X_ord1[:, p]];
      }
    }
    if (random[1]) {
      eta += psi_iota[i_k];
    }
    if (random[2] && !K_r[1]) {
      eta += psi_nu[1, k_i];
    }
    matrix[IK, S] log_mu_ik = A_r ? alpha[2, region[i_k]] 
      : rep_matrix(alpha[2, 1], IK), log_lik_y;
    if (P[2] && !P_r[2]) {
      log_mu_ik += X2 * beta[1];
    }
    if (P_cat[2] && !P_cat_r[2]) {
      for (p in 1:P_cat[2]) {
        log_mu_ik += beta_cat[1, p, X_cat2[:, p]];
      }
    }
    if (P_ord[2] && !P_ord_r[2]) {
      for (p in 1:P_ord[2]) {
        log_mu_ik += beta_ord_realised[1, p, X_ord2[:, p]];
      }
    }
    if (random[3]) {
      log_mu_ik += iota[i_k];
    }
    if (random[4] && !K_r[2]) {
      log_mu_ik += nu[1, k_i];
    }
    matrix[N, S] log_mu = rep_matrix(log_Delta, S);
    if (P[3] && !P_r[3]) {
      log_mu += X3 * gamma[1];
    }
    if (P_cat[3] && !P_cat_r[3]) {
      for (p in 1:P_cat[3]) {
        log_mu += gamma_cat[1, p, X_cat3[:, p]];
      }
    }
    if (P_ord[3] && !P_ord_r[3]) {
      for (p in 1:P_ord[3]) {
        log_mu += gamma_ord_realised[1, p, X_ord3[:, p]];
      }
    }
    if (random[5] && !J_r) {
      log_mu += kappa[1, j_ik];
    }
    if (OLRE) {
      log_mu += epsilon;
    }
    int j = 0;
    for (ik in 1:IK) {
      int i = i_k[ik], r = region[i], k = k_i[ik], J_ikk = J_ik[ik];
      if (P_r[1]) {
        eta[ik] += X1[ik] * psi_beta[r];
      }
      if (P_cat_r[1]) {
        for (p in 1:P_cat[1]) {
          eta[ik] += psi_beta_cat[r, p, X_cat1[ik, p]];
        }
      }
      if (P_ord_r[1]) {
        for (p in 1:P_ord[1]) {
          eta[ik] += psi_beta_ord_realised[r, p, X_ord1[ik, p]];
        }
      }
      if (K_r[1]) {
        eta[ik] += psi_nu[r, k];
      }
      if (P_r[2]) {
        log_mu_ik[ik] += X2[ik] * beta[r];
      }
      if (P_cat_r[2]) {
        for (p in 1:P_cat[2]) {
          log_mu_ik[ik] += beta_cat[r, p, X_cat2[ik, p]];
        }
      }
      if (P_ord_r[2]) {
        for (p in 1:P_ord[2]) {
          log_mu_ik[ik] += beta_ord_realised[r, p, X_ord2[ik, p]];
        }
      }
      if (K_r[2]) {
        log_mu_ik[ik] += nu[r, k];
      }

      // survey-level detection
      array[J_ikk] int n = linspaced_int_array(J_ikk, j + 1, j + J_ikk);
      log_mu[n] += rep_matrix(log_mu_ik[ik], J_ikk);
      if (P_r[3]) {
        log_mu[n] += X3[n] * gamma[r];
      }
      if (P_cat_r[3]) {
        for (p in 1:P_cat[3]) {
          log_mu[n] += gamma_cat[r, p, X_cat3[n, p]];
        }
      }
      if (P_ord_r[3]) {
        for (p in 1:P_ord[3]) {
          log_mu[n] += gamma_ord_realised[r, p, X_ord3[n, p]];
        }
      }
      if (P_exp) {
        dlm[n] = delta_realised[i, j_ik[n]];
        log_mu[n] += dlm[n];
      }
      if (J_r) {
        log_mu[n] += kappa[r, j_ik[n]];
      }
      int o_r = OD_r ? r : 1;
      for (s in 1:S) {
        log_lik_y[ik, s] = NB ?
          neg_binomial_2_log_lpmf(y[n, s] | log_mu[n, s], phi[o_r, s])
          : GP ? geometric_poisson_log_lpmf(y[n, s] | log_mu[n, s], 
              theta[o_r, s])
            : poisson_log_lpmf(y[n, s] | log_mu[n, s]);
      }
      j += J_ikk;
    }
    row_vector[S] logit_psi, log_psi;
    matrix[2, S] log_q;
    array[Km1, S] matrix[2, 2] log_P;
    array[K] matrix[2, S] Omega, log_alpha;
    matrix[2, S] log_beta;
    array[PPC ? IK : 0, S] int zrep;
    {
      int ik = 0, ikmi = 0;
      for (i in 1:I) {
        int K_ii = K_i[i], K_im1 = K_ii - 1;
        ik += 1;
        logit_psi = dyn ? alpha_bar[1] + lambda[1] .* eta[ik] : eta[ik];
        if (PPC) {
          zrep[ik] = bernoulli_logit_rng(logit_psi');
        }
        log_psi = log_inv_logit(logit_psi);
        log_alpha[1] = [ log_psi - logit_psi, log_psi ];
        for (s in 1:S) {
          Omega[1, 1, s] = Q[ik, s] ? negative_infinity() : log_alpha[1, 1, s];
          if (PPC) {
            zrep[ik, s] += 1;
          }
        }
        Omega[1, 2] = log_alpha[1, 2] + log_lik_y[ik];
        for (k in 2:K_ii) {
          int ikm1 = ik, km1 = k - 1;
          ik += 1;
          ikmi += 1;
          log_q[1] = alpha_bar[2] + lambda[2] .* eta[ik];
          log_q[2] = alpha_bar[3] - lambda[3] .* eta[ik];
          for (s in 1:S) {
            log_P[km1, s] = log_matrix_exp(log_q[:, s], tau[ikmi]);
            if (PPC) {
              zrep[ik, s] = categorical_logit_rng(log_P[km1, s, zrep[ikm1, s]]');
            }
            log_alpha[k, :, s] = Q[ikm1, s] ? 
              Omega[km1, 2, s] + log_P[km1, s, 2]'
              : log_prod_exp(log_P[km1, s]', Omega[km1, :, s]);
            Omega[k, :, s] = log_alpha[k, :, s];
            if (Q[ik, s]) {
              Omega[k, 1, s] = negative_infinity();
            }
          }
          Omega[k, 2] += log_lik_y[ik];
        }
        for (s in 1:S) {
          if (!MC) {
            log_lik[s, i] = Q[ik, s] ? Omega[K_ii, 2, s] 
              : log_sum_exp(Omega[K_ii, :, s]);
            if (dyn) {
              log_lik_ik[s, ik] = K_ii == 1 ? log_lik[s, i] 
                : log_lik[s, i] - log_sum_exp(log_alpha[K_ii, :, s]);
            }
          }
          if (!Q[ik, s]) {
            z[ik, s] = categorical_logit_rng(Omega[K_ii, :, s]) - 1;
          }
        }

        // backward pass for leave-one-season-out and latent occupancy 
        if (K_ii > 1) {
          log_beta = rep_matrix(0, 2, S);
          for (k in reverse(linspaced_int_array(K_im1, 1, K_im1))) {
            int ikp1 = ik;
            ik -= 1;
            for (s in 1:S) {
              if (!MC) {
                log_beta[:, s] = Q[ikp1, s] ? 
                  log_P[k, s, :, 2] + log_lik_y[ikp1, s] + log_beta[2, s]
                  : log_prod_exp(log_P[k, s], 
                      [0., log_lik_y[ikp1, s]]' + log_beta[:, s]);
                log_lik_ik[s, ik] = log_lik[s, i] - log_sum_exp(
                  log_alpha[k, :, s] + log_beta[:, s]);
              }
              if (!Q[ik, s]) {
                z[ik, s] = categorical_logit_rng(
                  Omega[k, :, s] + log_P[k, s, :, z[ikp1, s] + 1]) - 1;
              }
            }
          }
          ik += K_im1;
        }
      }
    }

    // posterior predictions
    if (PPC) {
      j = 0;
      for (ik in 1:IK) {
        int J_ikk = J_ik[ik], i = i_k[ik], o_r = OD_r ? region[i] : 1;
        array[J_ikk] int n = linspaced_int_array(J_ikk, j + 1, j + J_ikk);
        for (s in 1:S) {
          if (zrep[ik, s] == 2) {
            array[J_ikk] int yrep_ = NB ? 
              neg_binomial_2_log_rng(log_mu[n, s], phi[o_r, s])
              : GP ? geometric_poisson_log_rng(log_mu[n, s], theta[o_r, s])
                : poisson_log_rng(log_mu[n, s]);
            if (PPC == 1) {
              yrep[n, s] = yrep_;
            } else {
              yrep[ik, s] = sum(yrep_);
            }
          }
        }
        j += J_ikk;
      }
    }

    // Monte Carlo integration of random site effects
    if (MC) {
      matrix[IK, S] eta_d;
      matrix[(random[1] || random[3]) * ImR, MS ? Sm1 : 1] u;
      matrix[random[1] * I, S] psi_iota_rep;
      matrix[random[3] * ImR, MS ? Sm1 : 1] iota_u;
      matrix[random[3] * I, S] iota_rep;
      matrix[random[3] * N, S] log_mu_d;
      array[D] matrix[S, I] log_lik_d;
      array[D] matrix[S, IK] log_lik_ik_d;
      for (d in 1:D) {
        eta_d = eta;
        if (random[1]) {
          if (MS) {
            u = to_matrix(normal_rng(zeros_vector(ImR * Sm1), s_scale), 
              ImR, Sm1);
            psi_iota_rep = site_effects(I_r, psi_iota_L, 
              nc ? psi_iota_bar_t[1] * psi_iota_bar_u : psi_iota_bar_u, 
              psi_iota_s_t, u * psi_iota_O_U).3;
          } else {
            u[:, 1] = to_vector(normal_rng(zeros_vector(ImR), 
              psi_iota_bar_t[1]));
            psi_iota_rep[:, 1] = site_effects(I_r, psi_iota_L, u[:, 1], 
              psi_iota_s_t, s_scale * psi_iota_s_u * psi_iota_O_U).1;
          }
          eta_d += (psi_iota_rep - psi_iota)[i_k];
        }
        if (random[3]) {
          if (MS) {
            u = to_matrix(normal_rng(zeros_vector(ImR * Sm1), s_scale), 
              ImR, Sm1);
            iota_rep = site_effects(I_r, iota_L, 
              nc ? iota_bar_t[1] * iota_bar_u : iota_bar_u, 
              iota_s_t, u * iota_O_U).3;
          } else {
            u[:, 1] = to_vector(normal_rng(zeros_vector(ImR), iota_bar_t[1]));
            iota_rep[:, 1] = site_effects(I_r, iota_L, u[:, 1], iota_s_t, 
              s_scale * iota_s_u * iota_O_U).1;
          }
          matrix[I, S] iota_new = iota_rep - iota;
          log_mu_d = log_mu;
          j = 0;
          for (ik in 1:IK) {
            int J_ikk = J_ik[ik], i = i_k[ik], o_r = OD_r ? region[i] : 1;
            array[J_ikk] int n = linspaced_int_array(J_ikk, j + 1, j + J_ikk);
            log_mu_d[n] += rep_matrix(iota_new[i], J_ikk);
            for (s in 1:S) {
              log_lik_y[ik, s] = NB ?
                neg_binomial_2_log_lpmf(y[n, s] | log_mu_d[n, s], phi[o_r, s])
                : GP ? geometric_poisson_log_lpmf(y[n, s] | log_mu_d[n, s], 
                    theta[o_r, s])
                  : poisson_log_lpmf(y[n, s] | log_mu_d[n, s]);
            }
            j += J_ikk;
          }
        }
        int ik = 0, ikmi = 0;
        for (i in 1:I) {
          int K_ii = K_i[i], K_im1 = K_ii - 1;
          ik += 1;
          logit_psi = dyn ? alpha_bar[1] + lambda[1] .* eta_d[ik] : eta_d[ik];
          log_psi = log_inv_logit(logit_psi);
          log_alpha[1] = [ log_psi - logit_psi, log_psi ];
          for (s in 1:S) {
            Omega[1, 1, s] = Q[ik, s] ? negative_infinity() : log_alpha[1, 1, s];
          }
          Omega[1, 2] = log_alpha[1, 2] + log_lik_y[ik];
          for (k in 2:K_ii) {
            int ikm1 = ik, km1 = k - 1;
            ik += 1;
            ikmi += 1;
            log_q[1] = alpha_bar[2] + lambda[2] .* eta_d[ik];
            log_q[2] = alpha_bar[3] - lambda[3] .* eta_d[ik];
            for (s in 1:S) {
              log_P[km1, s] = log_matrix_exp(log_q[:, s], tau[ikmi]);
              log_alpha[k, :, s] = Q[ikm1, s] ? 
                Omega[km1, 2, s] + log_P[km1, s, 2]'
                : log_prod_exp(log_P[km1, s]', Omega[km1, :, s]);
              Omega[k, :, s] = log_alpha[k, :, s];
              if (Q[ik, s]) {
                Omega[k, 1, s] = negative_infinity();
              }
            }
            Omega[k, 2] += log_lik_y[ik];
          }
          for (s in 1:S) {
            log_lik_d[d, s, i] = Q[ik, s] ? Omega[K_ii, 2, s] 
              : log_sum_exp(Omega[K_ii, :, s]);
            if (dyn) {
              log_lik_ik_d[d, s, ik] = K_ii == 1 ? log_lik_d[d, s, i] 
                : log_lik_d[d, s, i] - log_sum_exp(log_alpha[K_ii, :, s]);
            }
          }
          if (K_ii > 1) {
            log_beta = rep_matrix(0, 2, S);
            for (k in reverse(linspaced_int_array(K_im1, 1, K_im1))) {
              int ikp1 = ik;
              ik -= 1;
              for (s in 1:S) {
                log_beta[:, s] = Q[ikp1, s] ? 
                  log_P[k, s, :, 2] + log_lik_y[ikp1, s] + log_beta[2, s]
                  : log_prod_exp(log_P[k, s], 
                      [0., log_lik_y[ikp1, s]]' + log_beta[:, s]);
                log_lik_ik_d[d, s, ik] = log_lik_d[d, s, i] - log_sum_exp(
                  log_alpha[k, :, s] + log_beta[:, s]);
              }
            }
            ik += K_im1;
          }
        }
      }

      // average log likelihood over draws
      log_lik = rep_matrix(-log_D, S, I);
      for (i in 1:I) {
        for (s in 1:S) {
          log_lik[s, i] += log_sum_exp(log_lik_d[:, s, i]);
        }
      }
      if (dyn) {
        log_lik_ik = rep_matrix(-log_D, S, IK);
        for (ik in 1:IK) {
          for (s in 1:S) {
            log_lik_ik[s, ik] += log_sum_exp(log_lik_ik_d[:, s, ik]);
          }
        }
      }
    }
  }
}
