// Dirichlet-multinomial hut-trial model, MULTI-SITE seasonal version.
//
// S sites (trials), each a year-long trial of the same species with a single deployment.
//
//   SITE-SPECIFIC (estimated separately for each site, independent priors):
//     * the seasonal probability of being a would-be biter,
//         logit(pi_{s,t}) = alpha0[s] + h[s,1] sin(w t) + h[s,2] cos(w t) + h[s,3] sin(2 w t) + h[s,4] cos(2 w t),
//       w = 2*pi/365.25, t = days since that site's deployment;
//     * the background hazards nu_u[s] (before average feeding time) and nu_f[s] (after).
//
//   SHARED ACROSS SITES (one value, informed by the treatment arms of every site):
//     * the intervention effects: repellence mu_R, killing before feeding mu_K, killing after feeding mu_M,
//       and deterrence delta, each a Hill decay (peak f0, residual eps at T_ref, shape n) of time since deployment;
//     * the Dirichlet-multinomial precision phi and the deterrence overdispersion rho_delta.
//
// Outcome probabilities for hut-row j at site s = site[j] (control rows: mu_R = mu_K = mu_M = 0):
//   A  = 1 - (1-nu_u[s])*(1-mu_K),   hF = 1 - (1-nu_f[s])*(1-mu_M)
//   p[alive,unfed] = (1-A)*(1-hF) * ((1-pi) + pi*mu_R)
//   p[dead, unfed] = A + (1-A)*hF * ((1-pi) + pi*mu_R)
//   p[dead, fed]   = pi*(1-mu_R)*(1-A)*hF
//   p[alive,fed]   = pi*(1-mu_R)*(1-A)*(1-hF)
//
// Because the effect parameters are shared, the model assumes the product acts identically at every site as a
// function of time since deployment. Site differences in mosquito behaviour and baseline survival are absorbed by
// pi, nu_u and nu_f; anything else that differs by site (e.g. different decay shapes) is not allowed for here.
//
// `time` is days since the deployment AT THAT ROW'S SITE (one continuous clock per site) and must be a real
// number for control rows too: it drives the Hill decays in treatment rows and the seasonal pi in all rows.
// Deterrence groups (matched trial-nights) are nested in sites, so they need no site index of their own.
//
// There is deliberately no variable called `pi` so the built-in pi() can be used.

functions {
  // Hill / log-logistic decay parametrised by the residual fraction eps remaining at t = T_ref.
  real hill_decay_eps(real t, real f0, real eps, real n, real T_ref) {
    real rho = 1 / eps - 1;
    return f0 / (1 + rho * pow(fmax(t, 0) / T_ref, n));
  }
}
data {
  int<lower=1> S;                        // number of sites (trials)

  // ---- within-hut compositional data (one row per hut-night) ----
  int<lower=1> J;
  array[J, 4] int<lower=0> y;            // [ ,1]=alive&unfed [ ,2]=dead&unfed [ ,3]=dead&fed [ ,4]=alive&fed
  array[J] int<lower=0, upper=1> arm;    // 0 = control, 1 = treatment
  array[J] int<lower=1, upper=S> site;   // site of each row
  vector<lower=0>[J] time;               // days since deployment at that row's site (needed for ALL rows)

  // ---- deterrence (entry) data, aggregated to matched site-trial-night level ----
  int<lower=1> K;                        // number of matched trial-nights across all sites
  array[K] int<lower=0> Tcatch;          // total catch summed across treatment huts, trial-night k
  array[K] int<lower=0> Ccatch;          // total catch summed across control huts, trial-night k
  vector<lower=0>[K] time_det;           // days since deployment for trial-night k
  vector[K] log_hut_ratio;               // log(n_treatment_huts / n_control_huts) that night; 0 if balanced

  // ---- link from each hut-row to its trial-night deterrence group (for generated quantities) ----
  array[J] int<lower=1, upper=K> det_idx;

  real<lower=0> T_ref;                   // reference time anchoring eps (days since deployment), e.g. 40

  // Calendar day of year (Jan 1 = 1) of each site's deployment date, i.e. of time = 0 at that site.
  // Only used to express generated quantities on the calendar axis; it does not affect the fit.
  vector<lower=0>[S] origin_cal_day;
}
transformed data {
  real w = 2 * pi() / 365.25;            // fundamental seasonal frequency (radians per day)

  // Prior sd for the harmonic coefficients [sin1, cos1, sin2, cos2] on the logit scale.
  vector[4] h_sd = [1, 1, 0.5, 0.5]';

  // Fourier design matrix for each hut-row (time = days since that site's deployment)
  matrix[J, 4] Xs;
  for (j in 1:J) {
    Xs[j, 1] = sin(w * time[j]);
    Xs[j, 2] = cos(w * time[j]);
    Xs[j, 3] = sin(2 * w * time[j]);
    Xs[j, 4] = cos(2 * w * time[j]);
  }

  // Rotation angles converting each site's (h1,h2) and (h3,h4) to the calendar-day origin
  vector[S] ang1 = w * origin_cal_day;
  vector[S] ang2 = 2 * w * origin_cal_day;
}
parameters {
  // ---- site-specific ----
  vector[S] alpha0;                          // annual-mean level of pi_t (logit), per site
  array[S] vector[4] beta_pi;                  // [sin1, cos1, sin2, cos2] harmonic coefficients, per site
  vector<lower=0, upper=1>[S] nu_u;      // background hazard before average feeding time, per site
  vector<lower=0, upper=1>[S] nu_f;      // background hazard after average feeding time, per site

  // ---- shared across sites: treatment-arm intervention hazards (peak f0, residual eps at T_ref, shape n) ----
  real<lower=0, upper=1> R0; real<lower=0, upper=1> eps_R; real<lower=0> nR;   // mu_R: repelled before feeding
  real<lower=0, upper=1> K0; real<lower=0, upper=1> eps_K; real<lower=1> nK;   // mu_K: killed before feeding
  real<lower=0, upper=1> M0; real<lower=0, upper=1> eps_M; real<lower=0> nM;   // mu_M: killed after feeding

  real<lower=0> phi;                     // shared Dirichlet-multinomial precision

  // Deterrence (shared): control arm is the delta == 0 reference by construction
  real<lower=0, upper=1> delta0; real<lower=0, upper=1> eps_d; real<lower=0> nd;
  real<lower=0, upper=1> rho_delta;      // overdispersion, ICC scale, for the deterrence beta-binomial
}
transformed parameters {
  real<lower=0> phi_delta = (1 - rho_delta) / rho_delta;
}
model {
  // ---- priors: site-specific block (same prior for every site, independent across sites) ----
  alpha0 ~ normal(0, 1.5);
  for (s in 1:S) beta_pi[s] ~ normal(0, h_sd);
  nu_u ~ beta(1, 1);
  nu_f ~ beta(1, 1);

  // ---- priors: shared intervention parameters (carried over from the single-site models) ----
  R0 ~ beta(1, 1); nR ~ lognormal(log(2), 0.7);
  K0 ~ beta(3, 17); nK ~ lognormal(log(2), 0.5);
  M0 ~ beta(3, 197); nM ~ lognormal(log(2), 0.5);
  delta0 ~ beta(1, 1); nd ~ lognormal(log(2), 0.7);

  eps_R ~ beta(1, 199);
  eps_K ~ beta(1, 99);
  eps_M ~ beta(1, 10);
  eps_d ~ beta(1, 199);

  phi ~ gamma(2, 0.1);
  rho_delta ~ beta(2, 5);

  // ---- within-hut compositional likelihood (Dirichlet-multinomial) ----
  for (j in 1:J) {
    int s = site[j];
    real pi_j = inv_logit(alpha0[s] + Xs[j] * beta_pi[s]);        // site-specific seasonal pi at this row's time

    real muR_j; real muK_j; real muM_j;
    if (arm[j] == 1) {
      muR_j = hill_decay_eps(time[j], R0, eps_R, nR, T_ref);
      muK_j = hill_decay_eps(time[j], K0, eps_K, nK, T_ref);
      muM_j = hill_decay_eps(time[j], M0, eps_M, nM, T_ref);
    } else {
      muR_j = 0; muK_j = 0; muM_j = 0;    // structural constraint: mu_R = mu_K = mu_M = 0 in control
    }

    real A  = 1 - (1 - nu_u[s]) * (1 - muK_j);
    real hF = 1 - (1 - nu_f[s]) * (1 - muM_j);

    vector[4] p;
    p[1] = (1 - A) * (1 - hF) * ((1 - pi_j) + pi_j * muR_j);          // alive, unfed
    p[2] = A + (1 - A) * hF * ((1 - pi_j) + pi_j * muR_j);            // dead,  unfed
    p[3] = pi_j * (1 - muR_j) * (1 - A) * hF;                         // dead,  fed
    p[4] = pi_j * (1 - muR_j) * (1 - A) * (1 - hF);                   // alive, fed

    y[j] ~ dirichlet_multinomial(p * phi);
  }

  // ---- deterrence (entry) likelihood, on matched trial-night totals; parameters shared across sites ----
  for (k in 1:K) {
    real delta_k = hill_decay_eps(time_det[k], delta0, eps_d, nd, T_ref);
    real ratio_k = (1 - delta_k) * exp(log_hut_ratio[k]);
    real p_k     = ratio_k / (1 + ratio_k);
    int total_k  = Tcatch[k] + Ccatch[k];
    Tcatch[k] ~ beta_binomial(total_k, p_k * phi_delta, (1 - p_k) * phi_delta);
  }
}
generated quantities {
  // ---- seasonal curve per site on a 365-day CALENDAR grid (day 1 = Jan 1) ----
  // Calendar day d at site s corresponds to time t = d - origin_cal_day[s] (sin/cos are periodic).
  array[S] vector[365] pi_season;
  vector[S] pi_annual_mean;
  vector[S] pi_min;
  vector[S] pi_max;
  vector[S] pi_amplitude;
  array[S] int pi_peak_day;
  array[S] int pi_trough_day;
  vector[S] amp_harmonic1;
  vector[S] amp_harmonic2;
  array[S] vector[4] h_cal;              // coefficients re-expressed on the calendar-day origin, per site

  for (s in 1:S) {
    for (d in 1:365) {
      real t_d = d - origin_cal_day[s];
      pi_season[s][d] = inv_logit(alpha0[s] + beta_pi[s][1] * sin(w * t_d) + beta_pi[s][2] * cos(w * t_d)
                                        + beta_pi[s][3] * sin(2 * w * t_d) + beta_pi[s][4] * cos(2 * w * t_d));
    }
    pi_annual_mean[s] = mean(pi_season[s]);
    pi_min[s] = min(pi_season[s]);
    pi_max[s] = max(pi_season[s]);
    pi_amplitude[s] = pi_max[s] - pi_min[s];
    pi_peak_day[s] = 1;
    pi_trough_day[s] = 1;
    for (d in 2:365) {
      if (pi_season[s][d] > pi_season[s][pi_peak_day[s]]) pi_peak_day[s] = d;
      if (pi_season[s][d] < pi_season[s][pi_trough_day[s]]) pi_trough_day[s] = d;
    }
    amp_harmonic1[s] = sqrt(square(beta_pi[s][1]) + square(beta_pi[s][2]));
    amp_harmonic2[s] = sqrt(square(beta_pi[s][3]) + square(beta_pi[s][4]));

    h_cal[s][1] = beta_pi[s][1] * cos(ang1[s]) + beta_pi[s][2] * sin(ang1[s]);
    h_cal[s][2] = beta_pi[s][2] * cos(ang1[s]) - beta_pi[s][1] * sin(ang1[s]);
    h_cal[s][3] = beta_pi[s][3] * cos(ang2[s]) + beta_pi[s][4] * sin(ang2[s]);
    h_cal[s][4] = beta_pi[s][4] * cos(ang2[s]) - beta_pi[s][3] * sin(ang2[s]);
  }

  // ---- deterrence by days since deployment (shared) ----
  vector[K] delta;
  for (k in 1:K) delta[k] = hill_decay_eps(time_det[k], delta0, eps_d, nd, T_ref);

  // Fully unconditional-on-entry outcome probabilities per hut-row, folding in site-specific pi_t and nu and
  // the shared deterrence.
  vector[J] pi_grid;
  vector[J] p_unfed_alive_uncond;
  vector[J] p_unfed_dead_uncond;
  vector[J] p_fed_dead_uncond;
  vector[J] p_fed_alive_uncond;
  vector[J] p_deterred_uncond;

  for (j in 1:J) {
    int s = site[j];
    pi_grid[j] = inv_logit(alpha0[s] + Xs[j] * beta_pi[s]);

    real muR_j; real muK_j; real muM_j;
    if (arm[j] == 1) {
      muR_j = hill_decay_eps(time[j], R0, eps_R, nR, T_ref);
      muK_j = hill_decay_eps(time[j], K0, eps_K, nK, T_ref);
      muM_j = hill_decay_eps(time[j], M0, eps_M, nM, T_ref);
    } else {
      muR_j = 0; muK_j = 0; muM_j = 0;
    }

    real A  = 1 - (1 - nu_u[s]) * (1 - muK_j);
    real hF = 1 - (1 - nu_f[s]) * (1 - muM_j);
    real one_minus_delta = (arm[j] == 0) ? 1.0 : (1 - delta[det_idx[j]]);

    real p1 = (1 - A) * (1 - hF) * ((1 - pi_grid[j]) + pi_grid[j] * muR_j);
    real p2 = A + (1 - A) * hF * ((1 - pi_grid[j]) + pi_grid[j] * muR_j);
    real p3 = pi_grid[j] * (1 - muR_j) * (1 - A) * hF;
    real p4 = pi_grid[j] * (1 - muR_j) * (1 - A) * (1 - hF);

    p_unfed_alive_uncond[j] = one_minus_delta * p1;
    p_unfed_dead_uncond[j]  = one_minus_delta * p2;
    p_fed_dead_uncond[j]    = one_minus_delta * p3;
    p_fed_alive_uncond[j]   = one_minus_delta * p4;
    p_deterred_uncond[j]    = 1 - one_minus_delta;
  }
}
