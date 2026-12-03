# Data preparation for the MULTI-SITE seasonal model, dirichlet_multinomial_hill_eps_seasonal_multisite_model.stan.
#
# Each site (trial) has ONE deployment, so Time = days since that site's deployment is one continuous clock within
# the site. The same Time drives BOTH the Hill decays (treatment rows) and the site's seasonal pi_t (all rows), so
# Time must be filled in for CONTROL rows too. Where Time is missing it is derived from Date and the site's
# deployment date. The deployment date of each site is inferred as Date - Time (unless supplied) and is used only
# to give origin_cal_day (day of year at Time = 0), which puts the seasonal curve on a calendar axis.
#
# Deterrence is matched by trial-NIGHT within site (Site x HutTrial x Date); both arms must be present that night.
#
# raw: one row per hut-night, columns
#   Site (any label), HutTrial, Hut, Treatment (0 control / 1 treatment), Date (class Date),
#   Time (days since that site's deployment; may be NA for control rows, then derived from Date),
#   au, du, df, f
#
# Returns the Stan data list. The site labels in index order are kept as attr(result, "site_levels").
#
# Requires: dplyr, tidyr

library(dplyr)
library(tidyr)

prepare_stan_data_multisite <- function(raw, T_ref = 400, deploy_dates = NULL) {

  stopifnot(inherits(raw$Date, "Date"), "Site" %in% names(raw))

  site_levels <- sort(unique(as.character(raw$Site)))
  raw <- raw %>% mutate(Site = factor(as.character(Site), levels = site_levels),
                        site_id = as.integer(Site))
  S <- length(site_levels)

  # ---- deployment date per site (Time = 0). Inferred from rows that have Time unless supplied ----
  if (is.null(deploy_dates)) {
    deploy_dates <- as.Date(rep(NA, S)); names(deploy_dates) <- site_levels
    for (s in seq_len(S)) {
      rs <- raw[raw$site_id == s & !is.na(raw$Time), ]
      if (nrow(rs) == 0) stop("Time is NA for every row of site ", site_levels[s], "; supply deploy_dates.")
      implied <- rs$Date - rs$Time
      if (length(unique(implied)) > 1) {
        warning("Site ", site_levels[s], ": Date - Time is not constant, so Time is not one clock from a single ",
                "deployment. The seasonal term assumes a single, continuous Time within each site.")
      }
      deploy_dates[s] <- min(implied)
    }
  } else {
    stopifnot(length(deploy_dates) == S)
    if (!is.null(names(deploy_dates))) deploy_dates <- deploy_dates[site_levels]
  }
  origin_cal_day <- as.integer(format(deploy_dates, "%j"))   # day of year at Time = 0, per site (Jan 1 = 1)

  raw <- raw %>%
    mutate(
      N = au + du + df + f,
      Time = ifelse(is.na(Time), as.numeric(Date - deploy_dates[site_id]), Time)
    )

  # ---- deterrence aggregation: total catch, hut count and deployment age per (site, trial, night, arm) ----
  agg <- raw %>%
    group_by(Site, HutTrial, Date, Treatment) %>%
    summarise(
      total_catch = sum(N),
      n_huts      = n_distinct(Hut),
      time_dep    = mean(Time),
      time_dep_sd = ifelse(n() > 1, sd(Time), 0),
      .groups = "drop"
    )

  det <- agg %>%
    pivot_wider(
      names_from = Treatment,
      values_from = c(total_catch, n_huts, time_dep, time_dep_sd),
      names_glue = "{.value}_{Treatment}"
    ) %>%
    filter(!is.na(total_catch_0), !is.na(total_catch_1)) %>%
    mutate(
      log_hut_ratio = log(n_huts_1 / n_huts_0),
      k = row_number()
    )

  if (nrow(det) == 0) {
    stop("No trial-nights have both arms present -- check Treatment coding and grouping keys.")
  }
  if (any(det$time_dep_sd_1 > 0, na.rm = TRUE)) {
    warning(
      "Treatment huts on the same night have different days-since-deployment; ",
      "time_det uses their mean. Check whether huts in one trial carry different deployments."
    )
  }

  # ---- link each raw hut-row to its (site, trial, night) deterrence group ----
  raw <- raw %>%
    left_join(det %>% select(Site, HutTrial, Date, k), by = c("Site", "HutTrial", "Date"))

  if (any(is.na(raw$k))) {
    warning(
      "Some hut-rows have no matched deterrence group (their night lacks one arm) ",
      "and were dropped from the compositional data to keep det_idx valid."
    )
    raw <- raw %>% filter(!is.na(k))
  }

  # a site that lost all its rows would silently break the site index
  if (length(unique(raw$site_id)) < S) stop("At least one site has no usable rows after matching.")

  out <- list(
    S = S,

    J = nrow(raw),
    y = as.matrix(raw[, c("au", "du", "df", "f")]),
    arm = raw$Treatment,
    site = raw$site_id,
    time = raw$Time,          # days since the site's deployment -> Hill decays (treatment rows) AND seasonal pi_t

    K = nrow(det),
    Tcatch = det$total_catch_1,
    Ccatch = det$total_catch_0,
    time_det = det$time_dep_1,
    log_hut_ratio = det$log_hut_ratio,

    det_idx = raw$k,

    T_ref = T_ref,
    origin_cal_day = as.array(origin_cal_day)   # per site; only used to report on the calendar axis
  )
  attr(out, "site_levels") <- site_levels
  out
}

# Example usage:
# raw <- read.csv("hut_trials_two_sites.csv"); raw$Date <- as.Date(raw$Date)
# stan_data <- prepare_stan_data_multisite(raw)
# attr(stan_data, "site_levels")      # which site is index 1, 2, ...
# library(cmdstanr)
# mod <- cmdstan_model("dirichlet_multinomial_hill_eps_seasonal_multisite_model.stan")
# fit <- mod$sample(data = stan_data, chains = 4, iter_warmup = 1000, iter_sampling = 1000, seed = 1,
#                   init = function() list(nK = 8, nM = 4, nR = 3, nd = 3))
# fit$summary(c("a0", "nu_u", "nu_f", "pi_annual_mean", "pi_amplitude", "pi_peak_day", "pi_trough_day"))


library(dplyr)
library(tidyr)


dtaMS = read.csv("C:/Users/esherrar/Documents/RProjects/spatial-emanators_1/data/KE_EHT_Guardian_Trial_Data-18112026.csv", header = TRUE)
dtaMS$date2 = lubridate::ymd(dtaMS$date_of_collection)
dtaMS <- dtaMS[order(dtaMS$date2), ]   # ensure sorted by date
dtaMS$time_index <- as.integer(dtaMS$date2 - min(dtaMS$date2)) + 1

for(i in 1:nrow(dtaMS)){
  dtaMS$total[i] = dtaMS$tot_fun_fed_alive[i] + dtaMS$tot_fun_fed_dead[i] +
    dtaMS$tot_fun_unfed_dead[i] + dtaMS$tot_fun_unfed_alive[i]
}

dtaMS$Treatment = ifelse(dtaMS$study_arm == "Control", 0, 1)
dtaMS <- dtaMS[order(dtaMS$Treatment,
                     dtaMS$time_index), ]

# sum(dtaMS$total[dtaMS$trap == "window_exit_trap" & dtaMS$Treatment == 1])/
# sum(dtaMS$total[dtaMS$Treatment == 1])

real_hill = data.frame(#HutTrial = rep(2, nrow(dtaMS)),
                       Site = rep(2, nrow(dtaMS)),
                       Date = dtaMS$date2,
                       HutTrial = dtaMS$hut_id,
                       Treatment = dtaMS$Treatment,
                       Time = dtaMS$time_index,
                       au = dtaMS$tot_fun_unfed_alive,
                       du = dtaMS$tot_fun_unfed_dead,
                       df = dtaMS$tot_fun_fed_dead,
                       f = dtaMS$tot_fun_fed_alive)
real_hill$total = real_hill$au + real_hill$df + real_hill$du + real_hill$f

summarised_data <- real_hill %>%
  group_by(Site, Date, HutTrial, Treatment, Time) %>%
  summarise(
    au = sum(au, na.rm = TRUE),
    du = sum(du, na.rm = TRUE),
    df = sum(df, na.rm = TRUE),
    f = sum(f, na.rm = TRUE),
    total = sum(total, na.rm = TRUE),
    .groups = "drop"
  )

### And with funestus from Tanzania
library(dplyr)


dtaMST = readxl::read_excel("C:/Users/esherrar/Documents/RProjects/spatial-emanators_1/data/Guardian_Sarah_2022.xlsx", sheet = "hut study")
dtaMST$date2 = lubridate::ymd(dtaMST$date)
dtaMST <- dtaMST[order(dtaMST$date2), ]   # ensure sorted by date
dtaMST$time_index <- as.integer(dtaMST$date2 - min(dtaMST$date2)) + 1

for(i in 1:nrow(dtaMST)){
  dtaMST$total[i] = dtaMST$`unfed alive 24`[i] + dtaMST$`fed alive 24`[i] +
    dtaMST$`unfed dead 24`[i] + dtaMST$`fed dead 24`[i]
}

dtaMST$Treatment = ifelse(dtaMST$treatment == "Control", 0, 1)
dtaMST <- dtaMST[order(dtaMST$Treatment,
                     dtaMST$time_index,
                     dtaMST$species), ]

dtaMST = subset(dtaMST, dtaMST$species == "funestus")

real_hillT = data.frame(#HutTrial = rep(1, nrow(dtaMST)),
                        Site = rep(1, nrow(dtaMST)),
                        Date = dtaMST$date2,
                        HutTrial = dtaMST$hut,
                        Treatment = dtaMST$Treatment,
                        Time = dtaMST$time_index,
                        au = dtaMST$`unfed alive 24`,
                        du = dtaMST$`unfed dead 24`,
                        df = dtaMST$`fed dead 24`,
                        f = dtaMST$`fed alive 24`)
real_hillT$total = real_hillT$au + real_hillT$df + real_hillT$du + real_hillT$f

summarised_dataT <- real_hillT %>%
  group_by(Site, Date, HutTrial, Treatment, Time) %>%
  summarise(
    au = sum(au, na.rm = TRUE),
    du = sum(du, na.rm = TRUE),
    df = sum(df, na.rm = TRUE),
    f = sum(f, na.rm = TRUE),
    total = sum(total, na.rm = TRUE),
    .groups = "drop"
  )

new_dataset <- bind_rows(
  summarised_dataT %>% mutate(Hut = as.character(Hut)), ## Tanzania funestus
  summarised_data %>% mutate(Hut = as.character(Hut))   ## Kenyan funestus
)


stan_data_hill <- prepare_stan_data_multisite(new_dataset, T_ref = 400)


#
# ?install_cmdstan() 
library(cmdstanr)
mod_hill_eps <- cmdstan_model("stan_code/dirichlet_multinomial_hill_eps_seasonal_multisite_model.stan")
fit_hill_eps <- mod_hill_eps$sample(data = stan_data_hill, chains = 4, iter_warmup = 1000, iter_sampling = 1000, seed = 1, parallel_chains = 4)

## And interrogate the results
pars <- c("a0", "",
          "h",
          "nu_u", "nu_f",
          "R0", "eps_R", "nR",
          "K0", "eps_K", "nK",
          "M0", "eps_M", "nM",
          "phi",
          "delta0", "eps_d", "nd",
          "rho_delta")

fit_hill_eps$summary(variables = pars)

bayesplot::mcmc_trace(fit_hill_eps$draws(pars))

draws_hill_eps <- fit_hill_eps$draws(format = "df", variables = pars)


### What do these values mean in practice?
### Generate mosquito outcomes

time = 1:400
trt = c(0,1)

hill_eps <- function(f0, T_ref, n, t, eps){
  rho <- 1/eps - 1
  return(f0 / (1 + rho * (t / T_ref)^n))
}

p_R = p_K = p_M = p_det = array(dim = c(nrow(draws_hill_eps),length(time)))

for(t in 1:length(time)){
  for(i in 1:nrow(draws_hill_eps)){
    p_R[i,t] <- hill_eps(draws_hill_eps$R0[i],stan_data_hill$T_ref[1], draws_hill_eps$nR[i], t, draws_hill_eps$eps_R[i])
    p_K[i,t] <- hill_eps(draws_hill_eps$K0[i], stan_data_hill$T_ref[1], draws_hill_eps$nK[i], t, draws_hill_eps$eps_K[i])
    p_M[i,t] <- hill_eps(draws_hill_eps$M0[i], stan_data_hill$T_ref[1], draws_hill_eps$nM[i], t, draws_hill_eps$eps_M[i])
    p_det[i,t] <- hill_eps(draws_hill_eps$delta0[i], stan_data_hill$T_ref[1], draws_hill_eps$nd[i], t, draws_hill_eps$eps_d[i])
  }
}

# Seasonal biting probability: draws x time matrix
p_pi <- seasonal_pi(draws_hill_eps$`a0[1]`,
                    as.data.frame(draws_hill_eps)[, paste0("beta_pi[", seq_len(2 * n_harmonics), "]")],
                    time, period, n_harmonics)

p_A <- 1 - (1 - draws_hill_eps$nu_u) * (1 - p_K)
p_hF <- 1 - (1 - draws_hill_eps$nu_f) * (1 - p_M)

# Full model with SE impacts deterrence
one_minus_delta = (1 - p_det)
prop_control = 1/(1 + (1 - p_det))
prop_trt = 1 - prop_control

# Full model with SE impacts
prob_outcome_au = (1 - p_A) * (1 - p_hF) * ((1 - p_pi) + p_pi * p_R)
prob_outcome_du = p_A + (1 - p_A) * p_hF * ((1 - p_pi) + p_pi * p_R)
prob_outcome_df = p_pi * (1 - p_R) * (1 - p_A) * p_hF
prob_outcome_f = p_pi * (1 - p_R) * (1 - p_A) * (1 - p_hF)

plot(p_pi[1,] ~ c(1:400), type = "l",
     col = "blue", ylim = c(0,1))
rr = sample(1:4000, 1000, replace = FALSE)
for(i in 1:1000){
  lines(p_pi[rr[i],] ~ c(1:400),
        col = adegenet::transp(col = "blue",
                               alpha = 0.2)
  )}
# Simplified model without SE impacts -- now varies through time with pi(t)
prob_outcome_au_c = (1 - draws_hill_eps$nu_u) * (1 - draws_hill_eps$nu_f) * (1 - p_pi)
prob_outcome_du_c = draws_hill_eps$nu_u + (1 - draws_hill_eps$nu_u) * draws_hill_eps$nu_f * (1 - p_pi)
prob_outcome_df_c = p_pi * (1 - draws_hill_eps$nu_u) * draws_hill_eps$nu_f
prob_outcome_f_c = p_pi * (1 - draws_hill_eps$nu_u) * (1 - draws_hill_eps$nu_f)

quantile(prob_outcome_au[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_du[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_df[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_f[,1], c(0.025,0.5,0.975))

quantile(prob_outcome_au_c[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_du_c[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_df_c[,1], c(0.025,0.5,0.975))
quantile(prob_outcome_f_c[,1], c(0.025,0.5,0.975))

# Get data in plotable format
# hut_outcomes_hill <- data.frame(stan_data_hill$y,
#                                 time = stan_data_hill$time,
#                                 arm = stan_data_hill$arm,
#                                 n = rowSums(stan_data_hill$y))

hut_outcomes_hill <- data.frame(
  stan_data_hill$y,
  time = stan_data_hill$time,
  arm = stan_data_hill$arm,
  HutTrial = factor(
    new_dataset$HutTrial,
    levels = c(1, 2),
    labels = c("Tanzania", "Kenya")
  ),
  n = rowSums(stan_data_hill$y)
)

library(ggplot2)
# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

mechanism_cols <- c(
  "deterrence"  = "#4C78A8",
  "repellence"  = "#59A14F",
  "kill before" = "#E15759",
  "kill after"  = "#F28E2B",
  "survive"     = "#B07AA1"
)

matrix_long <- function(mat, mechanism, row_name, arm, time) {
  
  tibble::as_tibble(mat) |>
    dplyr::mutate(draw = dplyr::row_number()) |>
    tidyr::pivot_longer(
      cols = -draw,
      names_to = "time_idx",
      values_to = "value"
    ) |>
    dplyr::mutate(
      time = time[as.integer(gsub("V", "", time_idx))],
      row = row_name,
      mechanism = mechanism,
      arm = arm
    ) |>
    dplyr::select(
      draw, time, row, mechanism, arm, value
    )
}


n_draws <- nrow(p_det)
n_time  <- ncol(p_det)


# ------------------------------------------------------------
# Derived SE probabilities
# ------------------------------------------------------------

mu_det <- p_det
mu_R   <- p_R
mu_K   <- p_K
mu_M   <- p_M

rSe = mu_det + (1 - mu_det) * (1 - mu_K) * mu_R * (1-mu_M) #: mosquitos must survive in order to be counted as repeating.
dSe = (1 - mu_det) * (mu_K + (1-mu_K) * mu_R * mu_M) #: mosquitos that are repelled can also die without feeding
bSe = 1 - rSe - dSe #

## Given a mosquito has bitten:
sSe = 1 - mu_M 

# rSE <- mu_det + (1 - mu_det) * mu_R 
# dSE <- (1 - mu_det) * mu_K 
# bSE <- 1 - rSE - dSE 

prob_kill_after <- bSe * mu_M 
prob_survive <- bSe * sSe

prob_in_hut_repel <- (1 - mu_K) * mu_R * (1-mu_M)
prob_in_hut_die_before <- (mu_K + (1-mu_K) * mu_R * mu_M)
prob_in_hut_feed <- 1 - prob_in_hut_repel - prob_in_hut_die_before
prob_in_hut_feed_die <- prob_in_hut_feed * mu_M
prob_in_hut_feed_survive <- prob_in_hut_feed * (1 - mu_M)
prob_deterred_from_entering <- mu_det

summaries_of_effects_f = function(x){
  d1 = mean(x)
  d2 = as.numeric(quantile(x, c(0.025,0.975)))
  return(c(d1,d2))
}

summaries_of_effects_f(prob_deterred_from_entering[,1])
summaries_of_effects_f(prob_in_hut_die_before[,1])
summaries_of_effects_f(prob_in_hut_feed_die[,1])
summaries_of_effects_f(prob_in_hut_repel[,1])
summaries_of_effects_f(prob_in_hut_feed_survive[,1])
summaries_of_effects_f(mu_det[,1])


# ------------------------------------------------------------
# PLACEBO
# ------------------------------------------------------------

placebo_plot <- dplyr::bind_rows(
  
  matrix_long(
    prop_control,
    "deterrence",
    "Placebo",
    0,
    time
  ),
  
  matrix_long(
    prob_outcome_au_c,
    "repellence",
    "Placebo",
    0,
    time
  ),
  
  matrix_long(
    prob_outcome_du_c,
    "kill before",
    "Placebo",
    0,
    time
  ),
  
  matrix_long(
    prob_outcome_df_c,
    "kill after",
    "Placebo",
    0,
    time
  ),
  
  matrix_long(
    prob_outcome_f_c,
    "survive",
    "Placebo",
    0,
    time
  )
)


# ------------------------------------------------------------
# EMANATOR
# ------------------------------------------------------------

emanator_plot <- dplyr::bind_rows(
  
  matrix_long(
    prop_trt,
    "deterrence",
    "Emanator",
    1,
    time
  ),
  
  matrix_long(
    prob_outcome_au,
    "repellence",
    "Emanator",
    1,
    time
  ),
  
  matrix_long(
    prob_outcome_du,
    "kill before",
    "Emanator",
    1,
    time
  ),
  
  matrix_long(
    prob_outcome_df,
    "kill after",
    "Emanator",
    1,
    time
  ),
  
  matrix_long(
    prob_outcome_f,
    "survive",
    "Emanator",
    1,
    time
  )
)


# ------------------------------------------------------------
# MECHANISTIC PROBABILITIES
# ------------------------------------------------------------

probabilities_plot <- dplyr::bind_rows(
  
  matrix_long(
    mu_det,
    "deterrence",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    prob_in_hut_repel,
    "repellence",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    prob_in_hut_die_before,
    "kill before",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    prob_in_hut_feed_die,
    "kill after",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    prob_in_hut_feed_survive,
    "survive",
    "Probabilities",
    NA,
    time
  )
)


quantile(mu_det[,1], c(0.025,0.5,0.975))
mean(mu_det[,1])

quantile(mu_R[,1], c(0.025,0.5,0.975))
mean(mu_R[,1])

quantile(mu_K[,1], c(0.025,0.5,0.975))
mean(mu_K[,1])

quantile(prob_survive[,1], c(0.025,0.5,0.975))
mean(prob_survive[,1])


# ============================================================
# Combine all posterior draws
# ============================================================

plot_draws <- bind_rows(
  placebo_plot,
  emanator_plot,
  probabilities_plot
) |>
  mutate(
    row = factor(
      row,
      levels = c(
        "Placebo",
        "Emanator",
        "Probabilities"
      )
    ),
    mechanism = factor(
      mechanism,
      levels = c(
        "deterrence",
        "repellence",
        "kill before",
        "kill after",
        "survive"
      )
    )
  )


# ============================================================
# Summarise posterior draws
# ============================================================

plot_data <- plot_draws |>
  group_by(
    row,
    mechanism,
    time
  ) |>
  summarise(
    estimate = median(value, na.rm = TRUE),
    lower = quantile(
      value,
      probs = 0.025,
      na.rm = TRUE
    ),
    upper = quantile(
      value,
      probs = 0.975,
      na.rm = TRUE
    ),
    .groups = "drop"
  )


observed_outcomes <- hut_outcomes_hill |>
  group_by(time, arm, HutTrial) |>
  summarise(
    total = sum(n),
    repellence = sum(au),
    `kill before` = sum(du),
    `kill after` = sum(df),
    survive = sum(f),
    .groups = "drop"
  ) |>
  pivot_longer(
    cols = c(
      repellence,
      `kill before`,
      `kill after`,
      survive
    ),
    names_to = "mechanism",
    values_to = "count"
  ) |>
  mutate(
    row = if_else(
      arm == 0,
      "Placebo",
      "Emanator"
    ),
    value = count / total,
    n = total
  ) |>
  select(
    time,
    arm,
    HutTrial,
    row,
    mechanism,
    value,
    n
  )


observed_deterrence <- hut_outcomes_hill |>
  group_by(time, arm, HutTrial) |>
  summarise(
    n = sum(n),
    .groups = "drop"
  ) |>
  group_by(time) |>
  mutate(
    value = n / sum(n)
  ) |>
  ungroup() |>
  mutate(
    row = if_else(
      arm == 0,
      "Placebo",
      "Emanator"
    ),
    mechanism = "deterrence"
  ) |>
  select(
    time,
    arm,
    HutTrial,
    n,
    row,
    mechanism,
    value
  )


observed_plot <- bind_rows(
  observed_deterrence,
  observed_outcomes
) |>
  mutate(
    row = factor(
      row,
      levels = c(
        "Placebo",
        "Emanator"
      )
    ),
    mechanism = factor(
      mechanism,
      levels = c(
        "deterrence",
        "repellence",
        "kill before",
        "kill after",
        "survive"
      )
    )
  )


outcome_labels <- c(
  "deterrence"  = "Location",
  "repellence"  = "Alive and unfed",
  "kill before" = "Dead and unfed",
  "kill after"  = "Dead and fed",
  "survive"     = "Alive and fed"
)

p_outcomes <- ggplot(
  plot_data |>
    filter(row %in% c("Placebo", "Emanator")),
  aes(
    x = time,
    y = estimate,
    colour = mechanism,
    fill = mechanism
  )
) +
  
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.18,
    colour = NA
  ) +
  
  geom_line(
    linewidth = 0.9
  ) +
  
  geom_point(
    data = observed_plot,
    aes(
      x = time,
      y = value,
      size = n,
      shape = HutTrial
    ),
    
    fill = NA,
    colour = "black",
    stroke = 0.7,
    inherit.aes = FALSE
  ) +
  
  scale_shape_manual(
    values = c(
      "Tanzania" = 21,
      "Kenya" = 24
    ),
    name = "Hut trial"
  ) +
  
  guides(
    shape = guide_legend(
      nrow = 1,
      byrow = TRUE
    ),
    colour = "none",
    fill = "none"
  ) +
  
  facet_grid(
    row ~ mechanism,
    labeller = labeller(
      mechanism = outcome_labels
    )
  ) +
  
  scale_colour_manual(values = mechanism_cols) +
  scale_fill_manual(values = mechanism_cols) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  scale_x_continuous(
    breaks = c(1, 60, 120, 180, 240, 300, 360)
  ) +
  
  labs(
    x = NULL,
    y = "Outcomes (%)"
  ) +
  
  theme_classic(base_size = 11) +
  
  theme(
    # Rotate x-axis labels
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    strip.background = element_rect(
      fill = "grey95",
      colour = NA
    ),
    strip.text.x = element_text(
      face = "bold",
      size = 9
    ),
    strip.text.y = element_text(
      face = "bold"
    ),
    panel.spacing = unit(0.7, "lines"),
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

mechanism_labels <- c(
  "deterrence"  = "Deterrence",
  "repellence"  = "Repellence",
  "kill before" = "Dead before feeding",
  "kill after"  = "Dead after feeding",
  "survive"     = "Feeds and survives"
)

p_mechanisms <- ggplot(
  plot_data |>
    filter(row == "Probabilities"),
  aes(
    x = time,
    y = estimate,
    colour = mechanism,
    fill = mechanism
  )
) +
  
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.18,
    colour = NA
  ) +
  
  geom_line(
    linewidth = 0.9
  ) +
  
  facet_grid(
    row ~ mechanism, 
    labeller = labeller( 
      row = c( "Probabilities" = "funestus" ), 
      mechanism = mechanism_labels 
    ) 
  ) +
  
  scale_colour_manual(values = mechanism_cols) +
  scale_fill_manual(values = mechanism_cols) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  scale_x_continuous(
    breaks = c(1, 60, 120, 180, 240, 300, 360)
  ) +
  
  labs(
    x = "Time in days",
    y = "Probabilities (%)"
  ) +
  
  theme_classic(base_size = 11) +
  
  theme(
    # Rotate x-axis labels
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    strip.background = element_rect(
      fill = "grey90",
      colour = NA
    ),
    strip.text.x = element_text(
      face = "bold",
      size = 10
    ),
    strip.text.y = element_text(
      face = "bold"
    ),
    panel.spacing = unit(0.7, "lines"),
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.35
      
    ),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

# ------------------------------------------------------------
# Seasonal biting probability pi(t)
# ------------------------------------------------------------

pi_plot_data <- data.frame(
  time,
  estimate = apply(p_pi, 2, median),
  lower = apply(p_pi, 2, quantile, probs = 0.025),
  upper = apply(p_pi, 2, quantile, probs = 0.975)
)

# Observed control-arm fed fraction per night; its expectation is pi(t) * (1 - nu_u)
observed_control_fed <- hut_outcomes_hill |>
  filter(arm == 0) |>
  group_by(time) |>
  summarise(value = sum(df + f) / sum(n), n = sum(n), .groups = "drop")

p_biting <- ggplot(pi_plot_data, aes(x = time, y = estimate)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey40", alpha = 0.2) +
  geom_line(linewidth = 0.9, colour = "grey20") +
  geom_point(
    data = observed_control_fed,
    aes(x = time, y = value, size = n),
    shape = 21, fill = NA, colour = "black", stroke = 0.7
  ) +
  scale_size_continuous(range = c(1, 5)) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_x_continuous(
    breaks = c(1, 60, 120, 180, 240, 300, 360)
  ) +
  labs(
    x = "Time in days",
    y = "Biting probability (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.35),
    legend.position = "none"
  )

library(patchwork)
graphics.off()
final_plot <- p_outcomes / p_mechanisms + #/ p_biting +
  plot_layout(
    heights = c(2, 1)
  ) +
  plot_annotation( tag_levels = "A" ) 

final_plot

draws <- fit_hill_eps$draws(variables = pars)

summary_results <- posterior::summarise_draws(
  draws,
  mean,
  sd,
  ~ quantile(.x, probs = 0.025),
  ~ quantile(.x, probs = 0.975)
)
