# Data preparation for the MULTI-SITE seasonal model, multinomial_hill_eps_seasonal_multisite.stan.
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
# period = days per seasonal cycle (default 365), n_harmonics = number of Fourier harmonics (default 2), time_grid =
# hut-trial days on which Stan reports pi(t) (default 0, 1, ..., period-1, i.e. exactly one cycle). These are the same
# data names as multinomial_hill_eps_seasonal.stan.
#
# Returns the Stan data list. The site labels in index order are kept as attr(result, "site_levels"), and each site's
# deployment date and its day of year as attr(result, "deploy_dates") / attr(result, "origin_cal_day").
#
# Requires: dplyr, tidyr

library(dplyr)
library(tidyr)

# Fourier design matrix, columns [cos_1, sin_1, cos_2, sin_2, ...].
# Mirrors fourier_basis() in multinomial_hill_eps_seasonal.stan -- keep them in sync.
fourier_basis <- function(t, period, n_harmonics) {
  X <- matrix(0, nrow = length(t), ncol = 2 * n_harmonics)
  for (h in seq_len(n_harmonics)) {
    X[, 2 * h - 1] <- cos(2 * pi * h * t / period)
    X[, 2 * h]     <- sin(2 * pi * h * t / period)
  }
  X
}

# pi(t) for every posterior draw: returns an n_draws x length(t) matrix.
# alpha0: vector of draws; beta_pi: n_draws x (2*n_harmonics) matrix of draws.
seasonal_pi <- function(alpha0, beta_pi, t, period, n_harmonics) {
  X <- fourier_basis(t, period, n_harmonics)
  plogis(alpha0 + as.matrix(beta_pi) %*% t(X))
}


prepare_stan_data_seasonal_multisite <- function(raw, T_ref = 40, deploy_dates = NULL,
                                        period = 365, n_harmonics = 2, time_grid = NULL) {

  stopifnot(inherits(raw$Date, "Date"), "Site" %in% names(raw))

  site_levels <- sort(unique(as.character(raw$Site)))
  raw <- raw %>% mutate(Site = factor(as.character(Site), levels = site_levels),
                        site_id = as.integer(Site))
  S <- length(site_levels)
  if (is.null(time_grid)) time_grid <- seq(0, by = 1, length.out = round(period))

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
      n_huts      = n_distinct(HutTrial),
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

    period = period,
    n_harmonics = n_harmonics,
    N_grid = length(time_grid),
    time_grid = as.array(time_grid)
  )
  # Not Stan data: kept so the plotting helpers can put each site's curve on a calendar axis.
  attr(out, "site_levels") <- site_levels
  attr(out, "deploy_dates") <- deploy_dates
  attr(out, "origin_cal_day") <- origin_cal_day      # day of year at Time = 0, per site (same order as site_levels)
  out
}

# Example usage:
# raw <- read.csv("hut_trials_two_sites.csv"); raw$Date <- as.Date(raw$Date)
# stan_data <- prepare_stan_data_seasonal_multisite(raw)
# attr(stan_data, "site_levels")      # which site is index 1, 2, ...
# library(cmdstanr)
# mod <- cmdstan_model("multinomial_hill_eps_seasonal_multisite.stan")
# fit <- mod$sample(data = stan_data, chains = 4, iter_warmup = 1000, iter_sampling = 1000, seed = 1,
#                   init = function() list(nK = 8, nM = 4, nR = 3, nd = 3))
# fit$summary(c("alpha0", "beta_pi", "nu_u", "nu_f", "pi_mean"))
