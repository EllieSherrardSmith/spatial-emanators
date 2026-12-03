## New code to change for seasonal multisite

source("R/prepare_stan_data_seasonal_multisite.R")  # MULTISITE: prepare_stan_data_seasonal_multisite()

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

# raw: one row per hut-night, columns
#   Site (any label), HutTrial, Hut, Treatment (0 control / 1 treatment), Date (class Date),
#   Time (days since that site's deployment; may be NA for control rows, then derived from Date),
#   au, du, df, f

real_hill = data.frame(#HutTrial = rep(2, nrow(dtaMS)),
  Site = rep("Kenya", nrow(dtaMS)),
  HutTrial = rep(2, nrow(dtaMS)),
  Hut = dtaMS$hut_id,
  Treatment = dtaMS$Treatment,
  Date = dtaMS$date2,
  Time = dtaMS$time_index,
  au = dtaMS$tot_fun_unfed_alive,
  du = dtaMS$tot_fun_unfed_dead,
  df = dtaMS$tot_fun_fed_dead,
  f = dtaMS$tot_fun_fed_alive)
real_hill$total = real_hill$au + real_hill$df + real_hill$du + real_hill$f

summarised_data <- real_hill %>%
  group_by(Site, HutTrial, Hut, Treatment, Date, Time) %>%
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
library(ggplot2)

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

# raw: one row per hut-night, columns
#   Site (any label), HutTrial, Hut, Treatment (0 control / 1 treatment), Date (class Date),
#   Time (days since that site's deployment; may be NA for control rows, then derived from Date),
#   au, du, df, f

real_hillT = data.frame(#HutTrial = rep(1, nrow(dtaMST)),
  Site = rep("Tanzania", nrow(dtaMST)),
  HutTrial = rep(1, nrow(dtaMST)),
  Hut = dtaMST$hut,
  Treatment = dtaMST$Treatment,
  Date = dtaMST$date2,
  Time = dtaMST$time_index,
  au = dtaMST$`unfed alive 24`,
  du = dtaMST$`unfed dead 24`,
  df = dtaMST$`fed dead 24`,
  f = dtaMST$`fed alive 24`)
real_hillT$total = real_hillT$au + real_hillT$df + real_hillT$du + real_hillT$f

summarised_dataT <- real_hillT %>%
  group_by(Site, HutTrial, Hut, Treatment, Date, Time) %>%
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

period      <- 365
n_harmonics <- 2

stan_data_hill <- prepare_stan_data_seasonal_multisite(new_dataset, T_ref = 400,
                                                       period = period, n_harmonics = n_harmonics)

S <- stan_data_hill$S                                  # MULTISITE
site_names <- attr(stan_data_hill, "site_levels")      # MULTISITE: site labels in index order

library(cmdstanr)
mod_hill_eps <- cmdstan_model("stan_code/multinomial_hill_eps_seasonal_multisite.stan")
fit_hill_eps <- mod_hill_eps$sample(data = stan_data_hill, chains = 4, iter_warmup = 1000, iter_sampling = 1000, seed = 1, parallel_chains = 4)

## And interrogate the results
pars <- c("alpha0", "beta_pi", "pi_mean", "nu_u", "nu_f",
          "R0", "eps_R", "nR",
          "K0", "eps_K", "nK",
          "M0", "eps_M", "nM",
          "delta0", "eps_d", "nd", "phi")

bayesplot::mcmc_trace(fit_hill_eps$draws(pars))
draws_hill_eps <- fit_hill_eps$draws(format = "df", variables = pars)
draws_df <- as.data.frame(draws_hill_eps)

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

##### Site specific pi, nu_u, nu_f and outcomes
p_pi <- p_A <- p_hF <- vector("list", S)
prob_outcome_au <- prob_outcome_du <- prob_outcome_df <- prob_outcome_f <- vector("list", S)
prob_outcome_au_c <- prob_outcome_du_c <- prob_outcome_df_c <- prob_outcome_f_c <- vector("list", S)


for (s in 1:S) {
  nu_u <- draws_df[[paste0("nu_u[", s, "]")]]
  nu_f <- draws_df[[paste0("nu_f[", s, "]")]]
  
  # Seasonal biting probability: draws x time matrix
  p_pi[[s]] <- seasonal_pi(draws_df[[paste0("alpha0[", s, "]")]],
                           draws_df[, paste0("beta_pi[", s, ",", seq_len(2 * n_harmonics), "]")],
                           time, period, n_harmonics)
  
  p_A[[s]] <- 1 - (1 - nu_u) * (1 - p_K)
  p_hF[[s]] <- 1 - (1 - nu_f) * (1 - p_M)
  
  # Full model with SE impacts
  prob_outcome_au[[s]] <- (1 - p_A[[s]]) * (1 - p_hF[[s]]) * ((1 - p_pi[[s]]) + p_pi[[s]] * p_R)
  prob_outcome_du[[s]] <- p_A[[s]] + (1 - p_A[[s]]) * p_hF[[s]] * ((1 - p_pi[[s]]) + p_pi[[s]] * p_R)
  prob_outcome_df[[s]] <- p_pi[[s]] * (1 - p_R) * (1 - p_A[[s]]) * p_hF[[s]]
  prob_outcome_f[[s]] <- p_pi[[s]] * (1 - p_R) * (1 - p_A[[s]]) * (1 - p_hF[[s]])
  
  # Simplified model without SE impacts -- now varies through time with pi(t)
  prob_outcome_au_c[[s]] <- (1 - nu_u) * (1 - nu_f) * (1 - p_pi[[s]])
  prob_outcome_du_c[[s]] <- nu_u + (1 - nu_u) * nu_f * (1 - p_pi[[s]])
  prob_outcome_df_c[[s]] <- p_pi[[s]] * (1 - nu_u) * nu_f
  prob_outcome_f_c[[s]] <- p_pi[[s]] * (1 - nu_u) * (1 - nu_f)
}

# Full model with SE impacts deterrence (shared across sites)
prob_deterrence = p_det
one_minus_delta = (1 - p_det)
prop_control = 1/(1 + (1 - p_det))
prop_trt = 1 - prop_control


# Get data in plotable format
hut_outcomes_hill <- data.frame(stan_data_hill$y,
                                site = factor(site_names[stan_data_hill$site], levels = site_names),   # MULTISITE
                                time = stan_data_hill$time,
                                arm = stan_data_hill$arm,
                                n = rowSums(stan_data_hill$y))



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

# ------------------------------------------------------------
# COMBINED PROBABILITIES ACROSS SITES
# ------------------------------------------------------------

# Average site-specific probabilities within each posterior draw
# emanator_plot <- dplyr::bind_rows(
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_au) / S,
#     "repellence",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_du) / S,
#     "kill before",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_df) / S,
#     "kill after",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_f) / S,
#     "survive",
#     "Probabilities",
#     NA,
#     time
#   )
# )

# ------------------------------------------------------------
# Derived SE probabilities
# ------------------------------------------------------------

mu_det <- p_det
mu_R   <- p_R
mu_K   <- p_K
mu_M   <- p_M

prob_in_hut_repel <- (1 - mu_K) * mu_R * (1-mu_M)
prob_in_hut_die_before <- (mu_K + (1-mu_K) * mu_R * mu_M)
prob_in_hut_feed <- 1 - prob_in_hut_repel - prob_in_hut_die_before
prob_in_hut_feed_die <- prob_in_hut_feed * mu_M
prob_in_hut_feed_survive <- prob_in_hut_feed * (1 - mu_M)

rSE <- mu_det + (1 - mu_det) * (1- mu_K) * mu_R * (1-mu_M)
dSE <- (1 - mu_det) * (mu_K + (1-mu_K) * mu_R * mu_M) 
bSE <- 1 - rSE - dSE 

prob_kill_after <- bSE * mu_M 
#
summaries_of_effects_f = function(x){
  d1 = mean(x)
  d2 = as.numeric(quantile(x, c(0.025,0.975)))
  return(c(d1,d2))
}
summaries_of_effects_f(mu_det[1,])
summaries_of_effects_f(prob_in_hut_repel[,1])
summaries_of_effects_f(prob_in_hut_die_before[,1])
summaries_of_effects_f(prob_in_hut_feed_die[,1])
summaries_of_effects_f(prob_in_hut_feed_survive[,1])

sSE <- (1 - mu_M)
prob_survive <- bSE * sSE

n_draws <- nrow(p_det)
n_time  <- ncol(p_det)

######
# ------------------------------------------------------------
# PLACEBO
# ------------------------------------------------------------
# placebo_plot <- dplyr::bind_rows(
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_au_c) / S,
#     "repellence",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_du_c) / S,
#     "kill before",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_df_c) / S,
#     "kill after",
#     "Probabilities",
#     NA,
#     time
#   ),
#   
#   matrix_long(
#     Reduce(`+`, prob_outcome_f_c) / S,
#     "survive",
#     "Probabilities",
#     NA,
#     time
#   )
# )

placebo_plot <- dplyr::bind_rows(lapply(1:S, function(s) {   # MULTISITE: one block per site
  dplyr::bind_rows(

    matrix_long(
      prop_control,
      "deterrence",
      "Placebo",
      0,
      time
    ),

    matrix_long(
      prob_outcome_au_c[[s]],
      "repellence",
      "Placebo",
      0,
      time
    ),

    matrix_long(
      prob_outcome_du_c[[s]],
      "kill before",
      "Placebo",
      0,
      time
    ),

    matrix_long(
      prob_outcome_df_c[[s]],
      "kill after",
      "Placebo",
      0,
      time
    ),

    matrix_long(
      prob_outcome_f_c[[s]],
      "survive",
      "Placebo",
      0,
      time
    )
  ) |>
    dplyr::mutate(site = site_names[s])
}))


# ------------------------------------------------------------
# EMANATOR
# ------------------------------------------------------------

emanator_plot <- dplyr::bind_rows(lapply(1:S, function(s) {   # MULTISITE: one block per site
  dplyr::bind_rows(

    matrix_long(
      prop_trt,
      "deterrence",
      "Emanator",
      1,
      time
    ),

    matrix_long(
      prob_outcome_au[[s]],
      "repellence",
      "Emanator",
      1,
      time
    ),

    matrix_long(
      prob_outcome_du[[s]],
      "kill before",
      "Emanator",
      1,
      time
    ),

    matrix_long(
      prob_outcome_df[[s]],
      "kill after",
      "Emanator",
      1,
      time
    ),

    matrix_long(
      prob_outcome_f[[s]],
      "survive",
      "Emanator",
      1,
      time
    )
  ) |>
    dplyr::mutate(site = site_names[s])
}))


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
    (1- mu_K) * mu_R * (1-mu_M),
    # (prob_outcome_au * (1-mu_det)),
    "repellence",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    # dSE,
    (mu_K + (1-mu_K) * mu_R * mu_M),
    # (prob_outcome_du * (1-mu_det)),
    "kill before",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    # prob_kill_after,
    # mu_M,
    # bSE,
    (1 - ((1- mu_K) * mu_R * (1-mu_M) + (mu_K + (1-mu_K) * mu_R * mu_M))) * (mu_M),
    # (prob_outcome_df * (1-mu_det)),
    "kill after",
    "Probabilities",
    NA,
    time
  ),
  
  matrix_long(
    # prob_survive,
    # 1-mu_M,
    (1 - ((1- mu_K) * mu_R * (1-mu_M) + (mu_K + (1-mu_K) * mu_R * mu_M))) * (1-mu_M),
    # sSE,
    # (prob_outcome_f * (1-mu_det)),
    "survive",
    "Probabilities",
    NA,
    time
  )
)


###################

plot_draws <- bind_rows(
  placebo_plot,
  emanator_plot,
  probabilities_plot
) |>
  mutate(
    site = factor(site, levels = site_names),   # MULTISITE (NA for the shared "Probabilities" rows)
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


plot_data <- plot_draws |>
  group_by(
    site,   # MULTISITE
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
  group_by(site, time, arm) |>   # MULTISITE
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
    site,   # MULTISITE
    time,
    arm,
    row,
    mechanism,
    value,
    n
  )


observed_deterrence <- hut_outcomes_hill |>
  group_by(site, time, arm) |>   # MULTISITE
  summarise(
    n = sum(n),
    .groups = "drop"
  ) |>
  group_by(site, time) |>        # MULTISITE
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
    site,   # MULTISITE
    time,
    arm,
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
    aes(x = time, y = value, size = n),
    shape = 21,
    fill = NA,#"white",
    colour = "black",
    stroke = 0.7,
    inherit.aes = FALSE
  ) +
  scale_size_continuous(
    range = c(1, 5)
  )+
  
  facet_grid(
    site + row ~ mechanism,   # MULTISITE: site-specific rows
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
    legend.position = "none"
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


library(patchwork)
final_plot <- p_outcomes / p_mechanisms +
  plot_layout(
    heights = c(4, 1)   # MULTISITE: p_outcomes now has a block of rows per site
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
summary_results
