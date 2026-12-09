library("here")

# The data are not included in the repository (see README.md). Collect the raw data, then run
#   source(here::here("src", "data_cleaning.R"))
# once. It writes the files in data/derived that are read below.
if (!file.exists(here("data", "derived", "individual_athletes.csv"))) {
  stop("data/derived is missing: collect the raw data and run src/data_cleaning.R first (see README.md).")
}


source(here::here("src", "utils.R"))          # also defines model names, labels and colours
source(here::here("src", "envelope_model.R")) # our power-law envelope model
source(here::here("src", "other_models.R"))   # IHC and Log2 envelopes


# ============================================================ #
# Some global parameters
# ============================================================ #

time_breaks <- c(10, 60, 600, 3600, 7200)
velocity_ylim <- c(5, 11)
distance_xlim <- c(100, 50000)
distance_xlim_plot <- c(80, 50000) # Figure 1 only: leaves room for the 100 m world record (grey dot in panel (a))
distance_breaks <- c(100, 1000, 10000)
G <- 1000
time_grid <- seq(from = 10, to = 8000, length = G)
distance_grid <- seq(from = 10, to = 1.5 * distance_xlim[2], length = G) # beyond the right boundary of the plot region (coord_cartesian expands the limits by 5 % on the log scale)

discipline_levels <- c(
  "200 Metres","400 Metres","800 Metres","1500 Metres","5000 Metres","10,000 Metres","Half Marathon","Marathon"
) # used for fitting the envelope model
discipline_labels <- discipline_levels
discipline_colours <- viridisLite::viridis(length(discipline_levels))

discipline_labels_short <- str_replace(discipline_levels, " Metres", "\\\\,m")

# individual_discipline_levels <- discipline_levels # used for the power-law fitted to individual athletes' data

individual_discipline_levels <- c(discipline_levels, "200 Metres Short Track",
"400 Metres Short Track","800 Metres Short Track",
"1000 Metres","1000 Metres Short Track","1500 Metres Short Track",
"Mile","Mile Short Track","2000 Metres","3000 Metres","3000 Metres Short Track",
"5000 Metres Short Track","One Hour",
"Mile Road","5 Kilometres Road","10 Kilometres Road")

sex_levels <- c("f", "m")
sex_labels <- c("Women", "Men") # as in the World Athletics world-record lists
sex_colours <- gg_colour_hue(2)

# NOTE: names, labels, colours and line types of the models
# (model_levels, model_labels, model_colours, model_linetypes, model_shapes,
# individual_model_levels, individual_model_labels, individual_model_colours, ...)
# are defined in utils.R.


# ============================================================ #
# The main data set: world records of /different/ athletes
# ============================================================ #

world_records_tbl <- read_csv(here("data", "derived", "world_records.csv")) %>%
  filter(discipline %in% discipline_levels) %>%
  mutate(velocity = distance / time) %>%
  mutate(log_velocity = log(velocity)) %>%
  mutate(log_time = log(time)) %>%
  mutate(log_distance = log(distance))

# The 100 m world records are only shown in the figures (grey dots); they are used in no fit or evaluation:
# the average velocity over 100 m is dominated by the standing start.
world_records_100m_tbl <- read_csv(here("data", "derived", "world_records.csv")) %>%
  filter(discipline == "100 Metres") %>%
  mutate(velocity = distance / time)



# ============================================================ #
# Single curve fitted to the world records /across/ athletes:
# power law ("pl")
# ============================================================ #

# Using distance as a predictor for the PL model
model_parameters_tbl <- map_dfr(sex_levels, function(sx) {
  d <- world_records_tbl %>% filter(sex == sx)

  fit_pl <- lm(log_velocity ~ log_distance, data = d)
  intercept_pl <- unname(coef(fit_pl)[1])
  slope_pl     <- unname(coef(fit_pl)[2])
  Fp <- 1 - slope_pl

  tibble(
    sex       = sx,
    parameter = c("speed", "endurance"),
    value     = c(exp(intercept_pl / Fp), 1 / Fp),
    model     = "pl"
  )
})



# ============================================================ #
# Fitting the envelope models to the world records
#   env_pl  : power-law envelope (ours)
#   ihc     : IHC envelope (Yinger)
# ============================================================ #

# Power-law envelope (ours), distance as a predictor
theta_list <- list()
for (sx in sex_levels) {
  d <- world_records_tbl %>% filter(sex == sx)
  fit_exp <- fit_envelope_model(d$log_distance, d$log_velocity)
  cat("[power-law envelope (ours)] sex:", sx, "| theta (A1,p1,A2,p2):", fit_exp$par,
      "| SSE:", fit_exp$value, "| convergence:", fit_exp$convergence, "\n")
  theta_list[[sx]] <- fit_exp$par

  model_parameters_tbl %<>% bind_rows(
    tibble(
      sex       = sx,
      parameter = c("A1", "p1", "A2", "p2"),
      value     = fit_exp$par,
      model     = "env_pl"
    )
  )
}

# IHC envelope (Yinger)
for (sx in sex_levels) {
  d <- world_records_tbl %>% filter(sex == sx)
  fit_ihc <- fit_ihc_envelope(d$distance, d$velocity)
  cat("[IHC envelope (Yinger)] sex:", sx, "| (alpha,beta) in mph:", fit_ihc, "\n")

  model_parameters_tbl %<>% bind_rows(
    tibble(
      sex       = sx,
      parameter = names(fit_ihc),
      value     = unname(fit_ihc),
      model     = "ihc"
    )
  )
}


# Log2 envelope (Yinger)
for (sx in sex_levels) {
  d <- world_records_tbl %>% filter(sex == sx)
  fit_log2 <- fit_log2_envelope(d$distance, d$velocity)
  cat("[Log2 envelope (Yinger)] sex:", sx, "| (b0,b2):", fit_log2, "\n")

  model_parameters_tbl %<>% bind_rows(
    tibble(
      sex       = sx,
      parameter = names(fit_log2),
      value     = unname(fit_log2),
      model     = "log2"
    )
  )
}

# ------------------------------------------------------------ #
# Helper functions: velocity of any model's curve and of any
# individual curve (given the fitted parameters stored in the tables)
# ------------------------------------------------------------ #

get_model_parameters <- function(sx, m) {
  tbl <- model_parameters_tbl %>% filter(sex == sx, model == m)
  setNames(tbl$value, tbl$parameter)
}

# velocity [m/s] of the model curve of model m (one of model_levels) for sex sx
compute_model_velocity <- function(m, sx, distance) {
  p <- get_model_parameters(sx, m)
  switch(m,
    env_pl  = compute_velocity(distance, unname(p[c("A1", "p1", "A2", "p2")])),
    ihc     = compute_velocity_ihc(distance, p),
    log2    = compute_velocity_log2(distance, p),
    pl      = p[["speed"]]^(1 / p[["endurance"]]) * distance^(1 - 1 / p[["endurance"]]),
    stop("unknown model: ", m)
  )
}

model_curves_tbl <- expand_grid(sx = sex_levels, m = model_levels) %>%
  pmap_dfr(function(sx, m) {
    tibble(
      sex      = sx,
      distance = distance_grid,
      velocity = compute_model_velocity(m, sx, distance_grid),
      model    = m
    )
  })

# How well do the models fit the world records (log velocity, in-sample)?
n_parameters <- c(env_pl = 4, ihc = 2, log2 = 2, pl = 2)
fit_summary_tbl <- map_dfr(sex_levels, function(sx) {
  d <- world_records_tbl %>% filter(sex == sx)
  map_dfr(model_levels, function(m) {
    tibble(
      sex = sx, model = m, parameters = n_parameters[[m]],
      rmse_log_velocity = sqrt(mean((d$log_velocity - log(compute_model_velocity(m, sx, d$distance)))^2)),
      # mean absolute relative error of the velocity [%], the same type of error as used for the personal records
      mae_pct = mean(abs(100 * (compute_model_velocity(m, sx, d$distance) / exp(d$log_velocity) - 1)))
    )
  })
}) %>%
  mutate(model = factor(model, levels = model_levels, labels = model_labels))
cat("\n--- Fit to the world records (RMSE of log velocity; mean absolute relative error of velocity [%]) ---\n")
print(fit_summary_tbl %>% pivot_wider(names_from = sex, values_from = c(rmse_log_velocity, mae_pct)), n = Inf)



# ============================================================ #
# The secondary data set:
# race histories of the world-record holding athletes
# ============================================================ #

# The world-record race is part of each athlete's race history (flag is_wr_race). Main analysis:
# it is EXCLUDED from all individual fits and errors (so that these do not use the world records
# the envelope is fitted to); it is shown only in the intro_individual_athletes_* figures and as a
# cross in individual_histories_*. Setting EXCLUDE_WR_RACE=FALSE includes it in the fits
# (robustness check reported in the paper).
exclude_wr_race <- as.logical(Sys.getenv("EXCLUDE_WR_RACE", "TRUE"))

individual_athletes_raw_tbl <- read_csv(here("data", "derived", "individual_athletes.csv"))

individual_athletes_all_tbl <- individual_athletes_raw_tbl %>%
  filter(discipline %in% discipline_levels) %>%
  filter(individual_discipline %in% individual_discipline_levels) %>%
  mutate(
    velocity     = distance / time,
    log_time     = log(time),
    log_distance = log(distance),
    log_velocity = log(distance) - log(time),
  )

# Races used for all fits and errors
individual_athletes_tbl <- individual_athletes_all_tbl %>%
  filter(!(exclude_wr_race & is_wr_race))

# "Dominated" personal records: an athlete's best performance at a distance is dominated if it is slower than
# the athlete's best performance (incl. the world-record race) over some LONGER distance. Since maximal
# velocities decrease with distance, such a performance is not a maximal effort (e.g., a distance that the
# athlete rarely races, or a race affected by the standing start) and is not used as a personal record in the
# comparison with the individual curves. It is still shown in the figures, in light grey like the other races.
# (The curves fitted to the athletes' races still use all races except the world-record race, including these
# dominated ones and the races that are not personal records: they only restrict the evaluation set.)
dominated_tbl <- individual_athletes_all_tbl %>%
  group_by(sex, discipline, athlete, distance) %>%
  summarise(velocity = max(velocity), .groups = "drop") %>%
  group_by(sex, discipline, athlete) %>%
  arrange(desc(distance), .by_group = TRUE) %>%
  mutate(
    best_longer = lag(cummax(velocity), default = -Inf), # best velocity over strictly longer distances
    dominated   = velocity < best_longer
  ) %>%
  ungroup() %>%
  select(sex, discipline, athlete, distance, dominated)


tau <- 1
# Leads to one-sided errors, i.e., observed performances cannot
# lie above the velocity--distance curve; justified by the fact
# that we explicitly seek to model "maximal" performances here

# No date weighting: all data points have equal weight (the world-record race is excluded unless exclude_wr_race = FALSE).


# Individual curves fitted to the athletes' own data
# ------------------------------------------------------------ #

# Main specification: each record holder's power law is fitted by quantile regression
# (tau = 1) to their NON-DOMINATED PERSONAL RECORDS (fastest velocity per distance, at least 200 m, not slower
# than the athlete's best over a longer distance), without the world-record race. Other fitting sets and
# OLS are compared in the appendix table written below (individual_fit_variants.tex).

# data used to fit the individual curves; set = "nondominated_pr" (main), "personal_records" or "all_races";
# include_wr = TRUE adds the world-record race to the athlete's data
make_fit_data <- function(set, include_wr = FALSE) {
  base <- if (include_wr) individual_athletes_all_tbl else individual_athletes_tbl
  if (set == "all_races") return(base)
  prs <- base %>%
    group_by(sex, discipline, athlete, distance) %>%
    slice_max(velocity, n = 1, with_ties = FALSE) %>%
    ungroup()
  if (set == "personal_records") return(prs)
  if (set == "nondominated_pr") {
    return(prs %>%
      left_join(dominated_tbl, by = c("sex", "discipline", "athlete", "distance")) %>%
      filter(!dominated, distance >= 200))
  }
  stop("unknown fitting set: ", set)
}

# Quantile regression (tau = 1). With few points per athlete the minimiser can be non-unique, which quantreg
# reports as "Solution may be nonunique" (2 of the 16 fits of the main analysis: 800 m women, marathon men).
# Jittering the data by 1e-9 changes the fitted parameters by less than 1e-6, so we silence this warning.
rq_tau <- function(formula, data) {
  withCallingHandlers(
    quantreg::rq(formula, tau = tau, data = data),
    warning = function(w) if (grepl("Solution may be nonunique", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  )
}

fit_line <- function(formula, data, method) {
  if (method == "ols") lm(formula, data = data) else rq_tau(formula, data)
}

# power law (log-distance as predictor)
fit_separate_pl <- function(data, method = "qr") {
  data %>%
    group_by(discipline, sex) %>%
    group_modify(function(d, keys) {
      if (n_distinct(d$distance) < 2) {
        warning("Group ", keys$discipline, " (", keys$sex, ") has no distance variation - returning NA")
        return(tibble(speed = NA_real_, endurance = NA_real_))
      }
      fit <- fit_line(log_velocity ~ log_distance, d, method)
      intercept <- unname(coef(fit)[1])
      slope     <- unname(coef(fit)[2])
      Fp <- 1 - slope
      tibble(speed = exp(intercept / Fp), endurance = 1 / Fp)
    }) %>%
    ungroup()
}

fit_data_main <- make_fit_data("nondominated_pr")
separate_pl_parameters_tbl  <- fit_separate_pl(fit_data_main)

individual_model_parameters_tbl <- separate_pl_parameters_tbl %>%
  pivot_longer(cols = !c(discipline, sex), names_to = "parameter", values_to = "value") %>%
  mutate(individual_model = "separate_pl")


# Individual curves implied by the envelopes (one per world record)
# ------------------------------------------------------------ #

# Power law implied by our envelope: parameters (speed, endurance) per record
for (sx in sex_levels) {
  recs <- world_records_tbl %>% filter(sex == sx)
  for (j in seq_len(nrow(recs))) {
    params <- compute_implied_parameters(recs$distance[j], theta_list[[sx]])
    individual_model_parameters_tbl %<>% bind_rows(
      tibble(
        sex              = sx,
        discipline       = recs$discipline[j],
        parameter        = c("speed", "endurance"),
        value            = c(params$speed, params$endurance),
        individual_model = "env_pl"
      )
    )
  }
}

# velocity [m/s] of the individual curve of the record holder in discipline disc;
# individual_model is one of individual_model_levels. NA where not defined.
compute_individual_velocity <- function(im, sx, disc, distance) {
  record_distance <- world_records_tbl %>%
    filter(sex == sx, discipline == disc) %>%
    pull(distance)

  if (im == "env_pl") {
    ip <- compute_implied_parameters(record_distance, theta_list[[sx]])
    return(ip$speed^(1 / ip$endurance) * distance^(1 - 1 / ip$endurance))
  }
  if (im == "ihc") {
    return(compute_implied_velocity_ihc(distance, record_distance, get_model_parameters(sx, "ihc")))
  }
  if (im == "log2") {
    return(compute_implied_velocity_log2(distance, record_distance, get_model_parameters(sx, "log2")))
  }

  p <- individual_model_parameters_tbl %>%
    filter(sex == sx, discipline == disc, individual_model == im)
  p <- setNames(p$value, p$parameter)
  if (im == "separate_pl") {
    if (is.na(p[["speed"]])) return(rep(NA_real_, length(distance)))
    return(p[["speed"]]^(1 / p[["endurance"]]) * distance^(1 - 1 / p[["endurance"]]))
  }
  stop("unknown individual model: ", im)
}

individual_model_curves_tbl <- map_dfr(sex_levels, function(sx) {
  discs <- world_records_tbl %>% filter(sex == sx) %>% pull(discipline)
  map_dfr(discs, function(disc) {
    map_dfr(individual_model_levels, function(im) {
      v <- compute_individual_velocity(im, sx, disc, distance_grid)
      tibble(
        sex              = sx,
        discipline       = disc,
        individual_model = im,
        distance         = distance_grid,
        velocity         = ifelse(v > 0, v, NA_real_) # only for plotting on log scale
      )
    })
  })
})



# ============================================================ #
# Errors of the individual curves on the athletes' own races
# ============================================================ #
# For each world-record holder we take their personal records, i.e.,
# their best (fastest) performance at each distance in the data
# (distance >= 200 m), EXCLUDING their world-record distance (where
# the implied individual curves touch the envelope by construction).
# Error = relative error of the speed predicted by the individual curve:
#   100 * (predicted speed / observed speed - 1)  [%]
# so that a predicted speed <= 0 corresponds to an error of -100%.

personal_records_tbl <- individual_athletes_tbl %>%
  group_by(sex, discipline, athlete, distance) %>%
  summarise(velocity = max(velocity), n_races = n(), .groups = "drop") %>%
  left_join(
    world_records_tbl %>% select(sex, discipline, record_distance = distance),
    by = c("sex", "discipline")
  ) %>%
  filter(distance >= 200, distance != record_distance) %>%
  left_join(dominated_tbl, by = c("sex", "discipline", "athlete", "distance")) %>%
  filter(!dominated) # see dominated_tbl: not maximal performances

individual_errors_tbl <- personal_records_tbl %>%
  group_by(sex, discipline) %>%
  group_modify(function(data, keys) {
    map_dfr(individual_model_levels, function(im) {
      tibble(
        individual_model = im,
        distance         = data$distance,
        record_distance  = data$record_distance,
        observed         = data$velocity,
        predicted        = compute_individual_velocity(im, keys$sex, keys$discipline, data$distance)
      )
    })
  }) %>%
  ungroup() %>%
  mutate(
    predicted      = pmax(predicted, 0),
    relative_error = 100 * (predicted / observed - 1)
  )

individual_error_summary_tbl <- individual_errors_tbl %>%
  filter(!is.na(relative_error)) %>%
  group_by(individual_model, sex) %>%
  summarise(
    n_points = n(),
    mae_pct  = mean(abs(relative_error)), # headline error: mean absolute relative error [%]
    rmse_pct = sqrt(mean(relative_error^2)), # for reference only
    bias_pct = mean(relative_error),
    n_nonpositive_speed = sum(predicted == 0),
    .groups = "drop"
  ) %>%
  mutate(individual_model = factor(individual_model, levels = individual_model_levels, labels = individual_model_labels)) %>%
  arrange(individual_model, sex)
cat("\n--- Errors of the individual curves on personal records (relative error in speed) ---\n")
print(individual_error_summary_tbl, n = Inf, width = Inf)

# ============================================================ #
# Table: errors on the world records and on the personal records
# ============================================================ #
# Written to tex/tables/errors.tex; the Makefile copies it to the Overleaf folder.

if (!exists("table_path_default")) table_path_default <- here::here("tex", "tables")
dir.create(table_path_default, showWarnings = FALSE, recursive = TRUE)

# one table column as text; the lowest value is set in bold (compared after rounding, so that equal
# displayed values are both bold); missing values become "--"
bold_min <- function(x, digits = 1) {
  r   <- round(x, digits)
  txt <- formatC(r, format = "f", digits = digits)
  ifelse(is.na(r), "--", ifelse(r == min(r, na.rm = TRUE), paste0("\\textbf{", txt, "}"), txt))
}

# Row order of the table; the individual curves (personal records) exist for the envelopes only
table_models <- c("env_pl", "ihc", "log2", "pl")
table_individual <- c(env_pl = "env_pl", ihc = "ihc", log2 = "log2") # model -> individual_model

wr_error_tbl <- fit_summary_tbl %>%
  mutate(model = as.character(factor(model, levels = model_labels, labels = model_levels))) %>%
  select(sex, model, parameters, mae_pct) %>%
  pivot_wider(names_from = sex, values_from = mae_pct, names_prefix = "wr_")

pr_error_tbl <- individual_error_summary_tbl %>%
  mutate(individual_model = as.character(factor(individual_model, levels = individual_model_labels, labels = individual_model_levels))) %>%
  select(sex, individual_model, mae_pct) %>%
  pivot_wider(names_from = sex, values_from = mae_pct, names_prefix = "pr_") %>%
  rename(model = individual_model)

errors_table_tbl <- tibble(model = table_models) %>%
  left_join(wr_error_tbl, by = "model") %>%
  left_join(pr_error_tbl, by = "model") %>%
  mutate(
    label = c(
      env_pl  = "Power-law envelope (ours)",
      ihc     = "IHC envelope \\citep{yinger2026world}",
      log2    = "Log2 envelope \\citep{yinger2026world}",
      pl      = "Power-law model"
    )[model],
    across(c(wr_f, wr_m, pr_f, pr_m), bold_min)
  ) %>%
  select(label, parameters, wr_f, wr_m, pr_f, pr_m)

errors_table_tbl %>%
  knitr::kable(
    format = "latex", booktabs = TRUE, linesep = "", align = "lrrrrr", escape = FALSE,
    # negative space: the header overhangs to the left, so the narrow numbers below can sit close to the model names
    col.names = c("Model", "\\hspace{-3.6em}Parameters", rep(c("\\makebox[2cm][r]{Women}", "\\makebox[2cm][r]{Men}"), 2))
  ) %>%
  add_header_above(c(" " = 2, "Error [%] (world records)" = 2, "Error [%] (personal records)" = 2), escape = FALSE) %>%
  as.character() %>%
  # kableExtra drops the backslash of a percent sign in header text, so restore it here
  str_replace_all(fixed("Error [%]"), "Error [\\%]") %>%
  write_lines(file.path(table_path_default, "errors.tex"))
cat("\nWrote", file.path(table_path_default, "errors.tex"), "\n")

# ============================================================ #
# Table: AIC and AICc of the models fitted to the world records (appendix)
# ============================================================ #
# Gaussian log-likelihood of the log-velocity residuals (in-sample, same response for every model).
# k = number of model parameters + 1 for the error variance. With eight records, treat with care.

aic_tbl <- map_dfr(sex_levels, function(sx) {
  d <- world_records_tbl %>% filter(sex == sx)
  map_dfr(table_models, function(m) {
    n   <- nrow(d)
    rss <- sum((log(d$velocity) - log(compute_model_velocity(m, sx, d$distance)))^2)
    k   <- n_parameters[[m]] + 1
    aic <- n * log(rss / n) + 2 * k
    tibble(sex = sx, model = m, parameters = n_parameters[[m]],
           aic = aic, aicc = aic + 2 * k * (k + 1) / (n - k - 1))
  })
})
cat("\n--- AIC / AICc on the world records (log velocity) ---\n"); print(aic_tbl, n = Inf)

aic_wide_tbl <- aic_tbl %>%
  pivot_wider(names_from = sex, values_from = c(aic, aicc)) %>%
  mutate(model = factor(model, levels = table_models)) %>%
  arrange(model) %>%
  mutate(
    label = c(env_pl = "Power-law envelope (ours)", ihc = "IHC envelope \\citep{yinger2026world}",
              log2 = "Log2 envelope \\citep{yinger2026world}", pl = "Power-law model")[as.character(model)],
    across(c(aic_f, aic_m, aicc_f, aicc_m), bold_min)
  ) %>%
  select(label, parameters, aic_f, aic_m, aicc_f, aicc_m)

aic_wide_tbl %>%
  knitr::kable(
    format = "latex", booktabs = TRUE, linesep = "", align = "lrrrrr", escape = FALSE,
    col.names = c("Model", "Parameters", "Women", "Men", "Women", "Men")
  ) %>%
  add_header_above(c(" " = 2, "AIC" = 2, "AICc" = 2), escape = FALSE) %>%
  as.character() %>%
  str_replace_all("(?<![A-Za-z0-9])-(?=[0-9])", "$-$") %>% # proper minus signs
  write_lines(file.path(table_path_default, "aic.tex"))
cat("\nWrote", file.path(table_path_default, "aic.tex"), "\n")

# ============================================================ #
# Table: how the choice of fitting set and method for the individual curves matters
# ============================================================ #
# Written to tex/tables/individual_fit_variants.tex (appendix). The evaluation set (personal_records_tbl) and
# the envelope model are the same in every row; only the data and the method used to fit the athlete's own
# power law change.

env_pl_params_tbl <- individual_model_parameters_tbl %>%
  filter(individual_model == "env_pl") %>%
  select(sex, discipline, parameter, value) %>%
  pivot_wider(names_from = parameter, values_from = value, names_prefix = "env_")

# mean absolute relative error [%] of the fitted individual curves on an evaluation set
evaluate_fitted_curves <- function(pl, eval_tbl) {
  eval_tbl %>%
    left_join(pl, by = c("sex", "discipline")) %>%
    mutate(v_pl = pmax(speed^(1 / endurance) * distance^(1 - 1 / endurance), 0)) %>%
    group_by(sex) %>%
    summarise(pl = mean(abs(100 * (v_pl / velocity - 1)), na.rm = TRUE), .groups = "drop")
}

evaluate_fit_variant <- function(set, include_wr, method, eval_tbl = personal_records_tbl) {
  d   <- make_fit_data(set, include_wr)
  pl  <- fit_separate_pl(d, method)
  cmp <- pl %>% inner_join(env_pl_params_tbl, by = c("sex", "discipline"))
  err <- evaluate_fitted_curves(pl, eval_tbl)
  tibble(
    n_pairs = sum(!is.na(cmp$endurance)),
    r_endurance = cor(cmp$endurance, cmp$env_endurance, use = "complete.obs"),
    r_speed     = cor(cmp$speed, cmp$env_speed, use = "complete.obs"),
    pl_f = err$pl[err$sex == "f"], pl_m = err$pl[err$sex == "m"]
  )
}

fit_variants_tbl <- tribble(
  ~label,                                                    ~set,               ~include_wr, ~method, ~method_label,
  "Non-dominated personal records (main analysis)",          "nondominated_pr",  FALSE,       "qr",    "quantile",
  "Non-dominated personal records and world-record race",    "nondominated_pr",  TRUE,        "qr",    "quantile",
  "Non-dominated personal records",                          "nondominated_pr",  FALSE,       "ols",   "OLS",
  "All personal records",                                    "personal_records", FALSE,       "qr",    "quantile",
  "All personal records",                                    "personal_records", FALSE,       "ols",   "OLS",
  "All races",                                               "all_races",        FALSE,       "qr",    "quantile",
  "All races",                                               "all_races",        FALSE,       "ols",   "OLS"
) %>%
  mutate(res = pmap(list(set, include_wr, method), evaluate_fit_variant)) %>%
  unnest(res)

cat("\n--- Fitting-set / method variants for the individual curves ---\n")
print(fit_variants_tbl %>% select(label, method_label, n_pairs, r_endurance, r_speed, pl_f, pl_m), n = Inf, width = Inf)

fit_variants_tbl %>%
  transmute(
    label, method_label,
    r_endurance = formatC(r_endurance, format = "f", digits = 2),
    r_speed     = formatC(r_speed, format = "f", digits = 2),
    across(c(pl_f, pl_m), ~ formatC(.x, format = "f", digits = 1))
  ) %>%
  knitr::kable(
    format = "latex", booktabs = TRUE, linesep = "", align = c("p{5.2cm}", "l", "r", "r", "r", "r"), escape = FALSE, # long labels wrap
    col.names = c("Data used for the fit", "Method", "Endurance", "Speed", "Women", "Men")
  ) %>%
  add_header_above(c(" " = 2, "Correlation" = 2, "Error [%]" = 2), escape = FALSE) %>%
  row_spec(1, bold = TRUE) %>%
  as.character() %>%
  str_replace_all(fixed("Error [%]"), "Error [\\%]") %>%
  # left-aligned (ragged-right) first column instead of justified text; needs the array package
  str_replace_all(fixed("{p{5.2cm}"), "{>{\\raggedright\\arraybackslash}p{5.2cm}") %>%
  write_lines(file.path(table_path_default, "individual_fit_variants.tex"))
cat("\nWrote", file.path(table_path_default, "individual_fit_variants.tex"), "\n")

# the same fits as in the main analysis, evaluated without the exclusion of dominated personal records (for the text)
personal_records_all_tbl <- individual_athletes_tbl %>%
  group_by(sex, discipline, athlete, distance) %>%
  summarise(velocity = max(velocity), .groups = "drop") %>%
  left_join(world_records_tbl %>% select(sex, discipline, record_distance = distance), by = c("sex", "discipline")) %>%
  filter(distance >= 200, distance != record_distance)
cat("\n--- Main-analysis fitted curves on all personal records (dominated ones not excluded) ---\n")
print(evaluate_fitted_curves(separate_pl_parameters_tbl, personal_records_all_tbl), n = Inf)

# ... and the envelope models' implied curves on the same points (mean absolute relative error [%])
cat("\n--- Implied curves of the envelope models on all personal records (dominated ones not excluded), MAE [%] ---\n")
print(
  personal_records_all_tbl %>%
    group_by(sex, discipline) %>%
    group_modify(function(data, keys) {
      map_dfr(c("env_pl", "ihc", "log2"), function(im) {
        tibble(model = im, rel_err = 100 * (pmax(compute_individual_velocity(im, keys$sex, keys$discipline, data$distance), 0) / data$velocity - 1))
      })
    }) %>%
    group_by(sex, model) %>%
    summarise(n = n(), mae_pct = mean(abs(rel_err)), .groups = "drop") %>%
    pivot_wider(names_from = sex, values_from = c(n, mae_pct)),
  n = Inf
)



# ============================================================ #
# Figures
# ============================================================ #
# Each figure: build the plot -> p, print it (p) and export it to
# tex/figures/<fig_name>.tex via tikzDevice (save_figure()).

fig_width  <- 2 * width_default # full text width = two side-by-side subfigures (3.1 in each)
fig_height <- height_default    # 2.6 in; taller where needed (see below)

# Line widths and point sizes used consistently by all figures
lw_thin   <- 0.8 # individual curves
lw_main   <- 1.1 # model curves / envelopes
lw_env    <- 2.0 # envelope drawn on top of individual curves (implied, submodels, fitted figures)
pt_main   <- 2.0 # world records
pt_pr     <- 1.3 # personal records (facet figures)
pt_race   <- 0.8 # all other races (facet figures)
lw_facet  <- 1.0 # curves in the facet figures (intro_individual_athletes, individual_histories)

# Colour key that merges discipline colours (individual curves) and the
# colours of the envelopes in a single colour scale
envelope_key <- function(m) paste0("envelope_", m)
curve_colour_values <- c(
  setNames(discipline_colours, discipline_labels_short),
  setNames(model_colours, envelope_key(model_levels))
)

# Sexes shown by the figures built with with_labels(); changed temporarily by save_variants()
active_sexes <- sex_levels

with_labels <- function(tbl) {
  tbl %>%
    filter(sex %in% active_sexes) %>%
    mutate(sex = factor(sex, levels = sex_levels, labels = sex_labels))
}

# theme: legend inside the plot region, anchored at its top-right corner at (x, y)
# (fractions of the whole plot, i.e., including the facet strip)
inside_legend <- function(x = 0.985, y = 0.86, title_size = 8, text_size = 6.5, key_size = 0.28) {
  theme(
    legend.position = c(x, y),
    legend.justification = c(1, 1),
    legend.key.size = unit(key_size, "cm"),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.title = element_text(size = title_size),
    legend.text = element_text(size = text_size),
    legend.spacing.y = unit(0.05, "cm")
  )
}

# Saves three versions of a figure that is built by build() (which must use with_labels()):
#   <fig_name>     both sexes, full text width (2 * width_default); wide_theme is added
#   <fig_name>_f   women only, single-subfigure size (width_default x height_default); small_theme is added
#   <fig_name>_m   men only, same size
# (small = FALSE: only the first, full-width version)
save_variants <- function(build, fig_name, wide_height = fig_height, wide_theme = list(), small_theme = inside_legend(), small = TRUE) {
  variants <- c(
    list(list(suffix = "", sexes = sex_levels, width = fig_width, height = wide_height, th = wide_theme)),
    if (small) lapply(sex_levels, function(sx) {
      list(suffix = paste0("_", sx), sexes = sx, width = width_default, height = height_default, th = small_theme)
    })
  )
  for (v in variants) {
    active_sexes <<- v$sexes
    build() + v$th -> p
    print(p)
    p %>% save_figure(fig_name = paste0(fig_name, v$suffix), width = v$width, height = v$height)
  }
  active_sexes <<- sex_levels
}


# ------------------------------------------------------------ #
# Envelope models fitted to the world records (model curves)
# ------------------------------------------------------------ #
# (The single power law is shown in the residuals figure below.)

envelope_models <- c("env_pl", "ihc", "log2")
envelope_models_idx <- match(envelope_models, model_levels)

build_world_records_models <- function() {
  world_records_tbl %>%
    with_labels() %>%
    ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_line(
      data = model_curves_tbl %>% filter(model != "env_pl") %>% with_labels(),
      mapping = aes(colour = model, group = model),
      linewidth = lw_main
    ) +
    geom_line( # drawn last such that our model is on top
      data = model_curves_tbl %>% filter(model == "env_pl") %>% with_labels(),
      mapping = aes(colour = model, group = model),
      linewidth = lw_main
    ) +
    geom_point(size = pt_main) +
    scale_colour_manual(breaks = model_levels, labels = model_labels, values = model_colours) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    coord_cartesian(xlim = distance_xlim, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]", colour = "Model") +
    theme_classic() +
    facet_wrap(~ sex)
}

# all four models, legend outside on the right (like the residuals figure); no single-sex versions
save_variants(build_world_records_models, "world_records_models", wide_height = 3.2, small = FALSE)


# ------------------------------------------------------------ #
# Residuals of the models (world records)
# ------------------------------------------------------------ #

residuals_tbl <- map_dfr(sex_levels, function(sx) {
  d <- world_records_tbl %>% filter(sex == sx)
  map_dfr(model_levels, function(m) {
    tibble(
      sex        = sx,
      discipline = d$discipline,
      distance   = d$distance,
      model      = m,
      residual   = d$log_velocity - log(compute_model_velocity(m, sx, d$distance))
    )
  })
})

build_residuals <- function() {
  residuals_tbl %>%
    with_labels() %>%
    ggplot(mapping = aes(x = distance, y = residual, colour = model)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
    geom_line(mapping = aes(group = model, linetype = model), linewidth = lw_thin, alpha = 0.7) +
    geom_point(mapping = aes(shape = model), size = 2) +
    facet_wrap(~ sex) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_colour_manual(breaks = model_levels, labels = model_labels, values = model_colours) +
    scale_linetype_manual(breaks = model_levels, labels = model_labels, values = model_linetypes) +
    scale_shape_manual(breaks = model_levels, labels = model_labels, values = model_shapes) +
    labs(x = "Distance [m]", y = "Residual (log velocity)", colour = "Model", linetype = "Model", shape = "Model") +
    theme_classic()
}

save_variants(build_residuals, "residuals", wide_height = 3.2, small = FALSE) # legend outside on the right


# ------------------------------------------------------------ #
# The individual power laws (submodels) making up our envelope
# ------------------------------------------------------------ #

I <- 14 # number of individual power laws drawn (few, so that they can be told apart)
envelope_pl_submodel_curves_tbl <- tibble()
for (sx in sex_levels) {
  theta <- theta_list[[sx]]
  # individual power laws touching the envelope within the plotted distance range; evenly spaced in the
  # endurance parameter E (hence in the slope of the lines), not in lambda, so that the lines are visually
  # evenly spread; p_lambda = 1 / E - 1 and lambda = (p1 - p_lambda) / (p_lambda - p2)
  E_range <- seq(
    from = compute_endurance_parameter(compute_submodel(log(distance_xlim[1]), theta), theta),
    to   = compute_endurance_parameter(max(compute_submodel(log(distance_grid), theta)), theta),
    length = I
  )
  submodels_range <- (theta[2] - (1 / E_range - 1)) / ((1 / E_range - 1) - theta[4])
  for (i in seq_len(I)) {
    S_i <- compute_speed_parameter(submodels_range[i], theta)
    E_i <- compute_endurance_parameter(submodels_range[i], theta)
    envelope_pl_submodel_curves_tbl %<>% bind_rows(
      tibble(
        sex      = sx,
        distance = distance_grid,
        velocity = S_i^(1 / E_i) * distance_grid^(1 - 1 / E_i),
        submodel = submodels_range[i]
      )
    )
  }
}

build_submodels <- function(sx) {
  world_records_tbl %>%
    filter(sex == sx) %>%
    ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_line(
      data = envelope_pl_submodel_curves_tbl %>% filter(sex == sx),
      mapping = aes(x = distance, y = velocity, group = submodel, colour = submodel),
      linewidth = lw_thin,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = model_curves_tbl %>% filter(model == "env_pl", sex == sx),
      colour = model_colours[model_levels == "env_pl"],
      linewidth = lw_env # envelope on top of the individual curves
    ) +
    geom_point(colour = "black", size = pt_main) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    scale_colour_continuous(
      trans = "log",
      breaks = c(1, 3, 10, 30),
      labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)
    ) +
    coord_cartesian(xlim = distance_xlim, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]", colour = "$\\lambda$") +
    theme_classic()
}

for (sx in sex_levels) {
  # Wide version (it only explains the model structure): wide enough that the plot
  # region is roughly square once the legend on the right is accounted for.
  build_submodels(sx) -> p
  p
  p %>% save_figure(fig_name = paste0("envelope_submodels_wide_", sx), width = 4.2, height = 3.0)
}


# ------------------------------------------------------------ #
# Introductory figures (small, designed to sit side by side):
# (A) world records with the single power law
# (B) one panel per record holder: the athlete's races (personal records in black)
#     with the power law fitted to the athlete's own races
# ------------------------------------------------------------ #

intro_width  <- width_default
intro_height <- height_default
intro_base   <- 10 # axis titles 10 pt, tick labels 8 pt
single_models <- "pl"
single_idx    <- match(single_models, model_levels)

# "Florence GRIFFITH JOYNER" -> "F. Griffith Joyner" (surname = fully upper-case words)
short_athlete_name <- function(x) {
  map_chr(x, function(nm) {
    words   <- str_split(nm, " ")[[1]]
    is_surn <- words == str_to_upper(words)
    surname <- paste(words[is_surn], collapse = " ")
    # strip diacritics (the tikz output does not handle UTF-8 characters)
    surname <- str_replace_all(surname, setNames(c("I", "A"), c(intToUtf8(205), intToUtf8(193)))) # I and A with acute accent
    surname <- str_to_title(surname)
    # long compound surnames (e.g. Griffith Joyner) do not fit the facet label: abbreviate all but the last part
    if (nchar(surname) > 12 && str_detect(surname, " ")) {
      parts   <- str_split(surname, " ")[[1]]
      surname <- paste(c(paste0(str_sub(parts[-length(parts)], 1, 1), "."), parts[length(parts)]), collapse = " ")
    }
    paste0(str_sub(words[1], 1, 1), ". ", surname)
  })
}

for (sx in sex_levels) {

  # (A) world records and the single power law
  world_records_tbl %>%
    filter(sex == sx) %>%
    ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_path(
      data = model_curves_tbl %>%
        filter(sex == sx, model %in% single_models) %>%
        mutate(model = factor(model, levels = single_models)),
      mapping = aes(x = distance, y = velocity, colour = model, linetype = model),
      linewidth = lw_main,
      inherit.aes = FALSE
    ) +
    geom_point(data = world_records_100m_tbl %>% filter(sex == sx), colour = "grey70", size = pt_main) +
    geom_point(colour = "black", size = pt_main) +
    scale_colour_manual(breaks = single_models, labels = "Power-law model", values = model_colours[single_idx]) +
    scale_linetype_manual(breaks = single_models, labels = "Power-law model", values = model_linetypes[single_idx]) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    coord_cartesian(xlim = distance_xlim_plot, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]") +
    theme_classic(base_size = intro_base) +
    inside_legend(0.985, 0.97, title_size = 10, text_size = 9, key_size = 0.45) +
    theme(legend.title = element_blank()) -> p

  p
  p %>% save_figure(fig_name = paste0("intro_world_records_", sx), width = intro_width, height = intro_height)


  # (B) one panel per record holder (an athlete holding several records gets one panel;
  # the curves shown are those fitted for the athlete's shortest record distance)
  panels_tbl <- world_records_tbl %>%
    filter(sex == sx) %>%
    arrange(distance) %>%
    group_by(athlete) %>%
    slice(1) %>%
    ungroup() %>%
    arrange(distance) %>%
    transmute(athlete, discipline, panel = factor(short_athlete_name(athlete), levels = short_athlete_name(athlete)))

  # intro figure: all races (including the world-record race) are shown and used for the curves
  races_tbl <- individual_athletes_all_tbl %>%
    inner_join(panels_tbl, by = c("athlete", "discipline"))

  pr_tbl <- races_tbl %>%
    group_by(panel, sex, discipline, athlete, distance) %>%
    summarise(velocity = max(velocity), .groups = "drop") %>%
    left_join(dominated_tbl, by = c("sex", "discipline", "athlete", "distance")) %>%
    filter(!dominated) # dominated personal records stay in light grey (all races are drawn in grey)

  # Unlike in the main analysis, the curves in this (illustrative) figure are fitted to the non-dominated personal
  # records INCLUDING the world-record race (black dots), so that the curves show how well a power law
  # describes the athlete's own maximal performances. The other races (grey) are not used.
  curves_tbl <- pr_tbl %>%
    filter(distance >= 200) %>%
    mutate(time = distance / velocity, log_velocity = log(velocity), log_distance = log(distance)) %>%
    group_by(panel) %>%
    group_modify(function(data, keys) {
      fit_pl <- rq_tau(log_velocity ~ log_distance, data)
      v_pl   <- exp(unname(coef(fit_pl)[1]) + unname(coef(fit_pl)[2]) * log(distance_grid))
      tibble(model = "pl", distance = distance_grid, velocity = v_pl)
    }) %>%
    ungroup() %>%
    mutate(velocity = ifelse(velocity > 0, velocity, NA_real_), model = factor(model, levels = single_models))

  n_panels <- nrow(panels_tbl)
  n_col    <- 3
  n_empty  <- n_col * ceiling(n_panels / n_col) - n_panels # empty cells host the legend

  ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_point(data = races_tbl, colour = "grey70", size = pt_race) +
    geom_path(
      data = curves_tbl,
      mapping = aes(colour = model, linetype = model, group = model),
      linewidth = lw_facet
    ) +
    geom_point(data = pr_tbl, colour = "black", size = pt_pr) +
    facet_wrap(~ panel, ncol = n_col) +
    scale_colour_manual(breaks = single_models, labels = "Power-law model", values = individual_model_colours[individual_model_levels == "separate_pl"]) +
    scale_linetype_manual(breaks = single_models, labels = "Power-law model", values = individual_model_linetypes[individual_model_levels == "separate_pl"]) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    coord_cartesian(xlim = distance_xlim_plot, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]") +
    theme_classic(base_size = intro_base) +
    theme(
      axis.text.x = element_text(size = 6.5), # small panels: keep the three log-spaced tick labels from touching
      # the empty cells of the facet grid host the legend
      legend.position = if (n_empty > 0) c(1 - 0.5 * n_empty / n_col, 0.45 / ceiling(n_panels / n_col)) else "right",
      legend.justification = "center",
      legend.title = element_blank(),
      strip.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
      legend.key.width = unit(0.8, "cm"),
      legend.text = element_text(size = intro_base - 1)
    ) -> p

  p
  p %>% save_figure(fig_name = paste0("intro_individual_athletes_", sx), width = intro_width, height = intro_height)
}


# ------------------------------------------------------------ #
# Individual curves of the world-record holders (one figure per sex)
# ------------------------------------------------------------ #

for (sx in sex_levels) {

  # (a) The record holders' race histories and all individual curves: one panel per
  # world record (an athlete holding two records appears twice, with the curves of each record);
  # same format and size as intro_individual_athletes_*: personal records black, other races grey.
  hist_panels_tbl <- world_records_tbl %>%
    filter(sex == sx) %>%
    arrange(distance) %>%
    transmute(
      discipline,
      panel = paste0(short_athlete_name(athlete), "\n", discipline_labels_short[match(discipline, discipline_levels)])
    ) %>%
    mutate(panel = factor(panel, levels = panel))

  hist_races_tbl <- individual_athletes_tbl %>%
    filter(sex == sx) %>%
    inner_join(hist_panels_tbl, by = "discipline")

  hist_pr_tbl <- hist_races_tbl %>%
    group_by(panel, sex, discipline, athlete, distance) %>%
    summarise(velocity = max(velocity), .groups = "drop") %>%
    left_join(dominated_tbl, by = c("sex", "discipline", "athlete", "distance")) %>%
    filter(!dominated) # dominated personal records stay in light grey (all races are drawn in grey)

  # the world-record races themselves: shown as grey crosses (not used in the fits or the evaluation)
  hist_wr_tbl <- individual_athletes_all_tbl %>%
    filter(sex == sx, is_wr_race) %>%
    inner_join(hist_panels_tbl, by = "discipline")

  hist_curves_tbl <- individual_model_curves_tbl %>%
    filter(sex == sx) %>%
    inner_join(hist_panels_tbl, by = "discipline") %>%
    mutate(individual_model = factor(individual_model, levels = individual_model_levels))

  # "Individual" is in the legend title; the last entry says what it is fitted to
  histories_labels <- c(individual_model_labels[1:3], "Power-law model (fitted to personal records)")

  ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_point(data = hist_races_tbl, colour = "grey70", size = pt_race) +
    geom_path(
      data = hist_curves_tbl,
      mapping = aes(colour = individual_model, linetype = individual_model, group = individual_model),
      linewidth = lw_facet
    ) +
    geom_point(data = hist_pr_tbl, colour = "black", size = pt_pr) +
    geom_point(data = hist_wr_tbl, colour = "grey55", shape = 4, size = pt_pr + 0.8, stroke = 0.8) +
    facet_wrap(~ panel, ncol = 4) +
    scale_colour_manual(breaks = individual_model_levels, labels = histories_labels, values = individual_model_colours) +
    scale_linetype_manual(breaks = individual_model_levels, labels = histories_labels, values = individual_model_linetypes) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    coord_cartesian(xlim = distance_xlim_plot, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]", colour = "Individual curve", linetype = "Individual curve") +
    guides(
      # two columns, filled column by column: the three implied curves in the first, the fitted curve in the second
      colour   = guide_legend(nrow = 3, byrow = FALSE, title.position = "left"),
      linetype = guide_legend(nrow = 3, byrow = FALSE, title.position = "left")
    ) +
    theme_classic(base_size = 9) +
    theme(
      axis.text.x = element_text(size = 7),
      strip.text = element_text(size = 8),
      legend.position = "top",
      legend.key.width = unit(0.9, "cm"),
      legend.key.height = unit(0.4, "cm"),
      legend.spacing.y = unit(1, "pt"),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8)
    ) -> p

  # Larger than a single subfigure (the panels must be readable); 4 columns x 2 rows, legend on top
  p
  p %>% save_figure(fig_name = paste0("individual_histories_", sx), width = fig_width, height = 4.9)


  # (b) Individual curves implied by each envelope model, with the envelope on top.
  implied_models <- c("env_pl", "ihc", "log2")
  implied_labels <- setNames(model_labels, model_levels)[implied_models]
  n_discs <- world_records_tbl %>% filter(sex == sx) %>% nrow()

  build_implied <- function(models) {
    labels_m <- unname(implied_labels[models])
    coincide_note_tbl <- tibble(
      model = c("ihc", "log2"),
      label = c("Curves can increase", "Curves are above\nthe envelope")
    ) %>%
      filter(model %in% models) %>%
      mutate(model = factor(model, levels = models, labels = labels_m))

    world_records_tbl %>%
      filter(sex == sx) %>%
      expand_grid(model = models) %>%
      mutate(model = factor(model, levels = models, labels = labels_m)) %>%
      ggplot(mapping = aes(x = distance, y = velocity)) +
      geom_path( # individual curves
        data = individual_model_curves_tbl %>%
          filter(sex == sx, individual_model %in% models) %>%
          mutate(
            model = factor(individual_model, levels = models, labels = labels_m),
            colour_key = discipline_labels_short[match(discipline, discipline_levels)]
          ),
        mapping = aes(x = distance, y = velocity, group = discipline, colour = colour_key),
        linewidth = lw_thin,
        inherit.aes = FALSE
      ) +
      geom_path( # the envelopes, on top of the individual curves
        data = model_curves_tbl %>%
          filter(sex == sx, model %in% models) %>%
          mutate(
            colour_key = envelope_key(model),
            model = factor(model, levels = models, labels = labels_m)
          ),
        mapping = aes(x = distance, y = velocity, colour = colour_key),
        linewidth = lw_env,
        inherit.aes = FALSE
      ) +
      geom_point(colour = "black", size = pt_main) +
      geom_text(
        data = coincide_note_tbl,
        mapping = aes(x = 45000, y = 10.8, label = label),
        hjust = 1, vjust = 1, size = 3, lineheight = lineheight_default,
        inherit.aes = FALSE
      ) +
      facet_wrap(~ model) +
      scale_x_continuous(trans = "log", breaks = distance_breaks) +
      scale_y_continuous(trans = "log") +
      scale_colour_manual(values = curve_colour_values, breaks = discipline_labels_short) +
      coord_cartesian(xlim = distance_xlim, ylim = velocity_ylim) +
      labs(x = "Distance [m]", y = "Velocity [m/s]", colour = "Implied curve of\nworld-record\nholder over") +
      theme_classic()
  }

  # Wide version: the three envelope models side by side (full text width), legend above in one row
  build_implied(implied_models) +
    facet_wrap(~ model, nrow = 1) +
    labs(colour = "Implied curve of\nworld-record holder over") + # two lines, like the two rows of the legend
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, title.position = "left")) +
    theme(
      legend.position = "top",
      legend.key.size = unit(0.3, "cm"),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 7),
      legend.margin = margin(0, 0, 0, 0),
      strip.text = element_text(size = 8)
    ) -> p

  p
  p %>% save_figure(fig_name = paste0("individual_curves_implied_", sx), width = fig_width, height = 3.15)
}


# ============================================================ #
# Check quoted in the Discussion (footnote): single power law versus single hyperbola, both fitted
# to the world records over 800 m to 10 km (printed only; no figures or tables)
# ============================================================ #
# These are the distances used by Black et al. (2026) to show the hyperbolic form of the world records:
# 800 m, 1000 m, 1500 m, the mile, 3000 m, 5000 m and 10,000 m (seven world records per sex).
# The world records over 1000 m, the mile and 3000 m are not part of world_records.csv (see data_cleaning.R);
# they are in world_records_extra.csv.

subset_disciplines <- c("800 Metres", "1000 Metres", "1500 Metres", "Mile", "3000 Metres", "5000 Metres", "10,000 Metres")

subset_wr_tbl <- bind_rows(
  world_records_tbl %>% filter(discipline %in% subset_disciplines) %>% select(discipline, athlete, sex, time, distance),
  read_csv(here("data", "derived", "world_records_extra.csv")) %>% select(discipline, athlete, sex, time, distance)
) %>%
  mutate(velocity = distance / time) %>%
  arrange(sex, distance)

cat("\n--- Single power law vs single hyperbola fitted to the world records over 800 m to 10 km (MAE [%]) ---\n")
subset_summary_tbl <- map_dfr(sex_levels, function(sx) {
  d <- subset_wr_tbl %>% filter(sex == sx)
  fit_hyp_single <- lm(velocity ~ I(1 / time), data = d)
  fit_pl_single <- lm(log(velocity) ~ log(distance), data = d)
  tibble(
    sex = sx,
    single_hyperbola_mae_pct = mean(abs(100 * (compute_velocity_hyperbola(d$distance, unname(coef(fit_hyp_single)[1]), unname(coef(fit_hyp_single)[2])) / d$velocity - 1))),
    single_power_law_mae_pct = mean(abs(100 * (exp(fitted(fit_pl_single)) / d$velocity - 1)))
  )
})
print(subset_summary_tbl)


# ------------------------------------------------------------ #
# Individual power laws fitted to the athletes' races, compared to our envelope
# (one figure, both sexes)
# ------------------------------------------------------------ #

build_fitted <- function() {
  world_records_tbl %>%
    with_labels() %>%
    ggplot(mapping = aes(x = distance, y = velocity)) +
    geom_path(
      data = individual_model_curves_tbl %>%
        filter(individual_model == "separate_pl") %>%
        mutate(colour_key = discipline_labels_short[match(discipline, discipline_levels)]) %>%
        with_labels(),
      mapping = aes(x = distance, y = velocity, group = discipline, colour = colour_key),
      linewidth = lw_thin,
      inherit.aes = FALSE
    ) +
    geom_path(
      data = model_curves_tbl %>% filter(model == "env_pl") %>% with_labels(),
      mapping = aes(colour = envelope_key(model)),
      linewidth = lw_env # envelope on top of the individual curves
    ) +
    geom_point(colour = model_colours[model_levels == "env_pl"], size = pt_main) +
    facet_wrap(~ sex) +
    scale_x_continuous(trans = "log", breaks = distance_breaks) +
    scale_y_continuous(trans = "log") +
    scale_colour_manual(values = curve_colour_values, breaks = discipline_labels_short) +
    coord_cartesian(xlim = distance_xlim, ylim = velocity_ylim) +
    labs(x = "Distance [m]", y = "Velocity [m/s]", colour = "Power law fitted to\npersonal records of\nworld-record\nholder over") +
    theme_classic()
}

save_variants(build_fitted, "individual_curves_fitted", small = FALSE)


# ------------------------------------------------------------ #
# Errors of the individual curves on the athletes' personal records
# (total error across all distances: one bar per individual curve and sex)
# ------------------------------------------------------------ #
# Only the personal records are used (see individual_errors_tbl above), not
# all of the athletes' races. Only the curves implied by the envelope models are
# shown: they are (apart from the record itself) out-of-sample predictions, whereas
# the power laws fitted to the athletes' own races are in-sample
# (their errors are in individual_error_summary_tbl but deliberately not plotted).

individual_error_summary_tbl %>%
  filter(str_starts(as.character(individual_model), "Implied")) %>%
  mutate(
    sex = factor(sex, levels = sex_levels, labels = sex_labels),
    individual_model = fct_drop(individual_model),
    label = paste0(sprintf("%.1f", mae_pct), "\\%")
  ) %>%
  ggplot(mapping = aes(x = mae_pct, y = fct_rev(individual_model), fill = individual_model)) +
  geom_col() +
  geom_text(mapping = aes(label = label), hjust = -0.15, size = 3) +
  facet_wrap(~ sex) +
  scale_fill_manual(values = setNames(individual_model_colours, individual_model_labels), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Mean absolute relative error of predicted velocity [\\%]", y = NULL) +
  theme_classic() -> p

p
p %>% save_figure(fig_name = "individual_errors", width = fig_width, height = 2.4)


# ------------------------------------------------------------ #
# Compare power-law estimates to the envelope model's implied
# per-record speed/endurance parameters, both sex_levels together.
# ------------------------------------------------------------ #

comparison_tbl <- individual_model_parameters_tbl %>%
  filter(individual_model %in% c("env_pl", "separate_pl")) %>%
  pivot_wider(names_from = individual_model, values_from = value) %>%
  mutate(parameter = paste0(str_to_title(parameter), " parameter"))

cor_tbl <- comparison_tbl %>%
  group_by(parameter) %>%
  summarise(r = cor(env_pl, separate_pl, use = "complete.obs"), .groups = "drop") %>%
  mutate(label = paste0("Correlation: ", sprintf("%.2f", r)))

cat("\n--- Correlations implied vs fitted (exclude_wr_race =", exclude_wr_race, ") ---\n"); print(cor_tbl %>% select(parameter, r))
bias_tbl <- comparison_tbl %>% group_by(parameter) %>%
  summarise(mean_implied = mean(env_pl), mean_separate = mean(separate_pl), mean_diff = mean(env_pl - separate_pl),
            mean_log_ratio = mean(log(env_pl / separate_pl)), n_above = sum(env_pl > separate_pl), n = n(), .groups = "drop")
cat("\n--- Bias implied vs individual ---\n"); print(bias_tbl)


# ------------------------------------------------------------ #
# Checks quoted in the appendix (printed only):
#  (a) IHC and Log2 envelopes with distance in m, km and miles (Yinger uses miles or km)
#  (b) Log2 envelope with a third parameter: fit, implied speed/endurance parameters, behaviour beyond the data
# ------------------------------------------------------------ #
mae_pct <- function(predicted, observed) 100 * mean(abs(pmax(predicted, 0) / observed - 1))
check_units <- c("1 m" = 1, "1 km" = 1000, "1 mile" = miles_in_m)
check_grid <- exp(seq(log(100), log(1e5), length.out = 500))

unit_check_tbl <- map_dfr(sex_levels, function(sx) {
  w <- world_records_tbl %>% filter(sex == sx)
  p <- personal_records_tbl %>% filter(sex == sx)
  map_dfr(names(check_units), function(un) {
    u <- check_units[[un]]
    fl <- fit_log2_unit(w$distance, w$velocity, u)
    fi <- fit_ihc_unit(w$distance, w$velocity, u)
    increasing <- w$distance[map_lgl(w$distance, function(d0) any(diff(compute_implied_velocity_ihc_unit(check_grid, d0, fi, u)) > 0))]
    tibble(
      sex = sx, unit = un,
      log2_b2 = fl[["b2"]],
      log2_wr = mae_pct(compute_velocity_log2_unit(w$distance, fl, u), w$velocity),
      log2_pr = mae_pct(compute_implied_velocity_log2_unit(p$distance, p$record_distance, fl, u), p$velocity),
      ihc_wr  = mae_pct(compute_velocity_ihc_unit(w$distance, fi, u), w$velocity),
      ihc_pr  = mae_pct(compute_implied_velocity_ihc_unit(p$distance, p$record_distance, fi, u), p$velocity),
      ihc_records_with_increasing_curves = paste(increasing, collapse = ", ")
    )
  })
})
cat("\n--- Checks (a): IHC and Log2 in other units of distance (MAE [%]; wr = world records, pr = personal records) ---\n")
print(unit_check_tbl, n = Inf, width = Inf)

# Log2 is an upper envelope only if b2 > 0 (convex). The least-squares b2 is negative in all three units above, and the
# least-squares criterion is convex in b2, so the fit constrained to b2 >= 0 has b2 = 0: a constant velocity.
constant_check_tbl <- map_dfr(sex_levels, function(sx) {
  w <- world_records_tbl %>% filter(sex == sx)
  p <- personal_records_tbl %>% filter(sex == sx)
  v0 <- exp(mean(log(w$velocity)))
  tibble(sex = sx, constant_velocity = v0, wr_mae = mae_pct(rep(v0, nrow(w)), w$velocity), pr_mae = mae_pct(rep(v0, nrow(p)), p$velocity))
})
cat("\n--- Log2 constrained to b2 >= 0 (upper envelope): constant velocity; MAE [%] ---\n")
print(constant_check_tbl, width = Inf)

free_fits <- map(setNames(sex_levels, sex_levels), function(sx) {
  w <- world_records_tbl %>% filter(sex == sx)
  fit_log2_free(w$distance, w$velocity)
})
free_check_tbl <- map_dfr(sex_levels, function(sx) {
  w <- world_records_tbl %>% filter(sex == sx)
  p <- personal_records_tbl %>% filter(sex == sx)
  f <- free_fits[[sx]]
  mara <- 42195; miles100 <- 100 * miles_in_m
  tibble(
    sex = sx,
    c2 = f[["c2"]], # > 0: convex, an upper envelope
    third_parameter_km = log2_free_minimum_distance(f) / 1000, # distance at which the envelope stops decreasing
    wr_mae = mae_pct(compute_velocity_log2_free(w$distance, f), w$velocity),
    pr_mae = mae_pct(compute_implied_velocity_log2_free(p$distance, p$record_distance, f), p$velocity),
    v_marathon = compute_velocity_log2_free(mara, f), v_100miles = compute_velocity_log2_free(miles100, f),
    ratio_100miles_to_marathon = v_100miles / v_marathon,
    ours_v_marathon = compute_velocity(mara, theta_list[[sx]]), ours_v_100miles = compute_velocity(miles100, theta_list[[sx]]),
    record_marathon = w$velocity[w$discipline == "Marathon"],
    ratio_100miles_to_record_marathon = v_100miles / w$velocity[w$discipline == "Marathon"]
  )
})
cat("\n--- Checks (b): Log2 envelope with a third parameter ---\n")
print(free_check_tbl, width = Inf)

free_implied_tbl <- map_dfr(sex_levels, function(sx) {
  w <- world_records_tbl %>% filter(sex == sx)
  ip <- compute_implied_parameters_log2_free(w$distance, free_fits[[sx]])
  tibble(sex = sx, discipline = w$discipline, `Speed parameter` = ip$speed, `Endurance parameter` = ip$endurance)
}) %>%
  pivot_longer(c(`Speed parameter`, `Endurance parameter`), names_to = "parameter", values_to = "log2_free")
free_comparison_tbl <- comparison_tbl %>% inner_join(free_implied_tbl, by = c("sex", "discipline", "parameter"))
cat("\n--- Correlation of implied with separately fitted parameters (pooled over both sexes) ---\n")
print(free_comparison_tbl %>% group_by(parameter) %>%
  summarise(n = sum(!is.na(separate_pl)), r_ours = cor(env_pl, separate_pl, use = "complete.obs"),
            r_log2_free = cor(log2_free, separate_pl, use = "complete.obs"), .groups = "drop"))
cat("\n--- Marathon record holders: implied (ours, Log2 with third parameter) and separately fitted parameters ---\n")
print(free_comparison_tbl %>% filter(discipline == "Marathon") %>% select(sex, parameter, ours = env_pl, log2_free, separate = separate_pl))
cor_tbl

build_parameter_comparison <- function(parameters) {
  comparison_tbl %>%
    filter(parameter %in% parameters) %>%
    mutate(discipline = ordered(discipline, levels = discipline_levels, labels = discipline_labels_short)) %>%
    ggplot(mapping = aes(x = env_pl, y = separate_pl, colour = sex)) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      colour = "grey50"
    ) +
    geom_point(size = 2) +
    ggrepel::geom_text_repel(
      mapping = aes(label = discipline),
      size = 3,
      show.legend = FALSE
    ) +
    geom_text(
      data = cor_tbl %>% filter(parameter %in% parameters),
      mapping = aes(x = -Inf, y = Inf, label = label),
      inherit.aes = FALSE, hjust = -0.15, vjust = 1.5, colour = "black"
    ) +
    facet_wrap(~ parameter, scales = "free") +
    scale_colour_manual(breaks = sex_levels, labels = sex_labels, values = sex_colours) +
    scale_x_continuous(expand = expansion(mult = 0.3, add = 0)) +
    scale_y_continuous(expand = expansion(mult = 0.3, add = 0)) +
    labs(
      x = individual_model_labels_alt[["env_pl"]],
      y = individual_model_labels_alt[["separate_pl"]],
      colour = "Sex"
    ) +
    theme_classic()
}

build_parameter_comparison(unique(comparison_tbl$parameter)) -> p
p
p %>% save_figure(fig_name = "parameter_comparison", width = fig_width, height = 3.4)


# ------------------------------------------------------------ #
# The manifold on which the envelope model predicts the
# speed and endurance parameters should lie
# ------------------------------------------------------------ #
manifold_tbl <- map_dfr(sex_levels, function(sx) {
  theta <- theta_list[[sx]]
  lambda_grid <- exp(seq(log(1e-4), log(1e8), length.out = 600))
  tibble(
    sex       = sx,
    speed     = compute_speed_parameter(lambda_grid, theta),
    endurance = compute_endurance_parameter(lambda_grid, theta)
  )
})

discipline_labels_tex <- str_replace(discipline_levels, " Metres", "\\\\,m")

separate_points_tbl <- individual_model_parameters_tbl %>%
  filter(individual_model == "separate_pl") %>%
  pivot_wider(names_from = parameter, values_from = value) %>%
  mutate(discipline = factor(discipline, levels = discipline_levels, labels = discipline_labels_tex))

# The endurance parameter of the envelope model stays below E_inf = 1 / (1 + p2) (approached as lambda -> infinity)
E_inf_tbl <- tibble(sex = sex_levels, E_inf = map_dbl(sex_levels, function(sx) 1 / (1 + theta_list[[sx]][4])))

# arrow from the text label to the curve (first panel only): points at the curve at endurance parameter 0.80
manifold_arrow_tbl <- local({
  d <- manifold_tbl %>% filter(sex == sex_levels[1])
  e_end <- 0.832 # between the 200 m and 400 m points (a bit closer to 200 m)
  # the arrow leaves the bottom of the text (a little below it) and stops a little above the curve (no contact)
  tibble(sex = sex_levels[1], x = 0.885, y = 18.3, xend = e_end + 0.002, yend = approx(d$endurance, d$speed, xout = e_end)$y + 0.3)
})

build_manifold <- function() {
  manifold_tbl %>%
    with_labels() %>%
    ggplot(aes(x = endurance, y = speed)) +
    geom_vline(
      data = E_inf_tbl %>% with_labels(),
      mapping = aes(xintercept = E_inf),
      linetype = "dotted", colour = "grey50"
    ) +
    geom_path() +
    geom_point(
      data = separate_points_tbl %>% with_labels(),
      mapping = aes(colour = discipline),
      size = 2,
      show.legend = FALSE
    ) +
    geom_text( # says what the curve is (first panel only): placed clear of the curve, with an arrow pointing to it
      data = tibble(sex = sex_levels[1]) %>% with_labels(),
      mapping = aes(label = "Implied by our\nenvelope model"),
      x = 0.885, y = 19.5, hjust = 0.5, vjust = 0.5, size = 3, lineheight = lineheight_default,
      inherit.aes = FALSE
    ) +
    geom_curve(
      data = manifold_arrow_tbl %>% with_labels(),
      mapping = aes(x = x, y = y, xend = xend, yend = yend),
      curvature = -0.45, colour = "black", linewidth = 0.4,
      arrow = arrow(length = unit(0.14, "cm"), type = "closed"),
      inherit.aes = FALSE
    ) +
    ggrepel::geom_text_repel(
      data = separate_points_tbl %>% with_labels(),
      mapping = aes(colour = discipline, label = discipline),
      size = 3,
      show.legend = FALSE
    ) +
    facet_wrap(~sex) +
    scale_colour_manual(
      values = unname(discipline_colours),
      breaks = discipline_labels_tex
    ) +
    coord_cartesian(xlim = c(0.75, 1.03), ylim = c(4.5, 20)) +
    labs(x = "Endurance parameter", y = "Speed parameter") +
    theme_classic()
}

# (the points are labelled directly; the legend says what the curve and the points are; only the combined figure)
save_variants(build_manifold, "manifold", wide_height = 3.4, small = FALSE)



# ============================================================ #
# Numbers quoted in the paper that are not in a table (printed only)
# ============================================================ #

cat("\n=== Numbers quoted in the paper ===\n")

# --- Our envelope: implied speed and endurance parameters (Section 4 and Appendix) ---
cat("\nSpeed parameter: distance (m) at which it peaks, and its endurance range from 200 m to the marathon\n")
for (sx in sex_levels) {
  grid <- exp(seq(log(1), log(1000), length.out = 200001))
  speed_grid <- compute_implied_parameters(grid, theta_list[[sx]])$speed
  endurance_ends <- compute_implied_parameters(c(200, 42195), theta_list[[sx]])$endurance
  cat(sx, "| speed parameter peaks at", round(grid[which.max(speed_grid)], 1), "m",
      "| endurance parameter at 200 m and marathon:", round(endurance_ends, 2), "\n")
}

# --- IHC envelope: fitted beta and where the implied individual curves can increase (Appendix) ---
# The slope of the implied curve of a record holder over distance D0 is proportional to f(D) - 1/D0 (D in miles).
cat("\nIHC envelope: beta (mph per unit of arcsch(distance in miles))\n")
for (sx in sex_levels) {
  d <- world_records_tbl %>% filter(sex == sx)
  cat(sx, "| beta =", round(fit_ihc_envelope(d$distance, d$velocity)[["beta"]], 2), "\n")
}
ihc_f <- function(D) D / (sqrt(1 + D^2) * (1 + sqrt(1 + D^2)))
ihc_max <- optimize(ihc_f, c(0.01, 100), maximum = TRUE)
cat("max of f:", round(ihc_max$objective, 3), "at", round(ihc_max$maximum, 2), "miles",
    "| increasing curves for D0 >", round(1 / ihc_max$objective, 2), "miles =",
    round(1 / ihc_max$objective * miles_in_m / 1000, 1), "km\n")
marathon_miles <- 42195 / miles_in_m
increase_from <- uniroot(function(D) ihc_f(D) - 1 / marathon_miles, c(1e-6, ihc_max$maximum))$root
increase_to   <- uniroot(function(D) ihc_f(D) - 1 / marathon_miles, c(ihc_max$maximum, 1000))$root
cat("implied curve of the marathon world-record holder increases between",
    round(increase_from * miles_in_m), "m and", round(increase_to * miles_in_m / 1000, 1), "km\n")

# --- Date-weighting check (Appendix): effective number of personal records per athlete ---
# Weights as in Drake et al. (2025): 1 / max(|days between the race and the world-record race|, 1).
# Effective number of records (Kish): (sum of weights)^2 / sum of squared weights.
cat("\nDate weighting: number of personal records and effective number per athlete (main fitting set)\n")
effective_n <- function(w) sum(w)^2 / sum(w^2)
date_weighting_tbl <- individual_athletes_tbl %>%
  group_by(sex, discipline, athlete, distance) %>%
  slice_max(velocity, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  left_join(dominated_tbl, by = c("sex", "discipline", "athlete", "distance")) %>%
  filter(!dominated, distance >= 200) %>%
  mutate(w = 1 / pmax(abs(date_diff), 1)) %>%
  group_by(sex, discipline) %>%
  summarise(n_records = n(), n_effective = effective_n(w), .groups = "drop")
cat("median over athletes: records", median(date_weighting_tbl$n_records),
    "| effective", round(median(date_weighting_tbl$n_effective), 1), "\n")




# ============================================================ #
# LEGACY (not run): earlier analyses of the log-log quadratic ("Log2")
# envelope, leave-one-record-out checks and the out-of-range (ultra) check.
# Kept verbatim from the previous version of this file. NOTE: they use the
# OLD model names (e.g. model == "envelope"); the new names are in utils.R
# ("envelope" -> "env_pl", "cp" -> "hyp"), and miles_in_m, mph_per_ms and
# arcsch() are now defined in other_models.R.
# ============================================================ #
#
#
#
# # ============================================================ #
# # Quadratic-in-log-log envelope (Yinger's power-law special case)
# # vs. our envelope model, fitted to the world records only
# # ============================================================ #
# # Yinger's "Log2" family: individual curves are power laws whose
# # log-log intercept is quadratic in the slope  =>  the envelope is
# # a parabola in (log D, log V).
# #   unconstrained:   log V = b0 + b1 * x + b2 * x^2,  x = log(D)
# #   Yinger (c1 = 0): log V = b0 + b2 * x^2,           x = log(D / unit)
# #                    (vertex fixed at D = unit => depends on the unit)
# # A valid UPPER envelope of power laws needs b2 > 0 (convex).
#
# miles_in_m <- 1609.344
# units_m    <- c("1 m" = 1, "1 km" = 1000, "1 mile" = miles_in_m)
#
# quad_summary_tbl <- map_dfr(sex_levels, function(sx) {
#   d <- world_records_tbl %>% filter(sex == sx)
#   n <- nrow(d)
#
#   sse_env <- sum((d$log_velocity - compute_log_velocity(d$log_distance, theta_list[[sx]]))^2)
#   fit_q   <- lm(log_velocity ~ log_distance + I(log_distance^2), data = d)
#   b       <- unname(coef(fit_q))
#   vertex  <- if (b[3] != 0) exp(-b[2] / (2 * b[3])) else NA_real_
#
#   fits_c1 <- imap_dfr(units_m, function(u, u_name) {
#     fit_c <- lm(log_velocity ~ I(log(distance / u)^2), data = d)
#     tibble(
#       model = paste0("quadratic, vertex fixed at ", u_name),
#       k = 2, sse = sum(residuals(fit_c)^2),
#       b2 = unname(coef(fit_c)[2]), vertex_m = u
#     )
#   })
#
#   bind_rows(
#     tibble(model = "envelope (ours)", k = 4, sse = sse_env, b2 = NA_real_, vertex_m = NA_real_),
#     tibble(model = "quadratic, free vertex", k = 3, sse = sum(residuals(fit_q)^2),
#            b2 = b[3], vertex_m = vertex),
#     fits_c1
#   ) %>%
#     mutate(
#       sex = sx, n = n,
#       rmse_log = sqrt(sse / n),   # roughly relative error in velocity
#       aic = n * log(sse / n) + 2 * k
#     ) %>%
#     select(sex, model, k, sse, rmse_log, aic, b2, vertex_m)
# })
# print(quad_summary_tbl, n = Inf, width = Inf)
# # Read: b2 > 0 convex (valid upper envelope), b2 < 0 concave (only a
# # *lower* envelope of power laws). vertex_m = distance (m) where the
# # fitted parabola turns around; it should lie far beyond the marathon
# # (42195 m) for the model to be usable.
#
# # ------------------------------------------------------------ #
# # Curves on the grid and implied (speed, endurance) at each record
# # ------------------------------------------------------------ #
# quad_curves_tbl <- map_dfr(sex_levels, function(sx) {
#   d <- world_records_tbl %>% filter(sex == sx)
#   fit_q <- lm(log_velocity ~ log_distance + I(log_distance^2), data = d)
#   b <- unname(coef(fit_q))
#   # Valid power-law tangents need slope <= 0, so the upper envelope is the
#   # parabola up to its vertex and constant (E = 1) beyond it.
#   x_vertex <- if (b[3] > 0) -b[2] / (2 * b[3]) else Inf
#   x_eval   <- pmin(log(distance_grid), x_vertex)
#   tibble(
#     sex = sx, distance = distance_grid,
#     velocity = exp(predict(fit_q, newdata = tibble(log_distance = x_eval))),
#     model = "quadratic"
#   )
# })
#
# quad_implied_tbl <- map_dfr(sex_levels, function(sx) {
#   d <- world_records_tbl %>% filter(sex == sx)
#   fit_q <- lm(log_velocity ~ log_distance + I(log_distance^2), data = d)
#   b <- unname(coef(fit_q))
#   x <- d$log_distance
#   s <- b[2] + 2 * b[3] * x                  # tangent slope = 1 - 1/E
#   E <- 1 / (1 - s)                          # valid in (0, 1] only if s <= 0
#   a <- fitted(fit_q) - s * x                # tangent intercept = log(S) / E
#   imp_env <- compute_implied_parameters(d$distance, theta_list[[sx]])
#   tibble(
#     sex = sx, discipline = d$discipline, distance = d$distance,
#     endurance_quad = E, speed_quad = exp(E * a),
#     endurance_env = imp_env$endurance, speed_env = imp_env$speed
#   )
# })
# print(quad_implied_tbl, n = Inf, width = Inf)
#
# # ------------------------------------------------------------ #
# # Plot: records, envelope model, quadratic (log-log axes)
# # ------------------------------------------------------------ #
# bind_rows(
#   model_curves_tbl %>% filter(model == "envelope") %>% select(sex, distance, velocity, model),
#   quad_curves_tbl
# ) %>%
#   ggplot(aes(x = distance, y = velocity, colour = model)) +
#   geom_line() +
#   geom_point(data = world_records_tbl, aes(x = distance, y = velocity),
#              inherit.aes = FALSE, colour = "black") +
#   facet_wrap(~ sex) +
#   scale_x_log10() + scale_y_log10() +
#   labs(x = "Distance (m)", y = "Velocity (m/s)", colour = NULL)
#
#
# # ------------------------------------------------------------ #
# # Which model's implied individual power laws are closer to the
# # separately fitted ones (separate_pl_parameters_tbl)?
# # ------------------------------------------------------------ #
# log_pl <- function(d, S, E) log(S) / E + (1 - 1 / E) * log(d)
#
# mean_log_gap <- function(distance, S1, E1, S2, E2, k = 3, n = 50) {
#   d <- exp(seq(log(distance / k), log(distance * k), length.out = n))
#   mean(abs(log_pl(d, S1, E1) - log_pl(d, S2, E2)))
# }
#
# compare_individual_tbl <- quad_implied_tbl %>%
#   left_join(
#     separate_pl_parameters_tbl %>%
#       rename(speed_sep = speed, endurance_sep = endurance),
#     by = c("discipline", "sex")
#   ) %>%
#   filter(!is.na(speed_sep)) %>%
#   rowwise() %>%
#   mutate(
#     gap_env  = mean_log_gap(distance, speed_env,  endurance_env,  speed_sep, endurance_sep),
#     gap_quad = mean_log_gap(distance, speed_quad, endurance_quad, speed_sep, endurance_sep)
#   ) %>%
#   ungroup()
#
# print(compare_individual_tbl %>%
#         select(sex, discipline, endurance_sep, endurance_env, endurance_quad,
#                gap_env, gap_quad),
#       n = Inf, width = Inf)
#
# compare_individual_tbl %>%
#   group_by(sex) %>%
#   summarise(
#     mean_gap_env  = mean(gap_env),
#     mean_gap_quad = mean(gap_quad),
#     n_env_closer  = sum(gap_env < gap_quad),
#     n = n()
#   ) %>%
#   print()
#
#
#
#
#
#
#
# # ============================================================ #
# # Leave-one-record-out: boundary stability of
# #   - ours (envelope), - free-vertex quadratic, - Yinger's IHC
# # ============================================================ #
# arcsch     <- function(d) log((1 + sqrt(1 + d^2)) / d)
# mph_per_ms <- 2.236936
# # miles_in_m is defined in the previous block (1609.344)
#
# # Quadratic in log-log, restricted to valid power-law tangents
# # (slope <= 0): parabola up to its vertex, constant (E = 1) beyond.
# fit_quad_wr <- function(d) {
#   fit <- lm(log_velocity ~ log_distance + I(log_distance^2), data = d)
#   b <- unname(coef(fit))
#   x_vertex <- if (b[3] > 0) -b[2] / (2 * b[3]) else Inf
#   list(
#     vertex_m  = exp(x_vertex),
#     log_vel   = function(x) unname(predict(fit, newdata = tibble(log_distance = pmin(x, x_vertex)))),
#     endurance = function(x) {
#       s <- b[2] + 2 * b[3] * pmin(x, x_vertex)   # slope = 1 - 1/E
#       1 / (1 - s)
#     }
#   )
# }
#
# # Yinger's IHC model: speed (mph) regressed on arcsch(distance in miles)
# fit_ihc_wr <- function(d) {
#   dd  <- tibble(v = d$velocity * mph_per_ms, ihc = arcsch(d$distance / miles_in_m))
#   fit <- lm(v ~ ihc, data = dd)
#   list(
#     alpha_ms = unname(coef(fit)[1]) / mph_per_ms,   # asymptotic speed (m/s)
#     log_vel  = function(x) {
#       v_mph <- unname(predict(fit, newdata = tibble(ihc = arcsch(exp(x) / miles_in_m))))
#       log(v_mph / mph_per_ms)
#     }
#   )
# }
#
# ref_distances <- c(10000, 42195)
#
# loo_tbl <- map_dfr(sex_levels, function(sx) {
#   d_all <- world_records_tbl %>% filter(sex == sx)
#
#   map_dfr(c("(none)", d_all$discipline), function(left_out) {
#     d    <- if (left_out == "(none)") d_all else d_all %>% filter(discipline != left_out)
#     held <- d_all %>% filter(discipline == left_out)      # 0 rows if nothing left out
#     x_h  <- if (nrow(held) == 1) held$log_distance else NA_real_
#     y_h  <- if (nrow(held) == 1) held$log_velocity else NA_real_
#
#     q  <- fit_quad_wr(d)
#     ih <- fit_ihc_wr(d)
#
#     theta <- tryCatch(fit_envelope_model(d$log_distance, d$log_velocity)$par,
#                       error = function(e) rep(NA_real_, 4))
#     env_E <- tryCatch(compute_implied_parameters(ref_distances, theta)$endurance,
#                       error = function(e) rep(NA_real_, 2))
#     env_pred <- tryCatch(compute_log_velocity(x_h, theta), error = function(e) NA_real_)
#
#     tibble(
#       sex = sx, left_out = left_out,
#       model = c("envelope (ours)", "quadratic", "IHC (Yinger)"),
#       E_10km     = c(env_E[1], q$endurance(log(ref_distances[1])), NA_real_),
#       E_marathon = c(env_E[2], q$endurance(log(ref_distances[2])), NA_real_),
#       vertex_m   = c(NA_real_, q$vertex_m, NA_real_),
#       asymptote_ms = c(NA_real_, NA_real_, ih$alpha_ms),
#       pred_err   = c(env_pred - y_h, q$log_vel(x_h) - y_h, ih$log_vel(x_h) - y_h)
#     )
#   })
# })
#
# print(loo_tbl, n = Inf, width = Inf)
#
# rng_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
# rng_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
#
# loo_summary_tbl <- loo_tbl %>%
#   group_by(sex, model) %>%
#   summarise(
#     E_10km_min     = rng_min(E_10km),     E_10km_max     = rng_max(E_10km),
#     E_marathon_min = rng_min(E_marathon), E_marathon_max = rng_max(E_marathon),
#     vertex_min     = rng_min(vertex_m),   vertex_max     = rng_max(vertex_m),
#     loo_rmse       = sqrt(mean(pred_err^2, na.rm = TRUE)),
#     loo_max_abs    = max(abs(pred_err), na.rm = TRUE),
#     .groups = "drop"
#   )
# print(loo_summary_tbl, n = Inf, width = Inf)
#
#
#
#
#
#
# # ------------------------------------------------------------ #
# # Out-of-range check: 50 km and 100 km road records
# # (requires fit_quad_wr(), fit_ihc_wr() from the leave-one-out block)
# # ------------------------------------------------------------ #
# ultra_wr_tbl <- tribble(
#   ~sex, ~distance, ~time,
#   "m",  50000,   9523,    # 2:38:43 Albertson
#   "m",  100000,  21935,   # 6:05:35 Sorokin
#   "f",  50000,   10794,   # 2:59:54 Linden (mixed); women-only 3:00:30 Seifu = 10830 s
#   "f",  100000,  23591    # 6:33:11 Abe
# ) %>%
#   mutate(velocity_obs = distance / time)
#
# ultra_distances <- c(50000, 100000)
#
# ultra_pred_tbl <- map_dfr(sex_levels, function(sx) {
#   d  <- world_records_tbl %>% filter(sex == sx)
#   q  <- fit_quad_wr(d)
#   ih <- fit_ihc_wr(d)
#   x  <- log(ultra_distances)
#   tibble(
#     sex = sx, distance = ultra_distances,
#     velocity_env  = compute_velocity(ultra_distances, theta_list[[sx]]),
#     velocity_quad = exp(q$log_vel(x)),
#     velocity_ihc  = exp(ih$log_vel(x))
#   )
# }) %>%
#   left_join(ultra_wr_tbl, by = c("sex", "distance")) %>%
#   mutate(
#     err_env  = log(velocity_env  / velocity_obs),
#     err_quad = log(velocity_quad / velocity_obs),
#     err_ihc  = log(velocity_ihc  / velocity_obs)
#   )
# print(ultra_pred_tbl, width = Inf)
