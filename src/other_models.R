# ============================================================ #
# Alternative envelope models for the world records
#   (1) IHC envelope of Yinger
#   (2) Log2 envelope of Yinger
# For both we need: fitting, the model curve (the envelope itself) and
# the individual curve implied by the envelope at a given record.
# ============================================================ #

miles_in_m <- 1609.344
mph_per_ms <- 2.236936


# ============================================================ #
# (1) IHC envelope (Yinger)
# ============================================================ #
# Envelope:   speed [mph] = alpha + beta * arcsch(distance [miles])
# Individual curves (one for each tangent distance d0, in miles):
#   speed [mph] = alpha + beta * (1 - d / d0 + log(1 / d0) + log(1 + sqrt(1 + d^2)))
# These curves are almost linear in distance and become negative
# far away from the tangent distance.
#
# NOTE (monotonicity): the slope of an individual curve with respect to d is
#   beta * (f(d) - 1 / d0),   f(d) = d / (sqrt(1 + d^2) * (1 + sqrt(1 + d^2))),
# and f has its maximum, 0.300, at d = 1.27 miles. Hence an individual curve is
# decreasing at ALL distances only if the tangent distance d0 is at most
# 1 / 0.300 = 3.33 miles (about 5.4 km). For world-record holders over 10,000 m,
# the half marathon and the marathon the implied curves INCREASE with distance
# over a wide range of shorter distances (up to roughly their own record distance).

arcsch <- function(d) log((1 + sqrt(1 + d^2)) / d)

# distance in metres, velocity in m/s; returns c(alpha, beta) in mph
fit_ihc_envelope <- function(distance, velocity) {
  fit <- lm(
    v ~ x,
    data = tibble(v = velocity * mph_per_ms, x = arcsch(distance / miles_in_m))
  )
  c(alpha = unname(coef(fit)[1]), beta = unname(coef(fit)[2]))
}

# the envelope itself; returns m/s
compute_velocity_ihc <- function(distance, par) {
  (par[["alpha"]] + par[["beta"]] * arcsch(distance / miles_in_m)) / mph_per_ms
}

# the individual curve touching the envelope at tangent_distance;
# returns m/s (can be <= 0 far away from the tangent distance)
compute_implied_velocity_ihc <- function(distance, tangent_distance, par) {
  d  <- distance / miles_in_m
  d0 <- tangent_distance / miles_in_m
  (par[["alpha"]] + par[["beta"]] * (1 - d / d0 + log(1 / d0) + log(1 + sqrt(1 + d^2)))) / mph_per_ms
}


# Hyperbola (critical-power model): velocity with parameters (cs, dprime); NA if distance <= dprime.
# Used only by the printed check of single power law versus single hyperbola over 800 m to 10 km in main.R.
compute_velocity_hyperbola <- function(distance, cs, dprime) {
  ifelse(distance > dprime, cs / (1 - dprime / distance), NA_real_)
}

# ============================================================ #
# (2) Log2 envelope (Yinger)
# ============================================================ #
# Individual curves are power laws whose log--log intercept is quadratic in
# their slope. Their envelope is a parabola in (log distance, log velocity):
#   log velocity = b0 + b2 * x^2,   x = log(distance / unit)
# It has no linear term, so the fit depends on the unit of distance (here: 1 m, the most
# favourable of 1 m, 1 km and 1 mile; see the checks at the end of this file).
# The individual (power-law) curve touching the envelope at tangent_distance is the
# tangent line of the parabola in log--log coordinates. Fitted to the world records,
# b2 < 0: the parabola is concave, so it is a LOWER envelope of its tangent lines, i.e.,
# the implied curves lie above the envelope at all other distances.

log2_unit <- 1 # metres

fit_log2_envelope <- function(distance, velocity) {
  fit <- lm(y ~ I(x^2), data = tibble(y = log(velocity), x = log(distance / log2_unit)))
  c(b0 = unname(coef(fit)[1]), b2 = unname(coef(fit)[2]))
}

# the envelope itself; returns m/s
compute_velocity_log2 <- function(distance, par) {
  exp(par[["b0"]] + par[["b2"]] * log(distance / log2_unit)^2)
}

# the power law touching the envelope at tangent_distance; returns m/s
compute_implied_velocity_log2 <- function(distance, tangent_distance, par) {
  x0 <- log(tangent_distance / log2_unit)
  exp(par[["b0"]] + par[["b2"]] * x0^2 + 2 * par[["b2"]] * x0 * (log(distance) - log(tangent_distance)))
}


# ============================================================ #
# (4) Checks for the appendix
#   - IHC and Log2 envelopes in other units of distance (Yinger measures distance in miles or km)
#   - Log2 envelope with a third parameter (a linear term): log velocity is then a general quadratic
#     in log distance, and the distance at which it stops decreasing is a free parameter
# All distances in metres, velocities in m/s. The results are printed by main.R.
# ============================================================ #

# --- IHC and Log2 with an arbitrary unit of distance (in metres) ---
fit_ihc_unit <- function(distance, velocity, unit) {
  fit <- lm(v ~ x, data = tibble(v = velocity, x = arcsch(distance / unit)))
  c(alpha = unname(coef(fit)[1]), beta = unname(coef(fit)[2]))
}
compute_velocity_ihc_unit <- function(distance, par, unit) par[["alpha"]] + par[["beta"]] * arcsch(distance / unit)
compute_implied_velocity_ihc_unit <- function(distance, tangent_distance, par, unit) {
  d  <- distance / unit
  d0 <- tangent_distance / unit
  par[["alpha"]] + par[["beta"]] * (1 - d / d0 + log(1 / d0) + log(1 + sqrt(1 + d^2)))
}

fit_log2_unit <- function(distance, velocity, unit) {
  fit <- lm(y ~ I(x^2), data = tibble(y = log(velocity), x = log(distance / unit)))
  c(b0 = unname(coef(fit)[1]), b2 = unname(coef(fit)[2]))
}
compute_velocity_log2_unit <- function(distance, par, unit) exp(par[["b0"]] + par[["b2"]] * log(distance / unit)^2)
compute_implied_velocity_log2_unit <- function(distance, tangent_distance, par, unit) {
  x0 <- log(tangent_distance / unit)
  exp(par[["b0"]] + par[["b2"]] * x0^2 + 2 * par[["b2"]] * x0 * (log(distance) - log(tangent_distance)))
}

# --- Log2 envelope with a third parameter ---
# log V = c0 + c1 * x + c2 * x^2,  x = log(distance / 1 km).  Convex (c2 > 0) means an upper envelope.
# The curve is lowest at distance 1 km * exp(-c1 / (2 * c2)): beyond it the envelope INCREASES.
fit_log2_free <- function(distance, velocity) {
  cf <- coef(lm(y ~ x + I(x^2), data = tibble(y = log(velocity), x = log(distance / 1000))))
  c(c0 = unname(cf[1]), c1 = unname(cf[2]), c2 = unname(cf[3]))
}
compute_velocity_log2_free <- function(distance, par) {
  x <- log(distance / 1000)
  exp(par[["c0"]] + par[["c1"]] * x + par[["c2"]] * x^2)
}
log2_free_minimum_distance <- function(par) 1000 * exp(-par[["c1"]] / (2 * par[["c2"]]))

# tangent power law at tangent_distance: velocity = C * distance^(-p); returns exponent p, constant C
compute_implied_power_law_log2_free <- function(tangent_distance, par) {
  x0 <- log(tangent_distance / 1000)
  y0 <- par[["c0"]] + par[["c1"]] * x0 + par[["c2"]] * x0^2
  s  <- par[["c1"]] + 2 * par[["c2"]] * x0
  list(p = -s, log_C = y0 - s * log(tangent_distance))
}
compute_implied_velocity_log2_free <- function(distance, tangent_distance, par) {
  pl <- compute_implied_power_law_log2_free(tangent_distance, par)
  exp(pl$log_C - pl$p * log(distance))
}
# the same (speed, endurance) parameters as for our model: E = 1 / (1 + p), S = C^E
compute_implied_parameters_log2_free <- function(tangent_distance, par) {
  pl <- compute_implied_power_law_log2_free(tangent_distance, par)
  E <- 1 / (1 + pl$p)
  list(speed = exp(pl$log_C * E), endurance = E)
}
