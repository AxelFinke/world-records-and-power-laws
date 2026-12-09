# ============================================================ #
# The envelope model: a sum of two power laws
# ============================================================ #
# Envelope (velocity as a function of distance D):
#
#   V(D) = A1 * D^(-p1) + A2 * D^(-p2),      A1, A2 > 0,  p1 > p2 > 0,
#
# with parameters theta = (A1, p1, A2, p2). It is the upper envelope of the individual
# power laws V = S^(1/E) D^(1 - 1/E), indexed by the specialisation lambda > 0:
#
#   weights  w1 = 1 / (1 + lambda),  w2 = lambda / (1 + lambda)
#   p_lambda = w1 * p1 + w2 * p2,    C_lambda = (A1 / w1)^w1 * (A2 / w2)^w2
#   power law of athlete lambda:     V = C_lambda * D^(-p_lambda)
#   endurance parameter:             E_lambda = 1 / (1 + p_lambda)
#   speed parameter:                 S_lambda = C_lambda^(E_lambda)
#
# By the weighted AM-GM inequality, A1 D^(-p1) + A2 D^(-p2) >= C_lambda D^(-p_lambda) for every
# D and lambda, with equality iff A2 D^(-p2) / (A1 D^(-p1)) = lambda, i.e.
#
#   lambda(D) = (A2 / A1) * D^(p1 - p2)       (strictly increasing in D).
#
# So every distance has exactly one power law touching the envelope (closed form, no solver), and
# E_lambda increases from 1 / (1 + p1) (lambda -> 0) to 1 / (1 + p2) < 1 (lambda -> infinity).
#
# Properties: smooth for all parameter values; V -> infinity as D -> 0, but the distance D(T) covered
# in time T satisfies D(T) <= ((A1 + A2) T)^(1/(1+p1)) -> 0 as T -> 0 (for D <= 1 unit; no teleportation);
# V -> 0 as D -> infinity (no infinite endurance). The speed parameter S_lambda increases as distance falls except at very short
# distances (below about 22 m with the fitted values), where it declines again: with
# E bounded below (no teleportation) and S monotone in E, a distinct power law at every distance
# is impossible (see the paper).

# xlogy-type helper: w * log(a / w), equal to 0 at w = 0
w_log_a_over_w <- function(w, a) ifelse(w > 0, w * log(a / w), 0)

# index of the power law touching the envelope at the given log-distance
compute_submodel <- function(log_distance, theta) {
  A1 <- theta[1]; p1 <- theta[2]; A2 <- theta[3]; p2 <- theta[4]
  exp(log(A2 / A1) + (p1 - p2) * log_distance)
}

# distance at which the power law with index lambda touches the envelope
compute_touching_distance <- function(submodel, theta) {
  A1 <- theta[1]; p1 <- theta[2]; A2 <- theta[3]; p2 <- theta[4]
  exp((log(submodel) + log(A1 / A2)) / (p1 - p2))
}

compute_exponent <- function(submodel, theta) { # p_lambda = 1 / E_lambda - 1
  p1 <- theta[2]; p2 <- theta[4]
  (p1 + submodel * p2) / (1 + submodel)
}

compute_log_constant <- function(submodel, theta) { # log C_lambda
  A1 <- theta[1]; A2 <- theta[3]
  w1 <- 1 / (1 + submodel); w2 <- submodel / (1 + submodel)
  w_log_a_over_w(w1, A1) + w_log_a_over_w(w2, A2)
}

compute_endurance_parameter <- function(submodel, theta) {
  1 / (1 + compute_exponent(submodel, theta))
}

compute_speed_parameter <- function(submodel, theta) {
  exp(compute_log_constant(submodel, theta) * compute_endurance_parameter(submodel, theta))
}

compute_log_velocity <- function(log_distance, theta) {
  a <- log(theta[1]) - theta[2] * log_distance
  b <- log(theta[3]) - theta[4] * log_distance
  pmax(a, b) + log1p(exp(-abs(a - b)))
}

compute_velocity <- function(distance, theta) {
  exp(compute_log_velocity(log(distance), theta))
}

compute_implied_parameters <- function(distance, theta) {
  submodels <- compute_submodel(log(distance), theta)
  list(speed = compute_speed_parameter(submodels, theta), endurance = compute_endurance_parameter(submodels, theta))
}

# Unconstrained parametrisation used by the optimiser: u = (log A1, log(p1 - p2), log p2, log A2)
theta_from_u <- function(u) c(exp(u[1]), exp(u[3]) + exp(u[2]), exp(u[4]), exp(u[3]))

compute_sse <- function(theta, log_distance, log_velocity) {
  if (any(!is.finite(theta)) || theta[1] <= 0 || theta[3] <= 0 || theta[4] <= 0 || theta[2] <= theta[4]) return(1e10)
  sum((log_velocity - compute_log_velocity(log_distance, theta))^2)
}

# Multi-start Nelder-Mead from reproducible random starts (restarts agree to optimiser tolerance)
starts_default <- {
  set.seed(1)
  lapply(seq_len(60), function(i) c(runif(1, 1, 6), log(runif(1, 0.05, 0.8)), log(runif(1, 0.005, 0.3)), runif(1, 0, 4)))
}

fit_envelope_model <- function(log_distance_data, log_velocity_data, starts = starts_default) {
  obj <- function(u) compute_sse(theta_from_u(u), log_distance_data, log_velocity_data)
  best <- NULL
  for (start in starts) {
    ft <- tryCatch(optim(start, obj, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-14)),
                   error = function(e) NULL)
    if (is.null(ft)) next
    ft <- optim(ft$par, obj, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-14)) # polish
    if (is.null(best) || ft$value < best$value) best <- ft
  }
  list(par = theta_from_u(best$par), value = best$value, convergence = best$convergence)
}
