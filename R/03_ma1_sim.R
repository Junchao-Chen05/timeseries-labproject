# =============================================================================
# 03_ma1_sim.R -- Problem 3: can the sample ACF tell two MA(1) models apart?
#   x_t = eps_t - theta * eps_{t-1},  eps_t ~ i.i.d. N(0, sigma^2)
# =============================================================================

ma_models <- data.frame(model = c("A", "B"), theta = c(0.5, 2), sigma2 = c(4, 1))

# -----------------------------------------------------------------------------
# (1) population moments and invertibility
# -----------------------------------------------------------------------------
ma_models$gamma0 <- (1 + ma_models$theta^2) * ma_models$sigma2
ma_models$gamma1 <- -ma_models$theta * ma_models$sigma2
ma_models$rho1   <- -ma_models$theta / (1 + ma_models$theta^2)
ma_models$root   <- 1 / ma_models$theta                 # root of 1 - theta z = 0
ma_models$invertible <- abs(ma_models$theta) < 1

# cross-check against stats::ARMAacf (R uses the "+" sign convention for MA terms)
for (i in seq_len(nrow(ma_models))) {
  r <- ARMAacf(ma = -ma_models$theta[i], lag.max = 5)
  stopifnot(isTRUE(all.equal(unname(r[2]), ma_models$rho1[i])),
            all(abs(r[3:6]) < 1e-12))
}
stopifnot(isTRUE(all.equal(ma_models$gamma0[1], ma_models$gamma0[2])),
          isTRUE(all.equal(ma_models$gamma1[1], ma_models$gamma1[2])))

num_tex <- function(v) ifelse(v == round(v), sprintf("%d", as.integer(round(v))), as.character(v))
write_rows(with(ma_models, sprintf(
  "%s & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $0$ & $%s$ & %s \\\\",
  model, num_tex(theta), num_tex(sigma2), num_tex(gamma0), num_tex(gamma1),
  fmt(rho1, 1), num_tex(root), ifelse(invertible, "\\yesmark", "\\nomark"))),
  "tab6_ma_population")
put_val("ma.gammazero", num_tex(ma_models$gamma0[1]))
put_val("ma.gammaone", num_tex(ma_models$gamma1[1]))
put_val("ma.rhoone", fmt(ma_models$rho1[1], 1))

# -----------------------------------------------------------------------------
# (2) Monte Carlo distribution of the lag-1 sample autocorrelation
# -----------------------------------------------------------------------------
SEED  <- 2026L
R_REP <- 1000L
N_SIM <- c(50L, 200L)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(SEED)

# rho_hat_1 exactly as defined by stats::acf()
rho1_hat <- function(x) {
  xc <- x - mean(x)
  n <- length(xc)
  sum(xc[-n] * xc[-1]) / sum(xc^2)
}

# One replication: draw eps_0, ..., eps_n, then x_1, ..., x_n.
simulate_ma1 <- function(n, theta, sigma) {
  eps <- rnorm(n + 1, mean = 0, sd = sigma)   # eps[1] is eps_0
  eps[-1] - theta * eps[-(n + 1)]
}

# sanity check of the estimator against acf() on one throw-away series
local({
  set.seed(1L)
  z <- simulate_ma1(50, 0.5, 2)
  stopifnot(isTRUE(all.equal(rho1_hat(z), acf(z, lag.max = 1, plot = FALSE)$acf[2])))
})
set.seed(SEED)   # restart the stream so that the reported results depend on SEED only

grid_sim <- expand.grid(n = N_SIM, model = ma_models$model, stringsAsFactors = FALSE)
grid_sim <- grid_sim[, c("model", "n")]           # order: A-50, A-200, B-50, B-200
sim_draws <- vector("list", nrow(grid_sim))
for (g in seq_len(nrow(grid_sim))) {
  m <- ma_models[ma_models$model == grid_sim$model[g], ]
  sim_draws[[g]] <- vapply(seq_len(R_REP), function(r) {
    rho1_hat(simulate_ma1(grid_sim$n[g], m$theta, sqrt(m$sigma2)))
  }, numeric(1))
}

grid_sim$mean    <- vapply(sim_draws, mean, numeric(1))
grid_sim$sd      <- vapply(sim_draws, sd, numeric(1))
grid_sim$p_gt05  <- vapply(sim_draws, function(v) mean(abs(v) > 0.5), numeric(1))
grid_sim$p_le055 <- vapply(sim_draws, function(v) mean(v <= -0.55), numeric(1))
grid_sim$mcse_mean <- grid_sim$sd / sqrt(R_REP)
grid_sim$mcse_prop <- sqrt(grid_sim$p_gt05 * (1 - grid_sim$p_gt05) / R_REP)

write_rows(with(grid_sim, sprintf("%s & %d & %s & %s & %s \\\\",
                                  model, n, fmt(mean, 4), fmt(sd, 4), fmt(p_gt05, 3))),
           "tab7_ma_sim")

for (g in seq_len(nrow(grid_sim))) {
  key <- sprintf("ma.%s%d", grid_sim$model[g], grid_sim$n[g])
  put_val(paste0(key, ".mean"), fmt(grid_sim$mean[g], 4))
  put_val(paste0(key, ".sd"), fmt(grid_sim$sd[g], 4))
  put_val(paste0(key, ".prop"), fmt(grid_sim$p_gt05[g], 3))
  put_val(paste0(key, ".pct"), fmt(100 * grid_sim$p_gt05[g], 1))
  put_val(paste0(key, ".pctle"), fmt(100 * grid_sim$p_le055[g], 1))
}
put_val("ma.seed", as.character(SEED))
stopifnot(R_REP == 1000L)
put_val("ma.reps", "1\\,000")
put_val("ma.mcsemean50", fmt(max(grid_sim$mcse_mean[grid_sim$n == 50]), 4))
put_val("ma.mcsemean200", fmt(max(grid_sim$mcse_mean[grid_sim$n == 200]), 4))
put_val("ma.mcseprop50", fmt(max(grid_sim$mcse_prop[grid_sim$n == 50]), 3))
put_val("ma.sdratioA", fmt(grid_sim$sd[1] / grid_sim$sd[2], 2))
put_val("ma.sdratioB", fmt(grid_sim$sd[3] / grid_sim$sd[4], 2))

write.csv(data.frame(model = rep(grid_sim$model, each = R_REP),
                     n = rep(grid_sim$n, each = R_REP),
                     replication = rep(seq_len(R_REP), times = nrow(grid_sim)),
                     rho1_hat = unlist(sim_draws)),
          file.path(TAB_DIR, "ma1_sim_rho1.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# (3) method of moments from rho_hat_1 = -0.55:  -theta / (1 + theta^2) = -0.55
#     <=>  0.55 theta^2 - theta + 0.55 = 0
# -----------------------------------------------------------------------------
RHO_OBS <- -0.55
disc <- 1 - 4 * RHO_OBS^2
stopifnot(disc < 0)
put_val("ma.disc", fmt(disc, 2))
