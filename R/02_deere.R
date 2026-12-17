# =============================================================================
# 02_deere.R -- Problem 2: machining deviations at Deere & Co. (TSA::deere3)
# =============================================================================

# Load the data without attaching TSA (TSA masks stats::acf and stats::arima).
deere_env <- new.env()
data("deere3", package = "TSA", envir = deere_env)
xd <- as.numeric(deere_env$deere3)
n_d <- length(xd)
stopifnot(n_d == 57, !anyNA(xd))

# -----------------------------------------------------------------------------
# (1) identification: time plot, ACF and PACF up to lag 10
# -----------------------------------------------------------------------------
K_D <- 10
acf_d  <- acf(xd,  lag.max = K_D, plot = FALSE)$acf[-1]     # drop lag 0
pacf_d <- as.numeric(pacf(xd, lag.max = K_D, plot = FALSE)$acf)
bound_d <- Z_CRIT / sqrt(n_d)

for (k in 1:K_D) {
  put_val(sprintf("dr.acf%d", k),  fmt(acf_d[k], 3))
  put_val(sprintf("dr.pacf%d", k), fmt(pacf_d[k], 3))
}
put_val("dr.n", as.character(n_d))
put_val("dr.bound", fmt(bound_d, 3))
put_val("dr.acfsig", paste(which(abs(acf_d) > bound_d), collapse = "\\dunhao{}"))
put_val("dr.pacfsig", paste(which(abs(pacf_d) > bound_d), collapse = "\\dunhao{}"))
put_val("dr.mean", fmt(mean(xd), 1))
put_val("dr.acfonesq", fmt(acf_d[1]^2, 3))

ts_df <- data.frame(t = seq_len(n_d), x = xd)
p_ts <- ggplot(ts_df, aes(x = t, y = x)) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = "22", colour = PAL[["red"]]) +
  annotate("text", x = n_d + 0.8, y = 0, label = "Target", hjust = 1, vjust = -0.5,
           size = 7 / .pt, family = FONT, colour = PAL[["red"]]) +
  geom_line(linewidth = 0.4, colour = PAL[["blue"]]) +
  geom_point(size = 1.1, colour = PAL[["blue"]]) +
  scale_x_continuous(breaks = c(1, seq(5, 55, 5)), expand = expansion(add = 1)) +
  scale_y_continuous(labels = scales::label_number(big.mark = ",", style_negative = "minus")) +
  labs(x = "Item number t (production order)", y = expression("Deviation " * x[t]))

p_acf  <- plot_correlogram(acf_d,  n = n_d, ylab = expression("Sample ACF " * hat(rho)[k]))
p_pacf <- plot_correlogram(pacf_d, n = n_d, ylab = expression("Sample PACF " * hat(phi)[kk]))

fig_dr_ident <- p_ts + p_acf + p_pacf +
  plot_layout(design = "AA\nBC", heights = c(1.05, 1)) +
  plot_annotation(tag_levels = "a")
save_fig(fig_dr_ident, "fig4_deere_ident", width_cm = 16, height_cm = 10.5)

# -----------------------------------------------------------------------------
# (2) exact maximum likelihood fits of AR(1) and AR(2) with a mean term,
#     Ljung-Box test with m = 8 lags and m - p degrees of freedom
# -----------------------------------------------------------------------------
M_LB <- 8
fits_d <- lapply(1:2, function(p) {
  arima(xd, order = c(p, 0, 0), include.mean = TRUE, method = "ML")
})
lb_d <- lapply(1:2, function(p) {
  Box.test(residuals(fits_d[[p]]), lag = M_LB, type = "Ljung-Box", fitdf = p)
})

se_of <- function(fit) sqrt(diag(fit$var.coef))
rows_ar <- character(0)
for (p in 1:2) {
  cf <- coef(fits_d[[p]])
  se <- se_of(fits_d[[p]])
  phi2 <- if (p == 2) sprintf("$%s$", fmt(cf[["ar2"]], 4)) else "---"
  phi2_se <- if (p == 2) sprintf("$(%s)$", fmt(se[["ar2"]], 4)) else ""
  rows_ar <- c(rows_ar,
    sprintf("AR(%d) & $%s$ & %s & $%s$ & $%s$ & $%s$ & $%d$ & $%s$ \\\\",
            p, fmt(cf[["ar1"]], 4), phi2, fmt(cf[["intercept"]], 2),
            fmt(fits_d[[p]]$aic, 2), fmt(lb_d[[p]]$statistic, 3),
            as.integer(lb_d[[p]]$parameter), fmt(lb_d[[p]]$p.value, 3)),
    sprintf("\\seRow & $(%s)$ & %s & $(%s)$ & & & & \\\\",
            fmt(se[["ar1"]], 4), phi2_se, fmt(se[["intercept"]], 2)))
  if (p == 1) rows_ar <- c(rows_ar, "\\addlinespace[3pt]")
  put_val(sprintf("dr.ar%d.phi1", p), fmt(cf[["ar1"]], 4))
  put_val(sprintf("dr.ar%d.phi1se", p), fmt(se[["ar1"]], 4))
  put_val(sprintf("dr.ar%d.mu", p), fmt(cf[["intercept"]], 2))
  put_val(sprintf("dr.ar%d.muse", p), fmt(se[["intercept"]], 2))
  put_val(sprintf("dr.ar%d.aic", p), fmt(fits_d[[p]]$aic, 2))
  put_val(sprintf("dr.ar%d.loglik", p), fmt(fits_d[[p]]$loglik, 2))
  put_val(sprintf("dr.ar%d.sigmasq", p), fmt(fits_d[[p]]$sigma2 / 1e6, 3))
  put_val(sprintf("dr.ar%d.q", p), fmt(lb_d[[p]]$statistic, 3))
  put_val(sprintf("dr.ar%d.df", p), as.character(as.integer(lb_d[[p]]$parameter)))
  put_val(sprintf("dr.ar%d.p", p), fmt(lb_d[[p]]$p.value, 3))
}
write_rows(rows_ar, "tab4_deere_ar")

cf2 <- coef(fits_d[[2]]); se2 <- se_of(fits_d[[2]])
put_val("dr.ar2.phi2", fmt(cf2[["ar2"]], 4))
put_val("dr.ar2.phi2se", fmt(se2[["ar2"]], 4))
put_val("dr.ar2.phi2z", fmt(cf2[["ar2"]] / se2[["ar2"]], 2))
put_val("dr.ar1.mutz", fmt(coef(fits_d[[1]])[["intercept"]] / se_of(fits_d[[1]])[["intercept"]], 2))
put_val("dr.aicdiff", fmt(fits_d[[2]]$aic - fits_d[[1]]$aic, 2))
put_val("dr.mlb", as.character(M_LB))

# Model choice used in part (3): AR(1)
fit_sel <- fits_d[[1]]
stopifnot(fits_d[[1]]$aic < fits_d[[2]]$aic, lb_d[[1]]$p.value > ALPHA)

# -----------------------------------------------------------------------------
# (3) two records identical up to item t-1 with x_t^(A) - x_t^(B) = 1000.
#     For AR(1):  xhat_t(l) - mu = phi^l (x_t - mu)  =>  difference = 1000 phi^l
# -----------------------------------------------------------------------------
DELTA <- 1000                 # the table label "1\\,000" below assumes this value
phi_hat <- coef(fit_sel)[["ar1"]]
diff_l <- DELTA * phi_hat^(1:3)

# Numerical cross-check with predict(): same parameters, record A differs from
# record B (the observed series) only in the last item.
xB <- xd
xA <- xd; xA[n_d] <- xA[n_d] + DELTA
refit_fixed <- function(z) {
  arima(z, order = c(1, 0, 0), include.mean = TRUE, method = "ML",
        fixed = coef(fit_sel), transform.pars = FALSE)
}
pred_gap <- predict(refit_fixed(xA), n.ahead = 3)$pred -
            predict(refit_fixed(xB), n.ahead = 3)$pred
stopifnot(isTRUE(all.equal(as.numeric(pred_gap), diff_l, tolerance = 1e-8)))

power_tex <- ifelse(1:3 == 1, "", sprintf("^{%d}", 1:3))
write_rows(sprintf("%d & $%s\\,\\hat\\phi_1%s$ & $%s$ & $%s$ \\\\",
                   1:3, "1\\,000", power_tex,
                   fmt(diff_l, 1), fmt(100 * phi_hat^(1:3), 1)),
           "tab5_deere_gap")
for (l in 1:3) put_val(sprintf("dr.gap%d", l), fmt(diff_l[l], 1))
put_val("dr.phi", fmt(phi_hat, 4))
