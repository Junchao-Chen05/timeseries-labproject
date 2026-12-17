# =============================================================================
# 01_johnson.R -- Problem 1: quarterly EPS of Johnson & Johnson, 1960-1980
# =============================================================================

jj <- datasets::JohnsonJohnson
stopifnot(frequency(jj) == 4, length(jj) == 84, start(jj)[1] == 1960)

N_JJ   <- length(jj)          # 84 quarters, 1960Q1 - 1980Q4
ORIGIN <- 75                  # forecast origin t = 75 (1978Q4)
H      <- 8                   # forecast horizon (1979Q1 - 1980Q4)

jj_df <- data.frame(
  t       = 0:(N_JJ - 1),                          # t = 0 at 1960Q1
  time    = as.numeric(time(jj)),
  year    = as.integer(floor(as.numeric(time(jj)) + 1e-8)),
  quarter = factor(paste0("Q", cycle(jj)), levels = paste0("Q", 1:4)),
  x       = as.numeric(jj)
)
jj_df$y  <- log(jj_df$x)
jj_df$D2 <- as.integer(jj_df$quarter == "Q2")
jj_df$D3 <- as.integer(jj_df$quarter == "Q3")
jj_df$D4 <- as.integer(jj_df$quarter == "Q4")

est  <- jj_df[jj_df$t <= ORIGIN, ]                  # estimation sample, 76 obs
hold <- jj_df[jj_df$t >  ORIGIN, ]                  # evaluation sample,  8 obs
stopifnot(nrow(est) == 76, nrow(hold) == H)

# -----------------------------------------------------------------------------
# (1) original vs log scale
# -----------------------------------------------------------------------------
plot_quarterly <- function(df, var, ylab, show_legend = FALSE) {
  ggplot(df, aes(x = time, y = .data[[var]])) +
    geom_line(linewidth = 0.3, colour = PAL[["grey"]]) +
    geom_point(aes(shape = quarter, fill = quarter),
               size = 1.55, colour = "white", stroke = 0.2) +
    scale_shape_manual(values = QUARTER_SHAPE, name = "Quarter") +
    scale_fill_manual(values = QUARTER_FILL, name = "Quarter") +
    scale_x_continuous(breaks = seq(1960, 1978, 2), expand = expansion(mult = 0.02)) +
    labs(x = "Year", y = ylab) +
    theme(legend.position = if (show_legend) "inside" else "none",
          legend.position.inside = c(0.03, 0.98), legend.justification = c(0, 1))
}

fig_jj_series <-
  (plot_quarterly(est, "x", expression("EPS " * x[t] * " (US$)"), show_legend = TRUE) |
   plot_quarterly(est, "y", expression(y[t] == ln * " " * x[t]))) +
  plot_annotation(tag_levels = "a")
save_fig(fig_jj_series, "fig1_jj_series", width_cm = 16, height_cm = 6.2)

# within-year range and max/min ratio for the first and the last estimation year
YEARS_CMP <- c(est$year[1], est$year[nrow(est)])    # 1960 and 1978
year_stats <- do.call(rbind, lapply(YEARS_CMP, function(yr) {
  v <- est$x[est$year == yr]
  stopifnot(length(v) == 4)
  data.frame(year = yr, q1 = v[1], q2 = v[2], q3 = v[3], q4 = v[4],
             range = max(v) - min(v), ratio = max(v) / min(v),
             log_range = max(log(v)) - min(log(v)))
}))
stopifnot(isTRUE(all.equal(year_stats$log_range, log(year_stats$ratio))))

write_rows(with(year_stats, sprintf(
  "%d & %s & %s & %s & %s & %s & %s & %s \\\\",
  year, fmt(q1, 2), fmt(q2, 2), fmt(q3, 2), fmt(q4, 2),
  fmt(range, 2), fmt(ratio, 2), fmt(log_range, 2))), "tab1_jj_years")

for (i in seq_len(nrow(year_stats))) {
  yr <- year_stats$year[i]
  put_val(sprintf("jj.year%d", i), as.character(yr))
  put_val(sprintf("jj.range%d", yr), fmt(year_stats$range[i], 2))
  put_val(sprintf("jj.ratio%d", yr), fmt(year_stats$ratio[i], 2))
  put_val(sprintf("jj.logrange%d", yr), fmt(year_stats$log_range[i], 2))
}
put_val("jj.rangefactor", fmt(year_stats$range[2] / year_stats$range[1], 1))

# -----------------------------------------------------------------------------
# (2) OLS: y_t = a + b t + delta_2 D2 + delta_3 D3 + delta_4 D4 + e_t
# -----------------------------------------------------------------------------
fit_jj <- lm(y ~ t + D2 + D3 + D4, data = est)
ct <- summary(fit_jj)$coefficients
stopifnot(identical(rownames(ct), c("(Intercept)", "t", "D2", "D3", "D4")))

fmt_p <- function(p) ifelse(p < 0.001, "{$<0.001$}", fmt(p, 3))
coef_labels <- c("$a$ & $1$", "$b$ & $t$", "$\\delta_2$ & $D_{2t}$",
                 "$\\delta_3$ & $D_{3t}$", "$\\delta_4$ & $D_{4t}$")
write_rows(sprintf("%s & %s & %s & %s & %s \\\\", coef_labels,
                   fmt(ct[, 1], 4), fmt(ct[, 2], 4), fmt(ct[, 3], 2), fmt_p(ct[, 4])),
           "tab2_jj_ols")

b_hat  <- unname(coef(fit_jj)["t"])
d4_hat <- unname(coef(fit_jj)["D4"])
growth_pct <- 100 * (exp(4 * b_hat) - 1)     # same quarter, one year apart
q4q1_pct   <- 100 * (exp(d4_hat) - 1)        # Q4 relative to Q1, trend removed

put_val("jj.a",  fmt(coef(fit_jj)[["(Intercept)"]], 4))
put_val("jj.b",  fmt(b_hat, 4))
put_val("jj.d2", fmt(coef(fit_jj)[["D2"]], 4))
put_val("jj.d3", fmt(coef(fit_jj)[["D3"]], 4))
put_val("jj.d4", fmt(d4_hat, 4))
put_val("jj.fourb", fmt(4 * b_hat, 4))
put_val("jj.growth", fmt(growth_pct, 2))
put_val("jj.qfour", fmt(q4q1_pct, 2))
put_val("jj.qfourabs", fmt(abs(q4q1_pct), 2))
put_val("jj.rsq", fmt(summary(fit_jj)$r.squared, 4))
put_val("jj.sigma", fmt(summary(fit_jj)$sigma, 4))
put_val("jj.df", as.character(fit_jj$df.residual))

# residual sample ACF, lags 1..12
res_acf <- acf(residuals(fit_jj), lag.max = 12, plot = FALSE)$acf[-1]
bound_jj <- Z_CRIT / sqrt(nrow(est))
sig_lags <- which(abs(res_acf) > bound_jj)
for (k in 1:12) put_val(sprintf("jj.racf%d", k), fmt(res_acf[k], 3))
put_val("jj.bound", fmt(bound_jj, 3))
put_val("jj.siglags", paste(sig_lags, collapse = "\\dunhao{}"))

fig_jj_racf <- plot_correlogram(res_acf, n = nrow(est),
                                ylab = expression("Residual ACF " * hat(rho)[k]))
save_fig(fig_jj_racf, "fig2_jj_resid_acf", width_cm = 11, height_cm = 5)

# -----------------------------------------------------------------------------
# (3) forecasts from origin t = 75 for l = 1..8
# -----------------------------------------------------------------------------
l <- seq_len(H)
yhat_reg <- unname(predict(fit_jj, newdata = hold))
# seasonal naive: 1979 and 1980 both reuse the 1978 value of the same quarter,
# i.e. yhat_75(l) = y_{75 + l - 4 * ceiling(l / 4)}
idx_sn  <- ORIGIN + l - 4 * ceiling(l / 4)
yhat_sn <- jj_df$y[match(idx_sn, jj_df$t)]
stopifnot(all(jj_df$year[match(idx_sn, jj_df$t)] == 1978),
          all(jj_df$quarter[match(idx_sn, jj_df$t)] == hold$quarter))

e_reg <- hold$y - yhat_reg                    # e_75(l) = y_{75+l} - yhat_75(l)
e_sn  <- hold$y - yhat_sn
rmse  <- function(e) sqrt(mean(e^2))
yr1 <- hold$year == 1979
yr2 <- hold$year == 1980

rows_fc <- sprintf("%d & %dQ%d & %s & %s & %s & %s & %s \\\\",
                   l, hold$year, as.integer(hold$quarter), fmt(hold$y, 4),
                   fmt(yhat_reg, 4), fmt(e_reg, 4), fmt(yhat_sn, 4), fmt(e_sn, 4))
rows_rmse <- c(
  "\\midrule",
  sprintf("\\multicolumn{3}{l}{\\rmseLabel{1979}} & & %s & & %s \\\\",
          fmt(rmse(e_reg[yr1]), 4), fmt(rmse(e_sn[yr1]), 4)),
  sprintf("\\multicolumn{3}{l}{\\rmseLabel{1980}} & & %s & & %s \\\\",
          fmt(rmse(e_reg[yr2]), 4), fmt(rmse(e_sn[yr2]), 4)),
  sprintf("\\multicolumn{3}{l}{\\rmseLabelAll} & & %s & & %s \\\\",
          fmt(rmse(e_reg), 4), fmt(rmse(e_sn), 4)))
write_rows(c(rows_fc, rows_rmse), "tab3_jj_forecast")

put_val("jj.rmsereg", fmt(rmse(e_reg), 4))
put_val("jj.rmsesn",  fmt(rmse(e_sn), 4))
put_val("jj.rmseregA", fmt(rmse(e_reg[yr1]), 4))
put_val("jj.rmsesnA",  fmt(rmse(e_sn[yr1]), 4))
put_val("jj.rmseregB", fmt(rmse(e_reg[yr2]), 4))
put_val("jj.rmsesnB",  fmt(rmse(e_sn[yr2]), 4))
put_val("jj.rmsegain", fmt(100 * (1 - rmse(e_reg) / rmse(e_sn)), 1))
put_val("jj.nnegreg", as.character(sum(e_reg < 0)))
put_val("jj.npossn",  as.character(sum(e_sn > 0)))

hist_fc <- jj_df[jj_df$year >= 1976, ]
fc_df <- rbind(
  data.frame(time = hist_fc$time, value = hist_fc$y, method = "Actual"),
  data.frame(time = hold$time, value = yhat_reg, method = "Regression"),
  data.frame(time = hold$time, value = yhat_sn,  method = "Seasonal naive")
)
fc_df$method <- factor(fc_df$method, levels = c("Actual", "Regression", "Seasonal naive"))
origin_time <- jj_df$time[jj_df$t == ORIGIN]
y_lo <- floor(10 * min(fc_df$value)) / 10
y_hi <- max(fc_df$value) + 0.16

fig_jj_fc <- ggplot(fc_df, aes(x = time, y = value, colour = method,
                               linetype = method, shape = method)) +
  annotate("rect", xmin = origin_time + 0.125, xmax = max(hold$time) + 0.125,
           ymin = -Inf, ymax = Inf, fill = PAL[["band"]]) +
  geom_vline(xintercept = origin_time, linewidth = 0.35, linetype = "22",
             colour = PAL[["ink"]]) +
  annotate("text", x = origin_time - 0.06, y = y_hi, hjust = 1, vjust = 1,
           size = 7 / .pt, family = FONT,
           label = "Forecast origin\n1978Q4 (t = 75)") +
  annotate("text", x = mean(range(hold$time)), y = y_hi, vjust = 1,
           size = 7 / .pt, family = FONT, label = "Evaluation period") +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.5, fill = "white", stroke = 0.6) +
  scale_colour_manual(values = c(Actual = PAL[["ink"]], Regression = PAL[["blue"]],
                                 `Seasonal naive` = PAL[["orange"]]), name = NULL) +
  scale_linetype_manual(values = c(Actual = "solid", Regression = "42",
                                   `Seasonal naive` = "12"), name = NULL) +
  scale_shape_manual(values = c(Actual = 16, Regression = 21, `Seasonal naive` = 24),
                     name = NULL) +
  scale_x_continuous(breaks = 1976:1981, minor_breaks = NULL,
                     expand = expansion(add = 0.08)) +
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  labs(x = "Year", y = expression(y[t] == ln * " " * x[t])) +
  theme(legend.position = "inside", legend.position.inside = c(0.005, 0.99),
        legend.justification = c(0, 1), legend.key.width = unit(20, "pt"))
save_fig(fig_jj_fc, "fig3_jj_forecast", width_cm = 16, height_cm = 6.6)

# keep the full set of forecasts for the record
write.csv(data.frame(l = l, t = hold$t, year = hold$year, quarter = hold$quarter,
                     y = hold$y, yhat_reg = yhat_reg, e_reg = e_reg,
                     yhat_naive = yhat_sn, e_naive = e_sn),
          file.path(TAB_DIR, "jj_forecasts.csv"), row.names = FALSE)
