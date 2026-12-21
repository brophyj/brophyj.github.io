# R code for chapter: 10-heterogeneity-robustness.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch10
#| include: false
# Shared setup, sourced at the top of every chapter --------------------------
knitr::opts_chunk$set(
  echo      = TRUE,      # code is part of the text: show it
  message   = FALSE,
  warning   = FALSE,
  fig.align = "center",
  fig.retina = 2,
  out.width = "85%"
)
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(knitr)
})
theme_set(theme_minimal(base_size = 13))
options(dplyr.summarise.inform = FALSE)
library(tidyr)
suppressPackageStartupMessages({
  library(metafor)
  library(purrr)
})
# options for rma(), used in the simulations below. Smaller steps (stepadj) and more
# iterations (maxiter) give a slower, more patient fit, so that REML converges in
# small simulated data sets
ctl <- list(stepadj = 0.5, maxiter = 1000)


## -----------------------------------------------------------------------------
#| label: bcg-setup
bcg   <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
                data = dat.bcg, slab = paste(author, year))
m_bcg <- rma(yi, vi, data = bcg, method = "REML", test = "knha")
m_bcg_wald <- rma(yi, vi, data = bcg, method = "REML")   # same model, default Wald interval as in chapter 9
# print(m_bcg)       # remove the # to see the full metafor summary of the model without covariates
# print(m_bcg_wald)  # the Wald version, whose 95% CI is quoted below for comparison


## -----------------------------------------------------------------------------
#| label: tbl-bcg-metareg
#| tbl-cap: "Meta-regression of the 13 BCG trials on absolute latitude (REML, Knapp-Hartung). The estimate and its standard error are on the log risk ratio scale, and the last column back-transforms them to risk ratios with their 95% CI. The intercept is the predicted RR at the equator, an extrapolation because the trials were done between 13° and 55°, and the latitude coefficient is the multiplicative change in RR per degree of latitude."
m_reg <- rma(yi, vi, mods = ~ ablat, data = bcg, method = "REML", test = "knha")

tibble::tibble(
  Term                  = c("Intercept (predicted at 0°)", "Latitude (per degree)"),
  `Estimate (log RR)`   = sprintf("%.3f", m_reg$b[, 1]),
  `SE (log RR)`         = sprintf("%.3f", m_reg$se),
  `t statistic`         = sprintf("%.2f", m_reg$zval),
  `df`                  = m_reg$k - m_reg$p,
  P                     = sprintf("%.3f", m_reg$pval),
  `RR (95% CI)`         = sprintf("%.3f (%.3f to %.3f)", exp(m_reg$b[, 1]),
                                  exp(m_reg$ci.lb), exp(m_reg$ci.ub))) |>
  kable(align = "lrrrrrr")


## -----------------------------------------------------------------------------
#| label: bcg-metareg-numbers
#| include: false
b      <- coef(m_reg)
r2     <- m_reg$R2
rr_deg <- exp(b[2])
v_typ  <- with(m_reg, tau2 * (100 - I2) / I2)       # "typical" within-trial variance
pr_eq  <- exp(b[1] + 0 * b[2]); pr_50 <- exp(b[1] + 50 * b[2])
m_reg_z <- rma(yi, vi, mods = ~ ablat, data = bcg, method = "REML")
fmt_p  <- function(p) if (p < 0.001) "< 0.001" else sprintf("= %.3f", p)


## -----------------------------------------------------------------------------
#| label: fig-bcg-regplot
#| fig-cap: "Meta-regression of the BCG trials on absolute latitude. Point area is proportional to the trial's weight in the model. The open circle at 0° is the intercept, and the dashed line leading to it is an extrapolation beyond the trials. The dark band is the 95% confidence interval for the mean log RR at each latitude and the light band the 95% prediction interval for a new trial. The right-hand axis gives the same values as risk ratios."
#| fig-width: 7.5
#| fig-height: 5
lat_grid <- seq(min(bcg$ablat), max(bcg$ablat), length.out = 100)
# extrapolated part of the line, from the equator (0 degrees) to the lowest trial latitude
extrap   <- tibble::tibble(ablat = c(0, min(bcg$ablat)),
                           fit = coef(m_reg)[1] + coef(m_reg)[2] * c(0, min(bcg$ablat)))
pr_grid  <- predict(m_reg, newmods = lat_grid)
reg_line <- tibble::tibble(ablat = lat_grid, fit = pr_grid$pred,
                           ci_lo = pr_grid$ci.lb, ci_hi = pr_grid$ci.ub,
                           pi_lo = pr_grid$pi.lb, pi_hi = pr_grid$pi.ub)
bcg_pts  <- tibble::tibble(ablat = bcg$ablat, yi = as.numeric(bcg$yi),
                           weight = weights(m_reg))

ggplot(reg_line, aes(ablat)) +
  geom_ribbon(aes(ymin = pi_lo, ymax = pi_hi), fill = "grey92") +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = "grey78") +
  geom_line(aes(y = fit), linewidth = 0.9) +
  geom_line(data = extrap, aes(y = fit), linewidth = 0.9, linetype = "dashed") +
  geom_point(data = extrap[1, ], aes(y = fit), shape = 21, size = 3, fill = "white") +
  annotate("text", x = 1.5, y = coef(m_reg)[1], hjust = 0, vjust = -0.9, size = 3.5,
           label = sprintf("Intercept, log RR %.2f (RR %.2f)", coef(m_reg)[1], exp(coef(m_reg)[1]))) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(data = bcg_pts, aes(y = yi, size = weight), shape = 21,
             fill = "#B22222", colour = "black", alpha = 0.85) +
  scale_size_area(max_size = 9, guide = "none") +
  scale_y_continuous(sec.axis = sec_axis(~ exp(.), name = "Risk ratio",
                                         breaks = c(0.1, 0.2, 0.5, 1, 2, 4))) +
  labs(x = "Absolute latitude (degrees from the equator)",
       y = "Log risk ratio (BCG vs control)")


## -----------------------------------------------------------------------------
#| label: tbl-bcg-het
#| tbl-cap: "Heterogeneity in the BCG trials before and after adding latitude (REML). R² is the percentage of τ² explained by latitude. The Q test asks whether more heterogeneity remains than sampling error predicts."
tibble::tibble(
  Statistic = c("τ² (between-trial variance, log RR scale)", "τ (SD of the true log RRs)", "I² (%)",
                "R² (% of τ² explained)", "Q test for (residual) heterogeneity"),
  `Random effects, no covariate` = c(
    sprintf("%.3f", m_bcg$tau2), sprintf("%.3f", sqrt(m_bcg$tau2)),
    sprintf("%.0f", m_bcg$I2), "(reference)",
    sprintf("Q = %.1f on %d df, P %s", m_bcg$QE, m_bcg$k - m_bcg$p, fmt_p(m_bcg$QEp))),
  `Meta-regression on latitude` = c(
    sprintf("%.3f", m_reg$tau2), sprintf("%.3f", sqrt(m_reg$tau2)),
    sprintf("%.0f", m_reg$I2), sprintf("%.0f", m_reg$R2),
    sprintf("Q = %.1f on %d df, P %s", m_reg$QE, m_reg$k - m_reg$p, fmt_p(m_reg$QEp)))) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: fig-bcg-dag
#| fig-cap: "Latitude affects the baseline risk of tuberculosis (grey), which randomisation balances between arms, and modifies the effect of BCG (red, an arrow into the BCG-to-TB arrow). There is no arrow from latitude to BCG within a trial."
#| fig-width: 6.5
#| fig-height: 4
#| out-width: "70%"
nodes <- tibble::tibble(x = c(0, 3, 1.5), y = c(0, 0, 2),
                        lab = c("BCG\n(randomised)", "Tuberculosis", "Latitude\n(mycobacterial\nexposure)"))
ggplot() +
  annotate("segment", x = 0.6, y = 0, xend = 2.35, yend = 0, linewidth = 1.2,
           arrow = arrow(length = unit(0.3, "cm")), colour = "#041E42") +
  annotate("segment", x = 1.95, y = 1.6, xend = 2.8, yend = 0.35, linewidth = 0.8,
           arrow = arrow(length = unit(0.25, "cm")), colour = "grey50") +
  annotate("segment", x = 1.5, y = 1.45, xend = 1.5, yend = 0.1, linewidth = 1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"), colour = "#B22222") +
  annotate("text", x = 1.6, y = 0.8, label = "effect\nmodification", hjust = 0,
           size = 3.6, colour = "#B22222", lineheight = 0.9) +
  annotate("text", x = 2.55, y = 1.15, label = "baseline\nrisk", size = 3.4,
           colour = "grey35", lineheight = 0.9) +
  geom_label(data = nodes, aes(x, y, label = lab), size = 4, fill = "#F4F6F8", lineheight = 0.9) +
  coord_cartesian(xlim = c(-0.5, 3.5), ylim = c(-0.4, 2.5)) +
  theme_void()


## -----------------------------------------------------------------------------
#| label: bcg-confounded
# fit_mod() takes a model formula such as ~ ablat, fits the REML Knapp-Hartung
# meta-regression to the BCG trials and returns one table row with R², residual I²
# and the P value of the joint test of all moderators in the formula
fit_mod <- function(f) {
  m <- rma(yi, vi, mods = f, data = bcg, method = "REML", test = "knha")
  tibble::tibble(Moderators = deparse(f[[2]]) |> sub(pattern = "ablat", replacement = "latitude") |>
                   sub(pattern = "alloc", replacement = "allocation method"),
                 `R² (% of τ² explained)` = sprintf("%.0f", m$R2),
                 `Residual I² (%)` = sprintf("%.0f", m$I2),
                 `P, test of all moderators (Knapp-Hartung F)` = sprintf("%.3f", m$QMp))
}
m_both <- rma(yi, vi, mods = ~ ablat + year, data = bcg, method = "REML", test = "knha")
# print(m_both)   # full summary, the separate coefficient P values for latitude and year are quoted below
# map_dfr() (purrr) applies fit_mod() to each formula and stacks the rows into one table
map_dfr(list(~ ablat, ~ year, ~ alloc, ~ ablat + year), fit_mod) |>
  kable(align = "lrrr",
        caption = sprintf("Meta-regressions of the BCG trials (REML, Knapp-Hartung tests). Latitude and year are correlated (r = %.2f).",
                          cor(bcg$ablat, bcg$year)))


## -----------------------------------------------------------------------------
#| label: dredge-sim
# dredge_once() simulates one meta-analysis of k trials with between-trial variance
# tau2 and n_mods moderators of pure noise. It returns four TRUE/FALSE values, whether
# the first moderator, and whether any moderator, reached P < 0.05 with the default
# (z) test and with the Knapp-Hartung test. Averaging them over many runs gives the
# false-positive rates
dredge_once <- function(k = 10, n_mods = 5, tau2 = 0.1) {
  vi <- runif(k, 0.02, 0.2)
  yi <- rnorm(k, log(0.8), sqrt(tau2 + vi))           # no moderator affects yi
  X  <- matrix(rnorm(k * n_mods), k)                  # k x n_mods matrix of noise moderators
  p  <- map(seq_len(n_mods), \(j) {
    c(z    = rma(yi, vi, mods = ~ X[, j], method = "REML", control = ctl)$QMp,
      knha = rma(yi, vi, mods = ~ X[, j], method = "REML", test = "knha", control = ctl)$QMp)
  }) |> do.call(what = rbind)    # stack the five (z, knha) pairs into a 5 x 2 matrix of P values
  c(z_one = unname(p[1, "z"] < 0.05), knha_one = unname(p[1, "knha"] < 0.05),
    z_any = any(p[, "z"] < 0.05), knha_any = any(p[, "knha"] < 0.05))
}
set.seed(10)
# 4 x 1000 matrix, one column per simulated meta-analysis. A fit that fails is
# caught by tryCatch() and recorded as NA
dredge_raw <- replicate(1000, tryCatch(dredge_once(), error = \(e) rep(NA, 4)))
n_failed   <- sum(is.na(dredge_raw[1, ]))             # meta-analyses whose fit failed
dredge     <- rowMeans(dredge_raw, na.rm = TRUE)      # the four false-positive rates
# Monte Carlo standard error of each rate, sqrt(p(1 - p)/number of runs)
dredge_mcse <- sqrt(dredge * (1 - dredge) / (1000 - n_failed))
# print(round(dredge, 3))       # the four false-positive rates plotted in @fig-dredge
# print(round(dredge_mcse, 3))  # their simulation standard errors, quoted below
# n_failed                      # number of failed fits, quoted below


## -----------------------------------------------------------------------------
#| label: fig-dredge
#| fig-cap: "False-positive rate (P < 0.05) for one pre-specified moderator, and for the best of five moderators, when no moderator is real. Results from 1000 simulated meta-analyses of 10 trials with τ² = 0.1, using the default (z) and Knapp-Hartung tests. The dashed line marks the nominal 5% error rate."
#| fig-width: 7
#| fig-height: 3.4
tibble::tibble(test = rep(c("Default (z)", "Knapp-Hartung"), 2),
               scope = rep(c("One pre-specified moderator", "Best of five moderators"), each = 2),
               p = dredge[c("z_one", "knha_one", "z_any", "knha_any")]) |>
  mutate(scope = factor(scope, levels = c("One pre-specified moderator", "Best of five moderators"))) |>
  ggplot(aes(p, scope, fill = test)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * p)), position = position_dodge(width = 0.7),
            hjust = -0.15, size = 3.6) +
  geom_vline(xintercept = 0.05, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("grey60", "#041E42"), name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.45)) +
  labs(x = "False-positive rate", y = NULL) +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: fig-simpson-eco
#| fig-cap: "Ecological Simpson's paradox (simulated data). The solid lines show that within each region more circumcision goes with less HIV. The dashed line, which ignores region, shows the association reversed."
#| fig-width: 7
#| fig-height: 4.6
set.seed(42)
eco <- tibble::tibble(
  region = rep(c("Region A (high circumcision, high HIV)",
                 "Region B (low circumcision, low HIV)"), each = 12),
  circ   = c(runif(12, 0.70, 0.95), runif(12, 0.10, 0.35))) |>
  mutate(hiv = if_else(startsWith(region, "Region A"), 0.40, 0.12) - 0.15 * circ +
           rnorm(n(), 0, 0.015))
b_all    <- coef(lm(hiv ~ circ, data = eco))[["circ"]]
b_within <- coef(lm(hiv ~ circ + region, data = eco))[["circ"]]

ggplot(eco, aes(circ, hiv)) +
  geom_point(aes(colour = region), size = 2.6, alpha = 0.85) +
  geom_smooth(aes(colour = region), method = "lm", se = FALSE, formula = y ~ x) +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x, colour = "#B22222",
              linetype = "dashed") +
  scale_colour_manual(values = c("#E69F00", "#041E42"), name = NULL) +
  scale_x_continuous(labels = scales::percent) + scale_y_continuous(labels = scales::percent) +
  labs(x = "Circumcision prevalence (country)", y = "HIV prevalence (country)") +
  theme(legend.position = "bottom", legend.direction = "vertical")


## -----------------------------------------------------------------------------
#| label: childbirth
cb <- data.frame(study = paste("Trial", 1:9),
                 ai  = c(10, 18, 22, 13, 40, 25,  8, 30, 15),   # epidurals, support
                 n1i = c(55, 80, 95, 60, 135, 110, 45, 120, 70),
                 ci  = c(22, 30, 35, 18, 55, 38, 15, 48, 24),   # epidurals, usual care
                 n2i = c(50, 75, 90, 58, 130, 105, 42, 118, 68))
cb_rr <- escalc("RR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = cb, slab = study)

fits <- list(
  "Equal effects (inverse variance)" = rma(yi, vi, data = cb_rr, method = "EE"),
  "Random effects, DL, Wald"         = rma(yi, vi, data = cb_rr, method = "DL"),
  "Random effects, REML, Wald"       = rma(yi, vi, data = cb_rr, method = "REML"),
  "Random effects, REML, HKSJ"       = rma(yi, vi, data = cb_rr, method = "REML", test = "knha"),
  "Random effects, REML, HKSJ (ad hoc)" = rma(yi, vi, data = cb_rr, method = "REML", test = "adhoc"),
  "Mantel-Haenszel"                  = rma.mh(measure = "RR", ai = ai, n1i = n1i, ci = ci,
                                              n2i = n2i, data = cb))
cb_tab <- imap_dfr(fits, \(m, nm) tibble::tibble(
  Method = nm, RR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub),
  tau2 = if (inherits(m, "rma.mh") || m$method %in% c("EE", "FE")) NA_real_ else m$tau2))
cb_tab |>
  mutate(`Pooled RR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", RR, lo, hi),
         `τ²` = if_else(is.na(tau2), "not estimated", sprintf("%.3f", tau2)),
         `CI width (log scale)` = sprintf("%.3f", log(hi) - log(lo))) |>
  select(Method, `Pooled RR (95% CI)`, `τ²`, `CI width (log scale)`) |>
  kable(align = "lrrr",
        caption = "Nine invented trials of continuous labour support, outcome epidural use, pooled six ways. RR below 1 favours support.")


## -----------------------------------------------------------------------------
#| label: childbirth-numbers
#| include: false
m_dl  <- fits[["Random effects, DL, Wald"]]
q_df  <- m_dl$QE / (m_dl$k - 1)
w_rat <- with(cb_tab, (log(hi[4]) - log(lo[4])) / (log(hi[3]) - log(lo[3])))
w_adh <- with(cb_tab, (log(hi[5]) - log(lo[5])) / (log(hi[3]) - log(lo[3])))


## -----------------------------------------------------------------------------
#| label: fig-bcg-loo
#| fig-cap: "Leave-one-out analysis of the BCG trials (REML, HKSJ). Each row is the pooled risk ratio with that trial omitted, and its 95% CI is printed on the right. The dashed line is the pooled risk ratio from all 13 trials."
#| fig-width: 7.5
#| fig-height: 5
loo <- leave1out(m_bcg, transf = exp)
loo_df <- tibble::tibble(trial = loo$slab, rr = loo$estimate, lo = loo$ci.lb, hi = loo$ci.ub) |>
  mutate(row = rev(seq_len(n())),
         label = sprintf("%.2f (%.2f to %.2f)", rr, lo, hi))

ggplot(loo_df, aes(rr, row)) +
  geom_vline(xintercept = exp(m_bcg$b[1]), linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), colour = "#041E42") +
  geom_point(shape = 15, size = 2.6, colour = "#041E42") +
  scale_x_log10(breaks = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8)) +
  scale_y_continuous(breaks = loo_df$row, labels = loo_df$trial,
                     sec.axis = dup_axis(labels = loo_df$label, name = "RR (95% CI)")) +
  labs(x = "Pooled risk ratio with one trial omitted (log scale)", y = "Trial omitted") +
  theme(panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-bcg-influence
#| tbl-cap: "Influence diagnostics for the 13 BCG trials (random-effects model without covariates, REML). A trial is flagged as influential if it exceeds any of metafor's four cut-offs."
# influence() (metafor) refits the model without each trial in turn and returns
# leave-one-out diagnostics, its $inf element is a data frame with one row per trial
infl_bcg <- influence(m_bcg)
# print(infl_bcg)   # all diagnostics, including DFFITS, DFBETAS and tau^2 with the trial deleted
infl_df  <- as.data.frame(infl_bcg$inf)
tibble::tibble(Trial = rownames(infl_df),
               `Studentised residual` = sprintf("%.2f", infl_df$rstudent),
               `Cook's distance` = sprintf("%.3f", infl_df$cook.d),
               `Hat value (share of weight)` = sprintf("%.3f", infl_df$hat),
               `Flagged as influential?` = if_else(infl_bcg$is.infl, "Yes", "No")) |>
  kable(align = "lrrrr")


## -----------------------------------------------------------------------------
#| label: lau-cumul
lau   <- dat.lau1992
m_lau <- rma(measure = "OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = lau,
             method = "EE", slab = paste(trial, year))
cum_lau <- cumul(m_lau)
n_cum   <- cumsum(lau$n1i + lau$n2i)
k_lau   <- length(cum_lau$estimate)
sig     <- cum_lau$ci.ub < 0                 # cumulative CI excludes OR = 1
first_sig <- max(which(!sig)) + 1            # significant from here on
# sensitivity analysis, the same cumulative analysis with a REML random-effects model
m_lau_re   <- rma(measure = "OR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = lau,
                  method = "REML", slab = paste(trial, year), control = ctl)
cum_lau_re <- cumul(m_lau_re)
sig_re     <- cum_lau_re$ci.ub < 0
first_sig_re <- max(which(!sig_re)) + 1
# print(cum_lau)     # cumulative OR, 95% CI and P value after each trial, plotted in @fig-lau-cumul
# first_sig          # the trial after which the cumulative CI first stays below OR = 1
# print(cum_lau_re)  # the random-effects version, quoted below the figure


## -----------------------------------------------------------------------------
#| label: fig-lau-cumul
#| fig-cap: "Cumulative fixed-effect meta-analysis of 33 trials of intravenous streptokinase for acute myocardial infarction (mortality), adding trials in order of publication. Navy rows are those whose cumulative 95% CI excludes OR = 1, and intervals are cut at the plot edges. The right-hand axis gives the cumulative number of patients and the cumulative OR (95% CI). Data from @lau1992cumulative, as distributed with `metafor`."
#| fig-width: 8.5
#| fig-height: 8.5
cum_df <- tibble::tibble(trial = cum_lau$slab, or = exp(cum_lau$estimate),
                         lo = exp(cum_lau$ci.lb), hi = exp(cum_lau$ci.ub),
                         patients = n_cum, excludes_1 = sig) |>
  mutate(row = rev(seq_len(n())),
         label = sprintf("%s patients   %.2f (%.2f to %.2f)",
                         format(patients, big.mark = ","), or, lo, hi))

ggplot(cum_df, aes(or, row, colour = excludes_1)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi)) +
  geom_point(shape = 15, size = 2) +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#041E42"), guide = "none") +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4)) +
  coord_cartesian(xlim = c(0.1, 5)) +
  scale_y_continuous(breaks = cum_df$row, labels = cum_df$trial, expand = c(0.01, 0.01),
                     sec.axis = dup_axis(labels = cum_df$label,
                                         name = "Cumulative patients and OR (95% CI)")) +
  labs(x = "Cumulative pooled odds ratio for death (log scale)", y = "Trial added") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: fragility-fn
# p_trial() takes the events and patients in the treated (e1, n1) and control (e0, n0)
# arms and returns the two-sided Fisher exact P value for the 2 x 2 table
p_trial <- function(e1, n1, e0, n0)
  fisher.test(matrix(c(e1, n1 - e1, e0, n0 - e0), nrow = 2, byrow = TRUE))$p.value

# fragility() takes the same four counts for a significant trial and returns its
# fragility index, the number of non-events turned into events (in the arm with the
# lower event rate) needed before P is no longer below 0.05
fragility <- function(e1, n1, e0, n0) {
  k <- 0
  while (p_trial(e1, n1, e0, n0) < 0.05) {   # add events to the arm with fewer events
    if (e1 / n1 < e0 / n0) e1 <- e1 + 1 else e0 <- e0 + 1
    k <- k + 1
  }
  k
}

fi_ex <- fragility(30, 1000, 50, 1000)
tibble::tibble(`Patients whose outcome is changed` = 0:fi_ex,
               `Events, treated (of 1000)` = 30 + 0:fi_ex,
               `Events, control (of 1000)` = 50,
               `Fisher exact P` = map_dbl(0:fi_ex, \(j) p_trial(30 + j, 1000, 50, 1000))) |>
  mutate(`Significant at 0.05?` = if_else(`Fisher exact P` < 0.05, "Yes", "No"),
         `Fisher exact P` = sprintf("%.3f", `Fisher exact P`)) |>
  kable(align = "rrrrr",
        caption = "Fragility index of a hypothetical trial. Each row changes one more treated patient from non-event to event, until the result is no longer significant. The fragility index is the number in the last row.")


## -----------------------------------------------------------------------------
#| label: fragility-sim
set.seed(629)
sims <- tibble::tibble(e1 = rbinom(2000, 500, 0.07), e0 = rbinom(2000, 500, 0.10)) |>
  mutate(rr  = e1 / e0,
         p   = map2_dbl(e1, e0, \(a, b) p_trial(a, 500, b, 500)),
         sig = p < 0.05 & e1 < e0)
sig_trials <- sims |> filter(sig) |>
  mutate(fi = map2_dbl(e1, e0, \(a, b) fragility(a, 500, b, 500)))
# head(sims)        # first simulated trials: events per arm, RR, P value
# head(sig_trials)  # significant trials with their fragility index (fi)


## -----------------------------------------------------------------------------
#| label: fig-fragility
#| fig-cap: "Two thousand simulated trials of a drug with a true risk ratio of 0.70 (500 patients per arm, control risk 10%). The left panel shows the observed risk ratios, with trials that reached P < 0.05 in navy. The right panel shows the fragility indices of the significant trials, with the dashed line separating indices of 5 or less."
#| fig-width: 10
#| fig-height: 3.8
#| out-width: "100%"
p1 <- ggplot(sims, aes(rr, fill = sig)) +
  geom_histogram(binwidth = 0.05, boundary = 1) +
  geom_vline(xintercept = 0.70, linewidth = 0.8) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#041E42"),
                    labels = c("Not significant", "P < 0.05"), name = NULL) +
  labs(x = "Observed risk ratio", y = "Trials") + theme(legend.position = "top")
p2 <- ggplot(sig_trials, aes(fi)) +
  geom_bar(fill = "#041E42") +
  geom_vline(xintercept = 5.5, colour = "#B22222", linetype = "dashed") +
  labs(x = "Fragility index (patients)", y = "Significant trials")
patchwork::wrap_plots(p1, p2)

