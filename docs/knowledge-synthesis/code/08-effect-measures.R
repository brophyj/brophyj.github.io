# R code for chapter: 08-effect-measures.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch08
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
  library(survival)
  library(epiR)
})


## -----------------------------------------------------------------------------
#| label: z-two-studies
two_studies <- data.frame(study = c("A", "B"), effect = c(0.50, 0.50), se = c(0.20, 0.05)) |>
  mutate(z = effect / se,                 # test statistic
         p = format.pval(2 * pnorm(-abs(z)), digits = 2, eps = 1e-4,       # two-sided P value,
                        scientific = FALSE))                           # shown as "<0.0001" if tiny
kable(two_studies, digits = c(0, 2, 2, 1, 0),
      col.names = c("Study", "Effect estimate", "Standard error", "Z = estimate / SE",
                    "Two-sided P"),
      caption = "Two hypothetical studies with the same effect estimate and different precision.")


## -----------------------------------------------------------------------------
#| label: binary-hand
a <- 15; b <- 85; c <- 30; d <- 70        # the 2x2 table of @tbl-two-by-two
n1 <- a + b; n0 <- c + d
p1 <- a / n1; p0 <- c / n0                # risks: 0.15 treated, 0.30 control

rd    <- p1 - p0                          # risk difference and its SE
se_rd <- sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
log_rr    <- log(p1 / p0)                 # log risk ratio and its SE
se_log_rr <- sqrt(1/a - 1/n1 + 1/c - 1/n0)
log_or    <- log((a * d) / (b * c))       # log odds ratio and its SE
se_log_or <- sqrt(1/a + 1/b + 1/c + 1/d)

# 95% CI = estimate +/- 1.96 SE, computed on the log scale for the ratios and back-transformed
binary_ex <- tibble::tibble(
  measure  = c("Risk difference", "Risk ratio", "Odds ratio"),
  estimate = c(rd, exp(log_rr), exp(log_or)),
  lower    = c(rd - 1.96 * se_rd, exp(log_rr - 1.96 * se_log_rr), exp(log_or - 1.96 * se_log_or)),
  upper    = c(rd + 1.96 * se_rd, exp(log_rr + 1.96 * se_log_rr), exp(log_or + 1.96 * se_log_or)))
kable(binary_ex, digits = 3,
      col.names = c("Measure", "Estimate", "95% CI, lower limit", "95% CI, upper limit"),
      caption = "Hand calculation for the hypothetical trial (15/100 treated, 30/100 control).")
# c(se_rd, se_log_rr, se_log_or)   # the three standard errors, 0.058, 0.283 and 0.355


## -----------------------------------------------------------------------------
#| label: binary-packages
# epiR: epi.2by2() needs the counts as an R table, events in the first column, treated in the first row.
# Rows 1 to 3 of its massoc.summary are the risk ratio, odds ratio and risk difference.
tab <- as.table(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                       dimnames = list(c("Treated", "Control"), c("Event", "No event"))))
epi_sum <- epi.2by2(dat = tab, method = "cohort.count")$massoc.summary
# print(epi_sum)   # epiR's full summary, with columns var, est, lower, upper. Rows 1 to 3 are
#                   # named "Inc risk ratio", "Inc odds ratio" and "Attrib inc risk *" (the RD per 100)
epi_est <- rbind(epi_sum[3, 2:4] / 100,   # risk difference, converted from per 100 to a proportion
                 epi_sum[1, 2:4],         # risk ratio
                 epi_sum[2, 2:4])         # odds ratio

# metafor: yi is the estimate (log scale for RR and OR), vi its variance
mf <- lapply(c("RD", "RR", "OR"), function(m) escalc(measure = m, ai = a, bi = b, ci = c, di = d))
mf_est <- t(sapply(mf, function(e) c(e$yi, e$yi - 1.96 * sqrt(e$vi), e$yi + 1.96 * sqrt(e$vi))))
# mf_est is a 3 x 3 matrix, one row per measure (RD, RR, OR), columns estimate, lower, upper
mf_est[2:3, ] <- exp(mf_est[2:3, ])       # back-transform the RR and OR rows

# ci_txt(): takes an estimate and its lower and upper limits (numbers or vectors) and returns text
# such as "0.500 (0.287 to 0.870)", so the three methods can sit side by side in one table
ci_txt <- function(est, lo, hi) sprintf("%.3f (%.3f to %.3f)", est, lo, hi)
kable(data.frame(
  Measure   = binary_ex$measure,
  hand      = ci_txt(binary_ex$estimate, binary_ex$lower, binary_ex$upper),
  epiR      = ci_txt(epi_est$est, epi_est$lower, epi_est$upper),
  metafor   = ci_txt(mf_est[, 1], mf_est[, 2], mf_est[, 3])),
  col.names = c("Measure", "By hand", "epiR::epi.2by2()", "metafor::escalc()"),
  caption = "Estimate (95% CI) from the three methods.")


## -----------------------------------------------------------------------------
#| label: noncollapsible
# odds(): takes a risk p (between 0 and 1) and returns the odds p / (1 - p)
odds <- function(p) p / (1 - p)
# risk_from_or(): takes a control risk p0 and an odds ratio, and returns the treated risk.
# It multiplies the control odds by the OR and converts the odds back to a risk, o / (1 + o).
# Needed to build strata in which treatment has exactly the OR we choose.
risk_from_or <- function(p0, or) { o <- odds(p0) * or; o / (1 + o) }
# risk_from_or(0.2, 2)   # 0.333: control odds 0.25 doubled to 0.5, a risk of 1/3
p0_strata <- c(0.2, 0.6)                          # control risks in the two strata
p1_strata <- risk_from_or(p0_strata, or = 2)      # treatment doubles the odds in each stratum
collapse <- data.frame(
  group = c("Low-risk stratum", "High-risk stratum", "Whole trial (strata of equal size)"),
  p0 = c(p0_strata, mean(p0_strata)),
  p1 = c(p1_strata, mean(p1_strata))) |>
  mutate(OR = odds(p1) / odds(p0), RR = p1 / p0)
kable(collapse, digits = 2,
      col.names = c("Group", "Control risk", "Treated risk", "Odds ratio", "Risk ratio"),
      caption = "A trial with two equal-sized strata in which treatment doubles the odds in each stratum.")


## -----------------------------------------------------------------------------
#| label: nnt-baseline
nnt_tab <- tibble::tibble(baseline_risk = c(0.30, 0.10, 0.02)) |>
  mutate(rd = baseline_risk * (0.5 - 1),         # RD = p0 x (RR - 1) with RR = 0.5
         nnt = ceiling(1 / abs(rd)))
kable(nnt_tab, digits = 3, col.names = c("Baseline risk", "Risk difference", "NNT"),
      caption = "Risk difference and NNT implied by a risk ratio of 0.5 at three baseline risks.")


## -----------------------------------------------------------------------------
#| label: fig-baseline-risk
#| fig-cap: "Risk difference and odds ratio when the risk ratio is constant at 0.50, as baseline (control) risk varies. The grey line in each panel marks no effect (1 for the ratios, 0 for the risk difference)."
#| fig-width: 9
#| fig-height: 4
panel_names <- c(ratio = "Ratio measures (no effect = 1)", diff = "Risk difference (no effect = 0)")
tibble::tibble(p0 = seq(0.01, 0.6, by = 0.01)) |>
  mutate(`Risk ratio` = 0.5,
         `Odds ratio` = (0.5 * p0 / (1 - 0.5 * p0)) / (p0 / (1 - p0)),
         `Risk difference` = p0 * (0.5 - 1)) |>
  pivot_longer(-p0, names_to = "measure", values_to = "value") |>
  mutate(panel = factor(ifelse(measure == "Risk difference", panel_names["diff"], panel_names["ratio"]),
                        levels = panel_names)) |>
  ggplot(aes(p0, value, colour = measure)) +
  geom_hline(data = data.frame(panel = factor(panel_names, levels = panel_names), null = c(1, 0)),
             aes(yintercept = null), colour = "grey50") +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ panel, scales = "free_y") +
  scale_colour_manual(values = c("Risk ratio" = "#041E42", "Odds ratio" = "#F28E2B",
                                 "Risk difference" = "#C8102E"), name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Baseline (control) risk", y = "Value of the measure") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: md-variance
md_ex <- data.frame(m1i = 103, sd1i = 5.5, n1i = 40,     # group 1: mean, SD, n
                    m2i = 100, sd2i = 4.5, n2i = 60)     # group 2
sp2   <- with(md_ex, ((n1i - 1) * sd1i^2 + (n2i - 1) * sd2i^2) / (n1i + n2i - 2))  # pooled variance
v_md <- c(with(md_ex, sd1i^2 / n1i + sd2i^2 / n2i),
          escalc(measure = "MD", m1i = m1i, sd1i = sd1i, n1i = n1i,
                 m2i = m2i, sd2i = sd2i, n2i = n2i, data = md_ex)$vi,
          with(md_ex, sp2 * (1 / n1i + 1 / n2i)))
kable(data.frame(
  method = c("Unequal SDs, by hand", "Unequal SDs, escalc() default", "Pooled SD (assumes equal SDs)"),
  var = v_md, se = sqrt(v_md),
  ci = sprintf("%.2f to %.2f", 3 - 1.96 * sqrt(v_md), 3 + 1.96 * sqrt(v_md))),
  digits = 3, col.names = c("Method", "Variance of MD", "SE of MD", "95% CI for MD of 3"),
  caption = "Variance of a mean difference of 3 (n = 40 and 60, SDs 5.5 and 4.5), computed three ways.")


## -----------------------------------------------------------------------------
#| label: paired-r
paired <- tibble::tibble(r = c(0, 0.5, 0.9, 0.99)) |>
  mutate(sd_diff = sqrt(10^2 + 10^2 - 2 * r * 10 * 10), se_md = sd_diff / sqrt(50))
kable(paired, digits = 2, col.names = c("Correlation r", "SD of differences", "SE of MD"),
      caption = "Standard error of a paired mean difference with SDs of 10 and n = 50.")


## -----------------------------------------------------------------------------
#| label: smd-example
sp     <- sqrt(sp2)                                         # pooled SD (from md-variance)
d_hand <- with(md_ex, (m1i - m2i) / sp)                     # Cohen's d
J      <- with(md_ex, 1 - 3 / (4 * (n1i + n2i) - 9))        # small-sample correction
v_d    <- with(md_ex, (n1i + n2i) / (n1i * n2i) + d_hand^2 / (2 * (n1i + n2i)))   # Var(d), formula above
smd    <- escalc(measure = "SMD", m1i = m1i, sd1i = sd1i, n1i = n1i,
                 m2i = m2i, sd2i = sd2i, n2i = n2i, data = md_ex)   # yi = Hedges' g, vi = its variance
kable(data.frame(
  quantity = c("Mean difference", "Pooled SD", "Cohen's d = MD / pooled SD",
               "Correction factor J", "Hedges' g = d × J, by hand", "Hedges' g from escalc() (yi)",
               "Variance of d, by hand", "Variance of g from escalc() (vi)", "95% CI for g"),
  value = c(sprintf("%.2f", c(3, sp, d_hand)), sprintf("%.4f", J),
            sprintf("%.3f", c(d_hand * J, smd$yi)), sprintf("%.4f", c(v_d, smd$vi)),
            sprintf("%.2f to %.2f", smd$yi - 1.96 * sqrt(smd$vi), smd$yi + 1.96 * sqrt(smd$vi)))),
  col.names = c("Quantity", "Value"), align = "lr",
  caption = "Cohen's d and Hedges' g for the two groups of the mean difference example.")


## -----------------------------------------------------------------------------
#| label: molloy
molloy <- escalc(measure = "ZCOR", ri = ri, ni = ni, data = dat.molloy2014,   # yi = Fisher's z, vi = 1/(n - 3)
                 slab = paste(authors, year, sep = ", "))
res_molloy <- rma(yi, vi, data = molloy)                    # random effects (REML)
pr_molloy  <- predict(res_molloy, transf = transf.ztor)     # metafor: pooled z, CI and PI back-transformed to r
# print(res_molloy)   # full model summary on the z scale; I2 and the pooled values are quoted below
kable(data.frame(
  k  = res_molloy$k,
  r  = pr_molloy$pred,
  ci = sprintf("%.2f to %.2f", pr_molloy$ci.lb, pr_molloy$ci.ub),
  pi = sprintf("%.2f to %.2f", pr_molloy$pi.lb, pr_molloy$pi.ub),
  I2 = res_molloy$I2),
  digits = c(0, 2, 0, 0, 0),
  col.names = c("Studies", "Pooled correlation r", "95% CI", "95% prediction interval", "I² (%)"),
  caption = "Random-effects meta-analysis of the correlation between conscientiousness and adherence, back-transformed from Fisher's z.")


## -----------------------------------------------------------------------------
#| label: fig-molloy-forest
#| fig-cap: "Correlation between conscientiousness and medication adherence in 16 studies, pooled on Fisher's z scale and back-transformed [@molloy2014]. Squares are sized by the study's random-effects weight, and horizontal lines are 95% CIs. The diamond is the pooled correlation with its 95% CI, and the dotted line extending either side of it is the 95% prediction interval."
#| fig-width: 8
#| fig-height: 6.5
# Study rows: 95% CI on the z scale, then everything back-transformed to r
molloy_df <- data.frame(study = attr(molloy$yi, "slab"),
                        z = molloy$yi, se = sqrt(molloy$vi)) |>
  mutate(r = transf.ztor(z), lo = transf.ztor(z - 1.96 * se), hi = transf.ztor(z + 1.96 * se),
         wt = weights(res_molloy),                       # random-effects weights (%)
         y = rev(seq_along(study)) + 2)                  # rows 3 to 18, pooled result at row 1
diamond <- data.frame(x = c(pr_molloy$ci.lb, pr_molloy$pred, pr_molloy$ci.ub, pr_molloy$pred),
                      y = c(1, 1.35, 1, 0.65))
ggplot(molloy_df, aes(y = y)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
  geom_point(aes(x = r, size = wt), shape = 15, colour = "#041E42") +
  geom_segment(aes(x = pr_molloy$pi.lb, xend = pr_molloy$pi.ub, y = 1, yend = 1),
               linetype = "dotted", linewidth = 0.8) +
  geom_polygon(data = diamond, aes(x = x, y = y), fill = "#C8102E") +
  scale_y_continuous(breaks = c(molloy_df$y, 1), labels = c(molloy_df$study, "Random-effects pooled r"),
                     expand = expansion(add = 0.6)) +
  scale_size_area(max_size = 4, guide = "none") +
  labs(x = "Correlation (r)", y = NULL)


## -----------------------------------------------------------------------------
#| label: hazard-to-risk
risk_ctl <- 0.10; t_end <- 5; hr <- 0.80
h_ctl <- -log(1 - risk_ctl) / t_end          # constant control hazard per person-year
h_trt <- hr * h_ctl                          # hazard on treatment
risk_trt  <- 1 - exp(-h_trt * t_end)         # 5-year cumulative incidence on treatment
H_stop    <- h_trt * 2 + h_ctl * 3           # treated for 2 years, then back to the control hazard
risk_stop <- 1 - exp(-H_stop)
# c(h_ctl, h_trt, risk_trt, risk_stop)   # hazards and 5-year risks, all quoted in the text below
curves <- tibble::tibble(t = seq(0, 5, by = 0.05)) |>
  mutate(Control = 1 - exp(-h_ctl * t),
         Treated = 1 - exp(-h_trt * t),
         `Treated for 2 years, then stopped` = 1 - exp(-ifelse(t <= 2, h_trt * t, h_trt * 2 + h_ctl * (t - 2)))) |>
  pivot_longer(-t, names_to = "group", values_to = "risk")


## -----------------------------------------------------------------------------
#| label: fig-hazard-to-risk
#| fig-cap: "Cumulative incidence from constant hazards. The control curve reaches 10% at 5 years, and the treated curve has a hazard ratio of 0.80 throughout. In the third curve treatment stops after 2 years and the hazard returns to that of the control group."
#| fig-width: 7.5
#| fig-height: 4
ggplot(curves, aes(t, 100 * risk, colour = group, linetype = group)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c(Control = "grey45", Treated = "#041E42",
                                 `Treated for 2 years, then stopped` = "#E69F00"), name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "22"), name = NULL) +
  labs(x = "Years", y = "Cumulative incidence (%)") +
  theme(legend.position = "bottom", legend.key.width = unit(2.5, "lines"))


## -----------------------------------------------------------------------------
#| label: veteran-baseline
vet <- survival::veteran |>
  mutate(trt = factor(trt, levels = 1:2, labels = c("Standard", "Test")))
vet |>
  group_by(trt) |>
  summarise(n = n(), karno = mean(karno), age = mean(age)) |>
  kable(digits = 1, col.names = c("Arm", "Patients", "Mean Karnofsky score", "Mean age (years)"),
        caption = "Baseline characteristics by arm in the veteran trial.")


## -----------------------------------------------------------------------------
#| label: veteran-cox
fit_unadj <- coxph(Surv(time, status) ~ trt, data = vet)
fit_adj   <- coxph(Surv(time, status) ~ trt + karno + age, data = vet)
# hr_row(): takes a fitted coxph model and a label, and returns a one-row data frame with the
# HR for test vs standard and its 95% CI, so the two models can be stacked into one table
hr_row <- function(fit, model) {
  # coxph() names the coefficient by pasting the variable name and the factor level: trt + Test
  ci <- summary(fit)$conf.int["trtTest", ]
  data.frame(Model = model, HR = ci[["exp(coef)"]],
             CI = sprintf("%.2f to %.2f", ci[["lower .95"]], ci[["upper .95"]]))
}
kable(rbind(hr_row(fit_unadj, "Unadjusted"),
            hr_row(fit_adj, "Adjusted for Karnofsky score and age")),
      digits = 2, col.names = c("Model", "HR, test vs standard", "95% CI"),
      caption = "Hazard ratio for death, test vs standard chemotherapy, with and without adjustment.")
# print(summary(fit_adj))   # full model, including the HR per point of Karnofsky score (0.97)


## -----------------------------------------------------------------------------
#| label: fig-veteran-km
#| fig-cap: "Kaplan-Meier survival curves for standard and test chemotherapy in the veteran lung cancer trial. The curves cross."
#| fig-width: 7
#| fig-height: 4.5
km <- survfit(Surv(time, status) ~ trt, data = vet)
km_df <- tibble::tibble(time = km$time, surv = km$surv,
                        arm = rep(sub("trt=", "", names(km$strata)), km$strata))
ggplot(km_df, aes(time, surv, colour = arm)) +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = c(Standard = "#C8102E", Test = "#041E42"), name = NULL) +
  labs(x = "Days", y = "Survival probability") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: veteran-zph
zph <- cox.zph(fit_adj)   # survival: test of proportional hazards from scaled Schoenfeld residuals
kable(data.frame(Covariate = c("Treatment", "Karnofsky score", "Age", "All together (GLOBAL)"),
                 chisq = zph$table[, "chisq"], df = zph$table[, "df"],
                 p = format.pval(zph$table[, "p"], digits = 2, eps = 0.001), row.names = NULL),
      digits = c(0, 2, 0, 0),
      col.names = c("Covariate", "Chi-squared", "Degrees of freedom", "P"),
      caption = "Tests of proportional hazards for the adjusted Cox model (cox.zph).")


## -----------------------------------------------------------------------------
#| label: fig-veteran-zph
#| fig-cap: "Scaled Schoenfeld residuals against time for each covariate in the adjusted Cox model, with a smoothed (loess) trend and its 95% confidence band. Each point estimates the coefficient (log hazard ratio) at that death time. The dashed line is the constant coefficient fitted by the Cox model and the grey line is no effect. A trend away from the dashed line indicates a non-proportional effect."
#| fig-width: 10
#| fig-height: 3.5
cov_labels <- c("Treatment (test vs standard)", "Karnofsky score (per point)", "Age (per year)")
zph_df <- data.frame(time = zph$time, zph$y) |>
  pivot_longer(-time, names_to = "covariate", values_to = "beta_t") |>
  mutate(covariate = factor(covariate, levels = c("trt", "karno", "age"), labels = cov_labels))
coef_df <- data.frame(covariate = factor(cov_labels, levels = cov_labels), beta = coef(fit_adj))
ggplot(zph_df, aes(time, beta_t)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_hline(data = coef_df, aes(yintercept = beta), linetype = "dashed") +
  geom_point(alpha = 0.5, size = 1) +
  geom_smooth(method = "loess", formula = y ~ x, colour = "#C8102E", fill = "#C8102E", alpha = 0.2) +
  facet_wrap(~ covariate, scales = "free_y") +
  labs(x = "Days", y = "Coefficient at that time (log HR)")


## -----------------------------------------------------------------------------
#| label: veteran-cox-refit
vet <- vet |> mutate(karno_grp = cut(karno, c(0, 40, 60, 100)))       # three Karnofsky groups
fit_strat <- coxph(Surv(time, status) ~ trt + strata(karno_grp) + age, data = vet)
fit_tt    <- coxph(Surv(time, status) ~ trt + karno + tt(karno) + age, data = vet,
                   tt = function(x, t, ...) x * log(t + 20))           # survival: time-varying effect
kable(rbind(hr_row(fit_unadj, "Unadjusted"),
            hr_row(fit_adj,   "Adjusted, constant Karnofsky effect"),
            hr_row(fit_strat, "Adjusted, stratified on Karnofsky group"),
            hr_row(fit_tt,    "Adjusted, Karnofsky effect varying with log time")),
      digits = 2, col.names = c("Model", "HR, test vs standard", "95% CI"),
      caption = "Treatment hazard ratio in the veteran trial under four Cox models.")


## -----------------------------------------------------------------------------
#| label: veteran-rmst
tau <- 400
# summary(km, times = tau)$n.risk   # patients still at risk at 400 days, by arm (quoted above)
rm_tab  <- summary(km, rmean = tau)$table[, c("rmean", "se(rmean)")]   # survival: RMST and its SE, by arm
rm_diff <- rm_tab["trt=Test", "rmean"] - rm_tab["trt=Standard", "rmean"]
rm_se   <- sqrt(sum(rm_tab[, "se(rmean)"]^2))                            # arms are independent
kable(data.frame(
  Arm = c("Standard", "Test", "Difference (test − standard)"),
  rmst = c(rm_tab[, "rmean"], rm_diff),
  se   = c(rm_tab[, "se(rmean)"], rm_se),
  ci   = sprintf("%.0f to %.0f", c(rm_tab[, "rmean"], rm_diff) - 1.96 * c(rm_tab[, "se(rmean)"], rm_se),
                 c(rm_tab[, "rmean"], rm_diff) + 1.96 * c(rm_tab[, "se(rmean)"], rm_se)),
  row.names = NULL),
  digits = 0, col.names = c("", "RMST to 400 days (days)", "SE", "95% CI"),
  caption = "Restricted mean survival time to 400 days in the veteran trial.")


## -----------------------------------------------------------------------------
#| label: fig-veteran-rmst
#| fig-cap: "Restricted mean survival time to 400 days in the veteran trial. Each arm's RMST is the area under its Kaplan-Meier curve up to the dashed line at 400 days. The shaded area between the curves is the difference in RMST, red where standard chemotherapy is ahead and blue where the test drug is ahead."
#| fig-width: 7
#| fig-height: 4.5
# surv_at(): takes one arm's Kaplan-Meier data (columns time and surv) and a vector of times,
# and returns that arm's survival at each time (1 before the first event). It is needed to put
# both curves on the same time grid so the area between them can be drawn and added up.
surv_at <- function(d, t) stepfun(d$time, c(1, d$surv))(t)
grid  <- sort(unique(c(0, km_df$time[km_df$time < tau])))              # start of each interval
gap <- tibble::tibble(
  start = grid, end = c(grid[-1], tau),
  s_std  = surv_at(filter(km_df, arm == "Standard"), grid),
  s_test = surv_at(filter(km_df, arm == "Test"), grid)) |>
  mutate(ahead = ifelse(s_test > s_std, "Test", "Standard"),
         area  = (end - start) * (s_test - s_std))                    # signed area, days
area_by_arm <- gap |> group_by(ahead) |> summarise(days = sum(abs(area)))
# area_by_arm   # days of RMST gained where each arm is ahead, quoted below
ggplot(km_df |> filter(time <= tau), aes(time, surv, colour = arm)) +
  geom_rect(data = gap, aes(xmin = start, xmax = end, ymin = pmin(s_std, s_test),
                            ymax = pmax(s_std, s_test), fill = ahead),
            inherit.aes = FALSE, alpha = 0.35) +
  geom_step(linewidth = 1) +
  geom_vline(xintercept = tau, linetype = "dashed") +
  scale_colour_manual(values = c(Standard = "#C8102E", Test = "#041E42"), name = NULL) +
  scale_fill_manual(values = c(Standard = "#C8102E", Test = "#041E42"), name = NULL) +
  labs(x = "Days", y = "Survival probability") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: fig-whi
#| fig-cap: "Hazard ratios for coronary heart disease by year of follow-up in the Women's Health Initiative trial of estrogen plus progestin. Data from Table 2 of @manson2003whi. The dashed line is the overall HR of 1.24."
#| fig-width: 7
#| fig-height: 3.8
whi <- tibble::tibble(
  year = factor(c("1", "2", "3", "4", "5", "6+"), levels = c("1", "2", "3", "4", "5", "6+")),
  cases_ht = c(42, 38, 19, 32, 29, 28), rate_ht = c(0.50, 0.45, 0.23, 0.39, 0.41, 0.37),  # rates: % per year
  cases_pl = c(23, 28, 15, 25, 19, 37), rate_pl = c(0.29, 0.35, 0.19, 0.32, 0.28, 0.56),
  hr = c(1.81, 1.34, 1.27, 1.25, 1.45, 0.70),
  lo = c(1.09, 0.82, 0.64, 0.74, 0.81, 0.42),
  hi = c(3.01, 2.18, 2.50, 2.12, 2.59, 1.14))
ggplot(whi, aes(year, hr)) +
  geom_hline(yintercept = 1) +
  geom_hline(yintercept = 1.24, linetype = "dashed", colour = "#C8102E") +
  geom_pointrange(aes(ymin = lo, ymax = hi), colour = "#041E42") +
  scale_y_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) +
  labs(x = "Year of follow-up", y = "Hazard ratio (log scale)")


## -----------------------------------------------------------------------------
#| label: whi-absolute
# Treat each annual rate (% per year) as a constant hazard within that year, years 1 to 5
H_ht <- sum(whi$rate_ht[1:5]) / 100;  H_pl <- sum(whi$rate_pl[1:5]) / 100   # 5-year cumulative hazards
risk5_ht <- 1 - exp(-H_ht);  risk5_pl <- 1 - exp(-H_pl)                     # 5-year cumulative incidence
# rmst5(): takes five annual rates in % per year (years 1 to 5) and returns the RMST over
# 5 years, in years. For each year it multiplies survival at the start of the year, exp(-H),
# by (1 - exp(-r)) / r, the time lived during a year at constant hazard r, and sums the years.
# Needed because the paper reports rates, not survival curves.
rmst5 <- function(rates) {
  r <- rates / 100; H <- c(0, cumsum(r))[1:5]
  sum(exp(-H) * (1 - exp(-r)) / r)
}
rmst_loss_days <- (rmst5(whi$rate_pl[1:5]) - rmst5(whi$rate_ht[1:5])) * 365.25

# Year-by-year steps, for display
whi_steps <- tibble::tibble(
  year   = 1:5,
  H_ht   = cumsum(whi$rate_ht[1:5]) / 100,  H_pl = cumsum(whi$rate_pl[1:5]) / 100,
  ci_ht  = 100 * (1 - exp(-H_ht)),          ci_pl = 100 * (1 - exp(-H_pl)),
  excess = 10 * (ci_ht - ci_pl))                                  # per 1000 women
kable(whi_steps, digits = c(0, 4, 4, 2, 2, 1),
      col.names = c("End of year", "Cumulative hazard, HT", "Cumulative hazard, placebo",
                    "Cumulative incidence, HT (%)", "Cumulative incidence, placebo (%)",
                    "Excess events per 1000 women"),
      caption = "Cumulative coronary heart disease risk from the published WHI annual rates (HT, hormone therapy).")
# c(rmst5(whi$rate_ht[1:5]), rmst5(whi$rate_pl[1:5]))   # 5-year RMST in years in each arm, both just under 5


## -----------------------------------------------------------------------------
#| label: recurrent-rates
# One row per patient: number of recurrences and months of follow-up
bl <- survival::bladder1 |>
  filter(treatment %in% c("placebo", "thiotepa")) |>
  group_by(id, treatment) |>
  summarise(recurrences = first(recur), months = max(stop), .groups = "drop") |>
  filter(months > 0) |>          # drop the one placebo patient with no follow-up, whose log(0) offset is undefined
  mutate(treatment = droplevels(treatment))

# Crude rates: total recurrences divided by total follow-up
crude_rates <- bl |>
  group_by(treatment) |>
  summarise(patients = n(), max_per_patient = max(recurrences),
            recurrences = sum(recurrences), months = sum(months)) |>
  mutate(rate = 100 * recurrences / months)            # recurrences per 100 person-months
kable(crude_rates, digits = 1,
      col.names = c("Treatment", "Patients", "Most recurrences in one patient", "Recurrences",
                    "Person-months", "Rate per 100 person-months"),
      caption = "Crude recurrence rates, thiotepa vs placebo, in the bladder1 trial.")

# Poisson and negative binomial models with log(follow-up) as offset
fit_pois <- glm(recurrences ~ treatment + offset(log(months)), family = poisson, data = bl)
fit_nb   <- MASS::glm.nb(recurrences ~ treatment + offset(log(months)), data = bl)   # MASS: negative binomial GLM
dispersion <- sum(residuals(fit_pois, type = "pearson")^2) / fit_pois$df.residual  # about 1 if Poisson fits

# rr_row(): takes a fitted Poisson or negative binomial model and a label, and returns a
# one-row data frame with the rate ratio for thiotepa vs placebo and its 95% CI (Wald, log scale),
# so the two models can be stacked into one table
rr_row <- function(fit, model) {
  est <- coef(fit)[["treatmentthiotepa"]]
  se  <- sqrt(vcov(fit)["treatmentthiotepa", "treatmentthiotepa"])
  data.frame(Model = model, RR = exp(est),
             CI = sprintf("%.2f to %.2f", exp(est - 1.96 * se), exp(est + 1.96 * se)))
}
kable(rbind(rr_row(fit_pois, "Poisson"), rr_row(fit_nb, "Negative binomial")),
      digits = 2, col.names = c("Model", "Rate ratio, thiotepa vs placebo", "95% CI"),
      caption = "Rate ratio for tumour recurrence, thiotepa vs placebo, from two count models.")
# dispersion   # Pearson dispersion statistic of the Poisson model, quoted below
se_trt <- function(fit) sqrt(vcov(fit)["treatmentthiotepa", "treatmentthiotepa"])  # SE of log rate ratio
nb_width_ratio <- se_trt(fit_nb) / se_trt(fit_pois)   # ratio of CI widths on the log scale

