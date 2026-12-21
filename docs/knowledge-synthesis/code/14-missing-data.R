# R code for chapter: 14-missing-data.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch14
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
  library(nlme)
  library(mice)
})


## -----------------------------------------------------------------------------
#| label: fig-mechanisms
#| fig-cap: "The same 2000 simulated patients under three missingness mechanisms. The bars show observed (navy) and missing (red) outcomes, stacked. The vertical lines show the true mean of everyone (black, solid), the mean of the observed (orange, dotted) and an estimate adjusted for the observed baseline value (green, dashed). The box gives each estimate's bias, its distance from the true mean."
#| fig-width: 10
#| fig-height: 4
#| out-width: "100%"
set.seed(42)
n <- 2000
baseline <- rnorm(n)                                        # observed for everyone
y <- 0.7 * baseline + rnorm(n, 0, sqrt(1 - 0.7^2))          # final outcome (higher = worse)
miss <- list(MCAR = rbinom(n, 1, 0.30),                     # a coin flip
             MAR  = rbinom(n, 1, plogis(-1 + 1.5 * baseline)),  # depends on observed baseline
             MNAR = rbinom(n, 1, plogis(-1 + 1.5 * y)))         # depends on the outcome itself
# purrr::imap_dfr() applies a function to each element of a list and its name,
# and stacks the resulting data frames (one row per mechanism here)
est <- imap_dfr(miss, \(m, nm) {
  obs <- m == 0
  fit <- lm(y ~ baseline, subset = obs)
  tibble::tibble(Mechanism = nm, pct = 100 * mean(m),
                 `True mean (everyone)` = mean(y), `Mean of observed only` = mean(y[obs]),
                 `Baseline-adjusted estimate` = mean(predict(fit, newdata = data.frame(baseline))))
}) |> mutate(Mechanism = factor(Mechanism, c("MCAR", "MAR", "MNAR")))
# tidyr::pivot_longer() turns the three estimate columns into rows, one line per estimate
lines <- est |> select(-pct) |>
  pivot_longer(-Mechanism, names_to = "Estimate", values_to = "x") |>
  mutate(Estimate = factor(Estimate, c("True mean (everyone)", "Mean of observed only",
                                       "Baseline-adjusted estimate")))
lab <- est |> mutate(label = sprintf("%.0f%% missing\nbias of observed mean %+.2f\nbias of adjusted estimate %+.2f", pct,
                                     `Mean of observed only` - `True mean (everyone)`,
                                     `Baseline-adjusted estimate` - `True mean (everyone)`))
imap_dfr(miss, \(m, nm) tibble::tibble(Mechanism = nm, y = y,
                                       Status = ifelse(m == 1, "Missing", "Observed"))) |>
  mutate(Status = factor(Status, c("Observed", "Missing")),
         Mechanism = factor(Mechanism, c("MCAR", "MAR", "MNAR"))) |>
  ggplot(aes(y)) +
  geom_histogram(aes(fill = Status), bins = 35, colour = "white") +
  geom_vline(data = lines, aes(xintercept = x, colour = Estimate, linetype = Estimate), linewidth = 1.1) +
  geom_label(data = lab, aes(x = -2.5, y = Inf, label = label), inherit.aes = FALSE,
             hjust = 0, vjust = 1.1, size = 3, fill = "white", label.size = 0, lineheight = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.5))) +
  facet_wrap(~ Mechanism) +
  scale_fill_manual(values = c(Observed = "#041E42", Missing = "#B22222"), name = NULL) +
  scale_colour_manual(values = c("black", "#E69F00", "#2E7D32"), name = NULL) +
  scale_linetype_manual(values = c("solid", "dotted", "dashed"), name = NULL) +
  coord_cartesian(xlim = c(-2.5, 2.5)) +
  labs(x = "Final outcome (higher = worse)", y = "Number of patients") +
  theme(legend.position = "bottom", legend.box = "vertical")


## -----------------------------------------------------------------------------
#| label: missing-sim
# sim_trial() generates one trial. It takes the number of patients per arm (n), the
# missingness mechanism ("MCAR", "MAR" or "MNAR") and the true effect at visit 3.
# It returns a list with the full outcome matrix Y (one row per patient, columns = baseline,
# visit 1, visit 2, visit 3, before dropout),
# the observed matrix Yobs (NA after dropout) and the treatment indicator trt.
# We need it to know the truth, which real trials never let us see.
sim_trial <- function(n = 150, mech = "MCAR", effect = -6) {
  trt <- rep(0:1, each = n)
  u   <- rnorm(2 * n, 0, 4)                                   # patient level
  s   <- rnorm(2 * n, 0, 6)                                   # patient response
  # visit t (0 = baseline): placebo changes by -3 points per visit, active by -3 + effect/3 = -5
  Y   <- sapply(0:3, \(t) 30 + u + (-3 + trt * effect / 3 + s / 3) * t + rnorm(2 * n, 0, 4))
  R   <- matrix(TRUE, 2 * n, 4)                               # TRUE = observed
  for (t in 2:4) {                                            # column t is visit t - 1
    # change from baseline plus the average placebo improvement (3 per visit) at that visit,
    # so a positive value means doing worse than the average placebo patient.
    # +3 * (t - 2) is the average placebo improvement at the previous visit (visit t - 2)
    worse_prev <- Y[, t - 1] - Y[, 1] + 3 * (t - 2)           # lack of improvement, previous visit
    worse_now  <- Y[, t]     - Y[, 1] + 3 * (t - 1)           # ... current visit (unseen if missing)
    lp <- switch(mech, MCAR = rep(-2.2, 2 * n),               # plogis(-2.2) = 10% per visit
                 MAR = -2.2 + 0.3 * worse_prev, MNAR = -2.2 + 0.3 * worse_now)
    R[, t] <- R[, t - 1] & rbinom(2 * n, 1, plogis(lp)) == 0  # monotone dropout
  }
  Yobs <- Y; Yobs[!R] <- NA
  list(Y = Y, Yobs = Yobs, trt = trt)
}
# coefse() takes a fitted lm or gls model and returns the estimate and SE of one
# coefficient (the treatment effect by default), so every method's result has the same form.
coefse <- function(fit, term = "trt") {
  s <- if (inherits(fit, "gls")) summary(fit)$tTable else summary(fit)$coefficients
  c(est = s[term, 1], se = s[term, 2])
}
# analyse() takes one simulated trial from sim_trial() and returns a data frame with one
# row per method (benchmark plus six methods) giving the estimated treatment effect at
# visit 3 and its SE. It applies every method to the same data so they can be compared.
analyse <- function(d) {
  Yo <- d$Yobs; trt <- d$trt; y0 <- Yo[, 1]; y3 <- Yo[, 4]
  last <- apply(Yo, 1, \(r) tail(na.omit(r), 1))               # last observed value (for LOCF)
  out <- list(
    `No missing data` = coefse(lm(d$Y[, 4] ~ trt + y0)),     # benchmark, before dropout
    `Complete case`   = coefse(lm(y3 ~ trt + y0)),
    LOCF              = coefse(lm(last ~ trt + y0)),
    BOCF              = coefse(lm(ifelse(is.na(y3), y0, y3) ~ trt + y0)),
    # base R ave() returns each patient's arm mean, used to fill in the missing values
    `Mean imputation` = coefse(lm(ifelse(is.na(y3), ave(y3, trt, FUN = \(x) mean(x, na.rm = TRUE)), y3) ~ trt + y0)))
  # mice::mice() creates m = 5 imputed data sets ("norm" = Bayesian linear regression);
  # with() fits the model to each and mice::pool() combines them by Rubin's rules.
  # The imputation model includes y1 and y2, the visits that drive MAR dropout
  imp <- mice(data.frame(trt, y0, y1 = Yo[, 2], y2 = Yo[, 3], y3), m = 5, method = "norm", printFlag = FALSE)
  pm  <- summary(pool(with(imp, lm(y3 ~ trt + y0))))
  out$`Multiple imputation` <- c(est = pm$estimate[2], se = pm$std.error[2])
  N    <- length(trt)
  long <- tibble::tibble(id = rep(1:N, 3), trt = rep(trt, 3), y0 = rep(y0, 3),
                         visit = factor(rep(1:3, each = N)), y = c(Yo[, 2:4])) |> filter(!is.na(y))
  # nlme::gls() fits the MMRM: corSymm() lets visits within a patient have any correlation,
  # and varIdent() lets each visit have its own variance
  mm <- gls(y ~ visit * trt + visit * y0, data = long,           # mixed model for repeated measures
            correlation = corSymm(form = ~ as.integer(visit) | id),
            weights = varIdent(form = ~ 1 | visit))
  # With visit 1 as the reference level, trt is the effect at visit 1 and visit3:trt the
  # extra effect at visit 3, so their sum is the effect at visit 3. The variance of a sum
  # of two estimates is var1 + var2 + 2 cov, the sum of all four entries of V
  V  <- vcov(mm)[c("trt", "visit3:trt"), c("trt", "visit3:trt")]
  out$`Mixed model (MMRM)` <- c(est = sum(coef(mm)[c("trt", "visit3:trt")]), se = sqrt(sum(V)))
  bind_rows(out, .id = "method")
}
set.seed(629)
# for each mechanism, simulate and analyse 150 trials, and stack the results in one data frame
sims <- map_dfr(c("MCAR", "MAR", "MNAR"), \(m) map_dfr(1:150, \(r) {
  d <- sim_trial(mech = m)
  analyse(d) |> mutate(mech = m, miss_pbo = mean(is.na(d$Yobs[d$trt == 0, 4])),
                       miss_act = mean(is.na(d$Yobs[d$trt == 1, 4])))
}))
sim_summary <- sims |>
  mutate(mech = factor(mech, c("MCAR", "MAR", "MNAR")),
         method = factor(method, c("No missing data", "Complete case", "LOCF", "BOCF",
                                   "Mean imputation", "Multiple imputation", "Mixed model (MMRM)"))) |>
  group_by(mech, method) |>
  summarise(est_mean = mean(est), mc_se = sd(est) / sqrt(n()),   # Monte Carlo SE of the average
            lo = mean(est - 1.96 * se), hi = mean(est + 1.96 * se),
            coverage = mean(abs(est + 6) < 1.96 * se),
            miss_pbo = mean(miss_pbo), miss_act = mean(miss_act), .groups = "drop")
miss_rates <- sim_summary |> distinct(mech, miss_pbo, miss_act)
# est_of() takes a mechanism and a method and returns the average estimate as text,
# so that the numbers quoted in the prose below come straight from the simulation
est_of <- \(mc, me) sprintf("%.2f", sim_summary$est_mean[sim_summary$mech == mc & sim_summary$method == me])
# print(sim_summary)  # average estimate, Monte Carlo SE, 95% CI limits and coverage, plotted in @fig-missing-sim


## -----------------------------------------------------------------------------
#| label: fig-missing-sim
#| fig-cap: "The benchmark (no missing data) and six analyses of 150 simulated trials under each mechanism (true effect −6, dashed line). Each point is the average estimate, and each bar the average 95% CI of a single trial. The percentages at right give the coverage, the proportion of trials whose 95% CI contains −6."
#| fig-width: 9
#| fig-height: 6.5
# forcats::fct_rev() reverses the order of factor levels, so methods read top to bottom
sim_summary |>
  mutate(method = forcats::fct_rev(method), cov_lab = sprintf("%.0f%%", 100 * coverage)) |>
  ggplot(aes(est_mean, method, colour = mech)) +
  geom_vline(xintercept = -6, linetype = "dashed", colour = "grey30") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi, group = forcats::fct_rev(mech)),
                  position = position_dodge(width = 0.7)) +
  geom_text(aes(x = 1.8, label = cov_lab, group = forcats::fct_rev(mech)), size = 3.3,
            position = position_dodge(width = 0.7), show.legend = FALSE) +
  coord_cartesian(xlim = c(-9, 2.3)) +
  scale_colour_manual(values = c(MCAR = "#2E7D32", MAR = "#E69F00", MNAR = "#B22222"), name = NULL) +
  labs(x = "Estimated treatment effect at visit 3 (true = −6)", y = NULL) +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-missing-sim
#| tbl-cap: "Average estimated treatment effect (true value −6) over 150 simulated trials, with the coverage of the 95% CI in brackets, by method and missingness mechanism. Coverage should be close to 95%. The last two rows give the average percentage of each arm missing at visit 3."
sim_tab <- sim_summary |>
  mutate(cell = sprintf("%.2f (%.0f%%)", est_mean, 100 * coverage)) |>
  select(Method = method, mech, cell) |>
  pivot_wider(names_from = mech, values_from = cell) |>
  mutate(Method = as.character(Method))
miss_tab <- miss_rates |>
  pivot_longer(c(miss_pbo, miss_act), names_to = "arm", values_to = "p") |>
  mutate(Method = ifelse(arm == "miss_pbo", "Missing at visit 3, placebo arm", "Missing at visit 3, active arm"),
         p = sprintf("%.0f%%", 100 * p)) |>
  select(-arm) |>
  pivot_wider(names_from = mech, values_from = p)
bind_rows(sim_tab, miss_tab) |>
  kable(align = "lccc", col.names = c("Method", "MCAR, estimate (coverage)", "MAR, estimate (coverage)", "MNAR, estimate (coverage)"))


## -----------------------------------------------------------------------------
#| label: tbl-mar-why
#| tbl-cap: "One large simulated MAR trial. Patients observed at visit 2, by whether they are still observed at visit 3. Changes from baseline are in points (negative = improvement). The visit-3 change of the dropouts is known only in a simulation."
set.seed(2024)
big <- sim_trial(n = 5000, mech = "MAR")
big_df <- tibble::tibble(arm = ifelse(big$trt == 1, "Active", "Placebo"),
                         y0 = big$Y[, 1], y1 = big$Y[, 2], y2 = big$Y[, 3], y3 = big$Y[, 4],
                         seen2 = !is.na(big$Yobs[, 3]), seen3 = !is.na(big$Yobs[, 4]))
big_df |>
  filter(seen2) |>                                          # observed at visit 2
  mutate(Status = ifelse(seen3, "Observed at visit 3", "Dropped out before visit 3")) |>
  group_by(Arm = arm, Status) |>
  summarise(Patients = n(), `Mean baseline score` = mean(y0),
            `Mean change at visit 2 (observed)` = mean(y2 - y0),
            `Mean change at visit 3 (true)` = mean(y3 - y0), .groups = "drop") |>
  arrange(desc(Arm), desc(Status)) |>
  kable(digits = 1, align = "llcccc")


## -----------------------------------------------------------------------------
#| label: tbl-mar-why-cc
#| tbl-cap: "Treatment coefficient (true effect at visit 3 = −6) in the large simulated MAR trial, from regressions with and without the post-randomisation visits 1 and 2 as covariates."
# fit_trt() takes a model formula and a data set, fits lm(), and returns the treatment
# coefficient and its SE, so the four regressions can be shown side by side
fit_trt <- function(fml, dat) {
  s <- summary(lm(fml, data = dat |> mutate(trt = as.integer(arm == "Active"))))$coefficients
  c(est = s["trt", 1], se = s["trt", 2])
}
mar_cc <- tibble::tibble(
  Data = c("Full data (no dropout)", "Full data (no dropout)", "Completers only", "Completers only"),
  Covariates = rep(c("Baseline", "Baseline, visit 1 and visit 2"), 2),
  fit = list(fit_trt(y3 ~ trt + y0, big_df), fit_trt(y3 ~ trt + y0 + y1 + y2, big_df),
             fit_trt(y3 ~ trt + y0, filter(big_df, seen3)),
             fit_trt(y3 ~ trt + y0 + y1 + y2, filter(big_df, seen3)))) |>
  mutate(est = map_dbl(fit, "est"), se = map_dbl(fit, "se"))
mar_cc |>
  mutate(`Treatment coefficient (95% CI)` = sprintf("%.2f (%.2f to %.2f)", est, est - 1.96 * se, est + 1.96 * se)) |>
  select(Data, Covariates, `Treatment coefficient (95% CI)`) |>
  kable(align = "llc")


## -----------------------------------------------------------------------------
#| label: fig-locf
#| fig-cap: "A single improving patient (symptom score, higher is worse) who drops out after week 4. LOCF freezes the score at the last observed value, while the patient would have gone on improving. The arrow at week 12 is the LOCF error for this patient."
#| fig-width: 7
#| fig-height: 3.8
set.seed(99)
# true_traj() takes a time in weeks and returns the patient's expected score at that time.
# It falls (improves) at every week from 0 to 12, by 3 points a week at first and more slowly later
true_traj <- function(t) 50 - 3 * t + 0.1 * t^2
obs4 <- true_traj(0:4) + rnorm(5, 0, 2)                      # observed weeks 0 to 4, with noise
locf_val <- last(obs4)                                       # the value LOCF carries forward
followed <- locf_val + true_traj(4:12) - true_traj(4)        # path from week 4 if followed
locf_err <- locf_val - last(followed)                        # LOCF minus true score at week 12
# print(c(locf_val, last(followed), locf_err))   # LOCF value, true week-12 value and their gap, quoted below
tibble::tibble(time = c(0:4, 4:12, 4:12),
               value = c(obs4, rep(locf_val, 9), followed),
               type = c(rep("Observed (dropout after week 4)", 5), rep("LOCF imputation", 9),
                        rep("True path (if followed)", 9))) |>
  mutate(type = factor(type, c("Observed (dropout after week 4)", "LOCF imputation", "True path (if followed)"))) |>
  ggplot(aes(time, value, colour = type, linetype = type)) +
  geom_line(linewidth = 1) +
  geom_point(data = \(d) filter(d, type == "Observed (dropout after week 4)"), size = 2, show.legend = FALSE) +
  geom_vline(xintercept = 4, linetype = "dotted", colour = "grey50") +
  annotate("segment", x = 12.3, xend = 12.3, y = locf_val, yend = last(followed),
           arrow = arrow(ends = "both", length = unit(0.08, "inches")), colour = "grey30") +
  annotate("text", x = 12.45, y = (locf_val + last(followed)) / 2, hjust = 0, size = 3.3,
           label = sprintf("LOCF error\n%+.1f points", locf_err)) +
  scale_colour_manual(values = c("#041E42", "#B22222", "#E69F00"), name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed", "solid"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 12, 2)) +
  coord_cartesian(xlim = c(0, 14)) +
  labs(x = "Week", y = "Symptom score (higher = worse)") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-delta-adjust
#| tbl-cap: "δ-adjusted multiple imputation in one large simulated MNAR trial (true effect −6). δ points are added to every imputed visit-3 score in both arms (positive δ = the missing did worse than MAR predicts)."
# rubin() takes the estimates and SEs from m completed data sets and returns the pooled
# estimate and SE by Rubin's rules (average estimate, and total variance = average
# within-imputation variance + (1 + 1/m) x between-imputation variance)
rubin <- function(est, se) {
  m <- length(est)
  c(est = mean(est), se = sqrt(mean(se^2) + (1 + 1 / m) * var(est)))
}
set.seed(314)
dm <- sim_trial(n = 1000, mech = "MNAR")
dd <- data.frame(trt = dm$trt, y0 = dm$Yobs[, 1], y1 = dm$Yobs[, 2], y2 = dm$Yobs[, 3], y3 = dm$Yobs[, 4])
miss3 <- is.na(dd$y3)                                        # patients missing at visit 3
imp_d <- mice(dd, m = 20, method = "norm", printFlag = FALSE)
# delta_fit() takes a shift delta, adds it to the imputed visit-3 values in each of the 20
# completed data sets (mice::complete() returns completed data set i), fits the analysis
# model to each and pools them with rubin()
delta_fit <- function(delta) {
  fits <- map(1:imp_d$m, \(i) {
    d <- mice::complete(imp_d, i)
    d$y3[miss3] <- d$y3[miss3] + delta
    coefse(lm(y3 ~ trt + y0, data = d))
  })
  rubin(map_dbl(fits, "est"), map_dbl(fits, "se"))
}
deltas <- 0:6
delta_res <- map_dfr(deltas, \(dl) as.list(delta_fit(dl))) |> mutate(delta = deltas)
# check: with delta = 0, rubin() should agree with mice::pool()
pool0 <- summary(pool(with(imp_d, lm(y3 ~ trt + y0))))
# the correct delta, known only in a simulation: true visit-3 score minus the MAR imputation,
# averaged over the 20 imputations and over the missing patients in each arm
imp_y3   <- sapply(1:imp_d$m, \(i) mice::complete(imp_d, i)$y3[miss3])
gap      <- dm$Y[miss3, 4] - rowMeans(imp_y3)
true_gap <- tapply(gap, dm$trt[miss3], mean)                 # element "0" = placebo, "1" = active
bench    <- coefse(lm(dm$Y[, 4] ~ dm$trt + dd$y0), "dm$trt") # benchmark before dropout
# print(pool0)   # mice's own pooling, used below to check rubin() at delta = 0
delta_res |>
  mutate(`δ added to imputed scores` = sprintf("%d", delta),
         `Treatment effect (95% CI)` = sprintf("%.2f (%.2f to %.2f)", est, est - 1.96 * se, est + 1.96 * se)) |>
  select(`δ added to imputed scores`, `Treatment effect (95% CI)`) |>
  add_row(`δ added to imputed scores` = "No missing data (benchmark)",
          `Treatment effect (95% CI)` = sprintf("%.2f (%.2f to %.2f)", bench["est"],
                                                bench["est"] - 1.96 * bench["se"], bench["est"] + 1.96 * bench["se"])) |>
  kable(align = "lc")


## -----------------------------------------------------------------------------
#| label: worst-best
# rr() takes events and totals in each arm and returns the risk ratio with its 95% CI as text.
# metafor::escalc() computes the log RR (yi) and its variance (vi), and the CI is
# formed on the log scale and back-transformed.
rr <- function(et, nt, ec, nc) {
  e <- escalc("RR", ai = et, n1i = nt, ci = ec, n2i = nc)
  x <- exp(e$yi + c(0, -1.96, 1.96) * sqrt(e$vi))
  sprintf("%.2f (%.2f to %.2f)", x[1], x[2], x[3])
}
tibble::tibble(
  Scenario = c("Truth, everyone counted", "Complete case", "Missing = no event",
               "Worst case for treatment", "Best case for treatment"),
  `Events / denominator, treatment` = c("16/63", "12/55", "12/63", "20/63", "12/63"),
  `Events / denominator, control`   = c("24/60", "22/55", "22/60", "22/60", "27/60"),
  `RR (95% CI)` = c(rr(12 + 4, 63, 22 + 2, 60), rr(12, 55, 22, 55), rr(12, 63, 22, 60),
                    rr(12 + 8, 63, 22, 60), rr(12, 63, 22 + 5, 60))) |>
  kable(align = "lccc", caption = "One trial of an adverse event (RR < 1 favours treatment) analysed under different assumptions about the 8 treatment and 5 control dropouts.")


## -----------------------------------------------------------------------------
#| label: p-backcalc
md <- 5.0; p <- 0.03; n1 <- n2 <- 40                    # "MD 5.0 points, p = 0.03, 40 per arm"
t_val <- qt(1 - p / 2, df = n1 + n2 - 2)
se_md <- md / t_val
p_range <- c(0.025, p, 0.035)                           # what "0.03" could be after rounding
t_rng   <- qt(1 - p_range / 2, df = n1 + n2 - 2)
tibble::tibble(`Assumed exact P` = p_range, `t (78 df)` = t_rng,
               `SE of MD` = md / t_rng, `SD in each arm` = md / t_rng / sqrt(1 / n1 + 1 / n2)) |>
  kable(digits = c(3, 2, 2, 2), align = "cccc",
        caption = "SD recovered from a mean difference of 5.0 points with P = 0.03 and 40 patients per arm, and its sensitivity to rounding of the P value.")


## -----------------------------------------------------------------------------
#| label: tbl-r-sensitivity
#| tbl-cap: "Change-score SMD for one trial, by the assumed baseline–final correlation r. The numerator (difference in mean change, 8.4 points) is the same in every row."
# sd_change() takes the baseline SD, the final SD and the correlation r between them,
# and returns the SD of the change score (the formula above)
sd_change <- \(sb, sf, r) sqrt(sb^2 + sf^2 - 2 * r * sb * sf)
diff_change <- (28.9 - 17.9) - (28.4 - 25.8)                # difference in mean improvement, 8.4
# final values for comparison, no r needed (nortriptyline minus fluoxetine, so positive = fluoxetine better)
sd_final  <- sqrt((8.1^2 + 8.6^2) / 2)                      # pooled final-value SD
smd_final <- (25.8 - 17.9) / sd_final
# r at which the pooled change-score SD equals the pooled final-value SD (stats::uniroot finds the zero)
r_equal <- uniroot(\(r) sqrt((sd_change(8.4, 8.1, r)^2 + sd_change(8.7, 8.6, r)^2) / 2) - sd_final,
                   c(0, 1))$root
# print(c(sd_final, smd_final, r_equal))   # final-value SD and SMD, and the crossover r, quoted below
tibble::tibble(r = c(0, 0.25, 0.5, 0.75, 0.9, 0.97)) |>
  mutate(`SD change, fluoxetine` = sd_change(8.4, 8.1, r),
         `SD change, nortriptyline` = sd_change(8.7, 8.6, r),
         `Pooled SD` = sqrt((`SD change, fluoxetine`^2 + `SD change, nortriptyline`^2) / 2),
         `Change-score SMD` = diff_change / `Pooled SD`) |>
  rename(`Assumed r` = r) |>
  kable(digits = 2, align = "ccccc")


## -----------------------------------------------------------------------------
#| label: tbl-wan
#| tbl-cap: "Mean and SD estimated from quartiles (Wan et al.) for three hypothetical studies of 6-minute walk distance (m). η(n) is the divisor that converts the IQR into an SD for a sample of size n."
# eta() takes a sample size n and returns the expected IQR of n standard normal values,
# the divisor that replaces the large-sample 1.35
eta    <- \(n) 2 * qnorm((0.75 * n - 0.125) / (n + 0.25))     # expected IQR of n standard normals
# wan_s2() takes Q1, median, Q3 and n, and returns the estimated mean and SD
wan_s2 <- \(q1, m, q3, n) c(mean = (q1 + m + q3) / 3, sd = (q3 - q1) / eta(n))
tibble::tribble(~study, ~n, ~q1, ~med, ~q3,
                "Study 1", 45, 285, 320, 360,
                "Study 2", 112, 260, 298, 345,
                "Study 3", 28, 300, 335, 375) |>
  # purrr::pmap() applies wan_s2() row by row, and map_dbl() extracts one element of each result
  mutate(`η(n)` = eta(n), est = pmap(list(q1, med, q3, n), wan_s2),
         `Estimated mean` = map_dbl(est, "mean"), `Estimated SD` = map_dbl(est, "sd"),
         `Bowley skewness` = (q1 + q3 - 2 * med) / (q3 - q1)) |>   # 0 = symmetric, see text below
  select(-est) |>
  rename(Study = study, Q1 = q1, Median = med, Q3 = q3) |>
  kable(digits = c(0, 0, 0, 0, 0, 2, 1, 1, 2))


## -----------------------------------------------------------------------------
#| label: metamedian
#| eval: !expr requireNamespace("metamedian", quietly = TRUE)
library(metamedian)     # dat.age: 51 COVID-19 studies, age of non-survivors vs survivors
set.seed(629)           # quantile estimation uses a bootstrap for its SEs
# metamedian::metamean() converts medians and quartiles to means and SDs by the chosen
# method, then pools the mean differences with metafor::rma()
fits <- list(                                               # rma() drops the 29 studies with NA means
  `Means only (22 studies)` = rma(measure = "MD", data = dat.age, m1i = mean.g1, sd1i = sd.g1, n1i = n.g1,
                                  m2i = mean.g2, sd2i = sd.g2, n2i = n.g2),
  `Hozo / Wan / Bland`  = metamean(dat.age, mean_method = "hozo/wan/bland"),
  `Luo mean, Wan SD`    = metamean(dat.age, mean_method = "luo", sd_method = "wan"),
  `Quantile estimation` = metamean(dat.age, mean_method = "qe", nboot = 100))
imap_dfr(fits, \(f, nm) tibble::tibble(Method = nm, `Studies pooled` = f$k,
  `Age difference, years (95% CI)` = sprintf("%.1f (%.1f to %.1f)", f$b, f$ci.lb, f$ci.ub))) |>
  kable(align = "lcc", caption = "Difference in mean age (non-survivors minus survivors) in COVID-19 studies, pooled with and without the studies that reported medians.")


## -----------------------------------------------------------------------------
#| label: haloperidol-data
haloperidol <- tibble::tribble(   # improved, not improved, missing; haloperidol (H) and placebo (P)
  ~study, ~rH, ~fH, ~mH, ~rP, ~fP, ~mP,
  "Arvanitis 1997", 25, 25, 2, 18, 33, 0,   "Beasley 1996", 29, 18, 22, 20, 14, 34,
  "Bechelli 1983", 12, 17, 1,  2, 28, 1,    "Borison 1992",  3,  9,  0,  0, 12,  0,
  "Chouinard 1993", 10, 11, 0, 3, 19, 0,    "Durost 1964",  11,  8,  0,  1, 14,  0,
  "Garry 1962",  7, 18, 1,  4, 21, 1,       "Howard 1974",   8,  9,  0,  3, 10,  0,
  "Marder 1994", 19, 45, 2, 14, 50, 2,      "Nishikawa 1982", 1, 9,  0,  0, 10,  0,
  "Nishikawa 1984", 11, 23, 3, 0, 13, 0,    "Reschke 1974", 20,  9,  0,  2,  9,  0,
  "Selman 1976", 17,  1, 11, 7,  4, 18,     "Serafetinides 1972", 4, 10, 0, 0, 13, 1,
  "Simpson 1967",  2, 14, 0, 0,  7, 1,      "Spencer 1992", 11,  1,  0,  1, 11,  0,
  "Vichaiya 1971", 9, 20, 1, 0, 29, 1)
aca <- rma(measure = "RR", ai = rH, bi = fH, ci = rP, di = fP, data = haloperidol,
           method = "EE", add = 0.5, to = "only0")          # complete case, common effect ("EE" = equal effects)
# fmt_rr() takes a fitted rma model and returns its pooled RR with 95% CI as text
fmt_rr <- \(f) sprintf("%.2f (%.2f to %.2f)", exp(f$b[1]), exp(f$ci.lb), exp(f$ci.ub))
haloperidol |>
  mutate(Haloperidol = sprintf("%d/%d (%d)", rH, rH + fH, mH),
         Placebo = sprintf("%d/%d (%d)", rP, rP + fP, mP),
         `Complete-case weight` = sprintf("%.0f%%", weights(aca))) |>
  select(Study = study, Haloperidol, Placebo, `Complete-case weight`) |>
  kable(align = "lccc", caption = "Haloperidol vs placebo. Each cell gives improved / analysed (missing), and the last column each trial's weight in the complete-case meta-analysis.")


## -----------------------------------------------------------------------------
#| label: imor-functions
# adj_arm() adjusts one arm (or a vector of arms) following Higgins, White & Wood (2008).
# It takes the numbers improved (r), not improved (f) and missing (m), the IMOR, the SD of
# log IMOR (sd_log, 0 if the IMOR is treated as known) and a continuity correction (cc).
# It returns the adjusted risk among everyone randomised (ps) and its variance (v).
adj_arm <- function(r, f, m, imor, sd_log = 0, cc = 0) {
  N  <- r + f + m; pi <- m / N                               # randomised; proportion missing
  n  <- r + f + 2 * cc; p <- (r + cc) / n                    # analysed; observed risk
  pm <- imor * p / (imor * p + 1 - p)                        # risk among the missing
  ps <- (1 - pi) * p + pi * pm                               # risk among everyone randomised
  # Delta method: var(ps) = sum over inputs of (derivative of ps wrt input)^2 x var(input)
  dp <- (1 - pi) + pi * imor / (imor * p + 1 - p)^2          # d ps / d p (pm also depends on p)
  v  <- dp^2 * p * (1 - p) / n +                             # 1. sampling error in p, var(p) = p(1-p)/n
        (pm - p)^2 * pi * (1 - pi) / N +                     # 2. sampling error in pi, d ps / d pi = pm - p
        (pi * pm * (1 - pm))^2 * sd_log^2                    # 3. uncertainty in log IMOR, d ps / d log IMOR
                                                             #    = pi x d pm / d log IMOR = pi pm (1 - pm)
  tibble::tibble(ps, v)
}
# imor_ma() takes the haloperidol-style data, an IMOR for each arm and sd_log, adjusts
# both arms of every trial with adj_arm(), and returns the common-effect rma() fit of
# the adjusted log RRs. It is the whole IMOR sensitivity analysis in one call.
imor_ma <- function(d, imorH, imorP = imorH, sd_log = 0) {
  cc <- ifelse(with(d, rH * fH * rP * fP) == 0, 0.5, 0)       # 0.5 only for trials with a zero cell
  h  <- with(d, adj_arm(rH, fH, mH, imorH, sd_log, cc))
  pl <- with(d, adj_arm(rP, fP, mP, imorP, sd_log, cc))
  # var(log ps) is about var(ps) / ps^2 by the delta method (@sec-effects-binary-compute),
  # and the variance of a log RR is the sum of the two arms' log-risk variances
  rma(yi = log(h$ps / pl$ps), vi = h$v / h$ps^2 + pl$v / pl$ps^2, method = "EE")
}
scen <- list(`Complete case (IMOR = 1)` = imor_ma(haloperidol, 1),
             `Missing did worse (IMOR = 0.5)` = imor_ma(haloperidol, 0.5),
             `All missing failed (IMOR = 0)` = imor_ma(haloperidol, 0),
             `Missing did better (IMOR = 2)` = imor_ma(haloperidol, 2),
             `Worst case for haloperidol` = imor_ma(haloperidol, 0, 1e6),
             `Best case for haloperidol` = imor_ma(haloperidol, 1e6, 0))
imap_dfr(scen, \(f, nm) tibble::tibble(Assumption = nm, `RR (95% CI)` = fmt_rr(f),
                                       `Weight of Beasley 1996` = sprintf("%.0f%%", weights(f)[2]),
                                       `Weight of Selman 1976` = sprintf("%.0f%%", weights(f)[13]))) |>
  kable(align = "lccc", caption = "IMOR-adjusted meta-analyses of haloperidol vs placebo (RR > 1 favours haloperidol). The same IMOR is used in both arms except in the worst and best cases.")


## -----------------------------------------------------------------------------
#| label: metamiss
#| eval: !expr requireNamespace("metasens", quietly = TRUE)
# meta::metabin() fits the complete-case meta-analysis of risk ratios (inverse-variance, common effect)
mb <- meta::metabin(rH, rH + fH, rP, rP + fP, data = haloperidol, studlab = study,
                    sm = "RR", method = "Inverse", common = TRUE, random = FALSE)
# metasens::metamiss() re-analyses it with an IMOR for the experimental (e) and control (c) arms
mm <- metasens::metamiss(mb, miss.e = mH, miss.c = mP, IMOR.e = 0.5, IMOR.c = 0.5)
tibble::tibble(
  Method = c("imor_ma() in this chapter", "metasens::metamiss()"),
  `Pooled RR (95% CI), IMOR = 0.5 in both arms` = c(
    fmt_rr(scen[["Missing did worse (IMOR = 0.5)"]]),
    sprintf("%.2f (%.2f to %.2f)", exp(mm$TE.common), exp(mm$lower.common), exp(mm$upper.common)))) |>
  kable(align = "lc", caption = "Haloperidol vs placebo with an IMOR of 0.5 in both arms, computed by hand and with metasens.")


## -----------------------------------------------------------------------------
#| label: fig-tipping
#| fig-cap: "Pooled RR over IMORs from 0.05 to 20 in each arm. Above and to the left of the dashed curve (top-left corner) the 95% CI includes 1. The diamond marks complete-case analysis."
#| fig-width: 6.5
#| fig-height: 5.5
imor_brk <- c(0.05, 0.1, 0.25, 0.5, 1, 2, 4, 10, 20)
# expand.grid() makes every combination of the two log IMORs, and purrr::map2() runs
# imor_ma() for each pair
grid_df <- expand.grid(dH = seq(-3, 3, by = 0.2), dP = seq(-3, 3, by = 0.2)) |>
  mutate(fit = map2(dH, dP, \(a, b) imor_ma(haloperidol, exp(a), exp(b))),
         RR = map_dbl(fit, \(f) exp(f$b[1])), lo = map_dbl(fit, \(f) exp(f$ci.lb))) |>
  select(-fit)
tip <- grid_df |> filter(lo < 1)                             # grid points where significance is lost
# two corners of the tipping region, for the text. tip_a is the least extreme placebo IMOR
# in the region with the largest haloperidol IMOR that tips at that value, and tip_b the reverse
tip_a <- tip |> filter(dP == min(dP)) |> slice_max(dH, n = 1)
tip_b <- tip |> filter(dH == max(dH)) |> slice_min(dP, n = 1)
ggplot(grid_df, aes(dH, dP)) +
  geom_raster(aes(fill = RR)) +
  geom_contour(aes(z = lo), breaks = 1, colour = "white", linewidth = 1.2, linetype = "dashed") +
  annotate("point", x = 0, y = 0, shape = 18, size = 5, colour = "white") +
  scale_fill_viridis_c(name = "Pooled RR", trans = "log", breaks = c(1, 1.25, 1.5, 2)) +
  scale_x_continuous(breaks = log(imor_brk), labels = imor_brk) +
  scale_y_continuous(breaks = log(imor_brk), labels = imor_brk) +
  labs(x = "IMOR, haloperidol arm (log scale)", y = "IMOR, placebo arm (log scale)") +
  coord_fixed()


## -----------------------------------------------------------------------------
#| label: tbl-imor-uncertain
#| tbl-cap: "Haloperidol vs placebo with an uncertain IMOR (log IMOR ~ N(−0.35, 0.35²) in each arm), compared with complete case and with the IMOR fixed at exp(−0.35) ≈ 0.70."
set.seed(629)
draws <- map_dbl(1:2000, \(i) {
  f <- imor_ma(haloperidol, exp(rnorm(1, -0.35, 0.35)), exp(rnorm(1, -0.35, 0.35)))
  rnorm(1, f$b[1], f$se)
})
an <- imor_ma(haloperidol, exp(-0.35), sd_log = 0.35)
fixed07 <- imor_ma(haloperidol, exp(-0.35))                  # same centre, no uncertainty
tibble::tibble(Analysis = c("Complete case", "IMOR fixed at 0.70", "Uncertain IMOR, analytic", "Uncertain IMOR, simulation"),
               `Pooled RR (95% CI or 95% simulation interval)` = c(fmt_rr(aca), fmt_rr(fixed07), fmt_rr(an),
                 sprintf("%.2f (%.2f to %.2f)", exp(median(draws)), exp(quantile(draws, 0.025)),
                         exp(quantile(draws, 0.975)))),
               `Weight of Beasley 1996` = c(sprintf("%.0f%%", c(weights(aca)[2], weights(fixed07)[2], weights(an)[2])),
                                            "not applicable")) |>
  kable(align = "lcc")


## -----------------------------------------------------------------------------
#| label: tbl-grade17
#| tbl-cap: "GRADE guidance 17 plausible worst case (event risk among treatment dropouts = 2 × that of treatment completers) applied to the adverse-event trial of the worst- and best-case table (RR < 1 favours treatment)."
p_t <- 12 / 55; p_c <- 22 / 55                              # observed risks among completers
p_t_miss <- 2 * p_t                                         # GRADE 17 factor of 2, treatment dropouts
ev_t <- 12 + 8 * p_t_miss                                   # expected events, treatment (63 randomised)
ev_c <- 22 + 5 * p_c                                        # expected events, control (60 randomised)
# the same assumption written as an IMOR: odds among the missing / odds among the observed
imor_equiv <- (p_t_miss / (1 - p_t_miss)) / (p_t / (1 - p_t))
# print(c(p_t_miss, ev_t, ev_c, imor_equiv))   # risks, expected events and equivalent IMOR, quoted below
tibble::tibble(
  Analysis = c("Complete case", "GRADE 17, factor 2 in the treatment arm"),
  `Events / denominator, treatment` = c("12/55", sprintf("%.1f/63", ev_t)),
  `Events / denominator, control`   = c("22/55", sprintf("%.1f/60", ev_c)),
  `RR (95% CI)` = c(rr(12, 55, 22, 55), rr(ev_t, 63, ev_c, 60))) |>
  kable(align = "lccc")

