# R code for chapter: 16-ipd-meta-analysis.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch16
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
  library(survival)
  library(lme4)
})


## -----------------------------------------------------------------------------
#| label: fig-ad-vs-ipd
#| fig-cap: "Six simulated trials in which the benefit grows with age (green dashed line, 4 units at age 65 plus 0.4 units per year). Left, aggregate data with one point per trial at its mean age and a meta-regression line with its 95% CI. Right, IPD from the same patients with the age interaction estimated within trials and its 95% CI, and red points showing benefit estimated within age bands. Panel titles give each slope with its 95% CI. In the left panel the band soon becomes wider than the plotting window outside the narrow range of the trial means."
#| fig-width: 10
#| fig-height: 4.3
#| out-width: "100%"
set.seed(42)
trials <- tibble::tibble(study = paste("Trial", 1:6), n = c(150, 220, 120, 300, 180, 160),
                         mean_age = c(63, 66, 64, 68, 65, 67), base = c(50, 55, 48, 62, 45, 52))
# true_benefit(): takes age (years) and returns the true treatment benefit at that age.
# It defines the truth that both analyses try to recover, and is drawn as the green line.
true_benefit <- \(age) 4 + 0.4 * (age - 65)
ipd_age <- trials |>
  rowwise() |>                                             # dplyr: work trial by trial
  # reframe() (dplyr) returns many rows per trial, here one per simulated patient
  reframe(study = study, age = rnorm(n, mean_age, 10), trt = rbinom(n, 1, 0.5),
          y = base - 0.2 * (age - 65) - trt * true_benefit(age) + rnorm(n, 0, 12)) |>
  mutate(.by = study, age_c = age - mean(age))
ad <- ipd_age |>                                           # one benefit per trial
  summarise(.by = study, mean_age = mean(age),
            yi = mean(y[trt == 0]) - mean(y[trt == 1]),
            vi = var(y[trt == 1]) / sum(trt == 1) + var(y[trt == 0]) / sum(trt == 0))
mr <- rma(yi, vi, mods = ~ I(mean_age - 65), data = ad)    # metafor: meta-regression on mean age
# print(mr)       # meta-regression output, slope shown in the left panel title
grid <- tibble::tibble(age = 40:90)
ad_line <- as.data.frame(predict(mr, newmods = grid$age - 65)) |> bind_cols(grid)
# IPD: trial-specific intercepts and age slopes; interaction from within-trial (centred) age
fit_age <- lm(y ~ study + study:age_c + trt + trt:age_c, data = ipd_age)
# print(summary(fit_age))   # full IPD model, interaction shown in the right panel title
ctr <- mean(trials$mean_age)                               # trt effect applies at each trial's mean age, about 65.5
b <- -coef(fit_age)[c("trt", "age_c:trt")]                 # benefit = minus the effect on y
V <- vcov(fit_age)[c("trt", "age_c:trt"), c("trt", "age_c:trt")]   # signs cancel in the variances
# predicted benefit b_trt + b_int * (age - ctr) and its SE from the three named variance terms
ipd_line <- grid |> mutate(dx = age - ctr, pred = b[1] + b[2] * dx,
                           se = sqrt(V[1, 1] + dx^2 * V[2, 2] + 2 * dx * V[1, 2]),
                           ci.lb = pred - 1.96 * se, ci.ub = pred + 1.96 * se)
# Treatment effect within age bands, adjusted for trial, plotted at the median age of each band
bands <- ipd_age |>
  mutate(band = cut(age, c(-Inf, 50, 60, 70, 80, Inf))) |>
  group_by(band) |>
  # group_modify() (dplyr) applies a function to each group's data frame and stacks the results
  group_modify(\(d, k) { m <- lm(y ~ study + trt, data = d)
    tibble::tibble(age = median(d$age), est = -coef(m)[["trt"]], se = sqrt(vcov(m)["trt", "trt"])) }) |>
  ungroup()
slope_ad  <- coef(summary(mr))[2, ]
# flip the sign to get benefit; the CI limits swap places when the sign flips, hence rev()
slope_ipd <- c(b[2], -rev(confint(fit_age)["age_c:trt", ]))
# panel(): takes a fitted line with its CI (columns age, pred, ci.lb, ci.ub), a data frame of
# points (columns est, se and the x variable named in x) and a title, and returns one ggplot panel.
# It is needed so that the aggregate-data and IPD panels are drawn identically and can be compared.
panel <- function(line, pts, x, title) {
  ggplot() +
    geom_ribbon(data = line, aes(age, ymin = ci.lb, ymax = ci.ub), fill = "#041E42", alpha = 0.15) +
    geom_line(data = line, aes(age, pred), colour = "#041E42", linewidth = 1) +
    geom_function(fun = true_benefit, colour = "#2E7D32", linetype = "dashed", linewidth = 1) +
    geom_pointrange(data = pts, aes(.data[[x]], est, ymin = est - 1.96 * se, ymax = est + 1.96 * se),
                    colour = "#B22222", size = 0.3) +
    coord_cartesian(xlim = c(40, 90), ylim = c(-12, 16)) +
    labs(x = "Age (years)", y = "Benefit (control − treated)", title = title)
}
patchwork::wrap_plots(                                     # patchwork: place ggplots side by side
  panel(ad_line, mutate(ad, est = yi, se = sqrt(vi)), "mean_age",
        sprintf("Aggregate data, slope %.2f (%.2f to %.2f)", slope_ad["estimate"], slope_ad["ci.lb"], slope_ad["ci.ub"])),
  panel(ipd_line, bands, "age",
        sprintf("IPD, slope %.2f (%.2f to %.2f)", slope_ipd[1], slope_ipd[2], slope_ipd[3])))


## -----------------------------------------------------------------------------
#| label: ipd-age-twostage
# Stage 1: one interaction estimate (change in benefit per year of age) per trial
int_by_trial <- ipd_age |>
  group_by(study) |>
  group_modify(\(d, k) { m <- lm(y ~ trt * age_c, data = d)
    tibble::tibble(yi = -coef(m)[["trt:age_c"]], vi = vcov(m)["trt:age_c", "trt:age_c"]) }) |>
  ungroup()
# print(int_by_trial)   # six per-trial interactions and their variances, the input to stage 2
int_two <- rma(yi, vi, data = int_by_trial)                 # Stage 2: random-effects pooling
tibble::tibble(Analysis = c("One-stage (lm, centred age)", "Two-stage (per-trial lm, then rma)"),
               `Interaction, benefit per year of age (95% CI)` =
                 c(sprintf("%.2f (%.2f to %.2f)", slope_ipd[1], slope_ipd[2], slope_ipd[3]),
                   sprintf("%.2f (%.2f to %.2f)", int_two$b[1], int_two$ci.lb, int_two$ci.ub))) |>
  kable(align = "lc", caption = "Six simulated trials, treatment-by-age interaction estimated within trials in one step and in two steps (true value 0.4).")


## -----------------------------------------------------------------------------
#| label: one-two-stage
# sim_study(): takes a sample size n, a true log odds ratio for exposure, a study name and a shift
# in baseline log odds, and returns a data frame with one row per person (study, mi, nsaid, age
# centred at 68, chd). It is needed to create patient-level data for four studies with known truth.
sim_study <- function(n, log_or, id, shift = 0) {
  age   <- rnorm(n, 68, 10)
  chd   <- rbinom(n, 1, plogis(-2 + 0.04 * age))
  nsaid <- rbinom(n, 1, 0.30)
  mi    <- rbinom(n, 1, plogis(-3 + log_or * nsaid + 0.04 * age + 0.5 * chd + shift))
  data.frame(study = id, mi, nsaid, age = age - 68, chd)
}
set.seed(42)
studies <- bind_rows(sim_study(6000, log(1.48), "RAMQ", 0.10),
                     sim_study(4500, log(1.55), "Finland", -0.10),
                     sim_study(450, log(1.40), "GPRD", 0),
                     sim_study(580, log(1.52), "Saskatchewan", 0.05))
# Two-stage: the same logistic model in each study, then a random-effects meta-analysis
stage1 <- studies |>
  group_by(study) |>
  group_modify(\(d, k) { m <- glm(mi ~ nsaid + age + chd, family = binomial, data = d)
    tibble::tibble(yi = coef(m)[["nsaid"]], vi = vcov(m)["nsaid", "nsaid"]) }) |>
  ungroup()
# Show stage 1, the input to the second stage
stage1 |>
  transmute(Study = study, `Log OR` = yi, SE = sqrt(vi), `OR (95% CI)` =
              sprintf("%.2f (%.2f to %.2f)", exp(yi), exp(yi - 1.96 * sqrt(vi)), exp(yi + 1.96 * sqrt(vi)))) |>
  kable(digits = 2, align = "lccc", caption = "Stage 1. Adjusted odds ratio of myocardial infarction for NSAID use in each simulated study.")
two <- rma(yi, vi, data = stage1, method = "REML")
# One-stage: one model; study-specific intercepts and covariate effects, random exposure effect
one <- glmer(mi ~ 0 + study + study:age + study:chd + nsaid + (0 + nsaid | study),
             family = binomial, data = studies, control = glmerControl(optimizer = "bobyqa"))  # a robust optimiser
# print(summary(one))   # full one-stage model, pooled log OR and tau shown in the table below
b1 <- fixef(one)[["nsaid"]]; se1 <- sqrt(vcov(one)["nsaid", "nsaid"])   # lme4: fixed effect and its SE
tibble::tibble(Analysis = c("Two-stage (REML)", "One-stage (glmer)"),
               `Pooled OR (95% CI)` = c(sprintf("%.2f (%.2f to %.2f)", exp(two$b[1]), exp(two$ci.lb), exp(two$ci.ub)),
                                        sprintf("%.2f (%.2f to %.2f)", exp(b1), exp(b1 - 1.96 * se1), exp(b1 + 1.96 * se1))),
               # VarCorr() (lme4) extracts the SDs of the random effects, here τ
               `τ, between-study SD (log OR)` = sprintf("%.2f", c(sqrt(two$tau2), attr(VarCorr(one)$study, "stddev")))) |>
  kable(align = "lcc", caption = "Four simulated studies, pooled odds ratio of myocardial infarction for NSAID use, two-stage and one-stage IPD analyses.")


## -----------------------------------------------------------------------------
#| label: tbl-nsaid
#| tbl-cap: "Selected results of the NSAID IPD meta-analysis. Pooled adjusted odds ratios of acute myocardial infarction versus non-use, with 95% credible intervals and posterior probabilities, for the five categories of current use. Low dose (≤) is at or below the drug's threshold and high dose (>) is above it [@bally2017nsaid]."
# or, lo, hi = posterior median OR and 95% CrI; p1, p15 = posterior P(OR > 1) and P(OR > 1.5), in %
# Values from Tables 2 and 3 of the paper. The ibuprofen low-dose 8-30 day row is flagged there as sparse data.
nsaid <- tibble::tribble(
  ~Drug, ~Category, ~or, ~lo, ~hi, ~p1, ~p15,
  "Celecoxib", "Any dose, 1–7 days", 1.24, 0.91, 1.82, 92.4, 12.1,
  "Celecoxib", "≤ 200 mg/day, 8–30 days", 1.23, 1.00, 1.62, 97.4, 6.3,
  "Celecoxib", "> 200 mg/day, 8–30 days", 1.23, 0.78, 1.80, 85.8, 12.5,
  "Celecoxib", "≤ 200 mg/day, > 30 days", 1.20, 1.01, 1.47, 97.9, 1.8,
  "Celecoxib", "> 200 mg/day, > 30 days", 1.25, 0.94, 1.66, 95.0, 8.0,
  "Diclofenac", "Any dose, 1–7 days", 1.50, 1.06, 2.04, 98.6, 50.1,
  "Diclofenac", "≤ 100 mg/day, 8–30 days", 1.19, 0.94, 1.48, 93.3, 2.0,
  "Diclofenac", "> 100 mg/day, 8–30 days", 1.22, 0.92, 1.62, 92.7, 7.0,
  "Diclofenac", "≤ 100 mg/day, > 30 days", 1.42, 1.18, 1.68, 99.9, 25.3,
  "Diclofenac", "> 100 mg/day, > 30 days", 1.48, 1.08, 1.95, 98.8, 45.6,
  "Ibuprofen", "Any dose, 1–7 days", 1.48, 1.00, 2.26, 97.3, 47.1,
  "Ibuprofen", "≤ 1200 mg/day, 8–30 days", 1.04, 0.72, 1.35, 59.3, 0.6,
  "Ibuprofen", "> 1200 mg/day, 8–30 days", 1.75, 1.00, 2.93, 97.5, 70.8,
  "Ibuprofen", "≤ 1200 mg/day, > 30 days", 1.32, 1.02, 1.74, 98.0, 14.5,
  "Ibuprofen", "> 1200 mg/day, > 30 days", 1.47, 1.04, 2.04, 98.3, 45.3,
  "Naproxen", "Any dose, 1–7 days", 1.53, 1.07, 2.33, 98.8, 54.9,
  "Naproxen", "≤ 750 mg/day, 8–30 days", 1.23, 0.90, 1.61, 92.1, 7.3,
  "Naproxen", "> 750 mg/day, 8–30 days", 1.76, 1.14, 2.65, 99.2, 77.2,
  "Naproxen", "≤ 750 mg/day, > 30 days", 1.21, 0.95, 1.52, 94.9, 3.0,
  "Naproxen", "> 750 mg/day, > 30 days", 1.21, 0.91, 1.57, 91.6, 5.0,
  "Rofecoxib", "Any dose, 1–7 days", 1.58, 1.07, 2.17, 98.8, 63.6,
  "Rofecoxib", "≤ 25 mg/day, 8–30 days", 1.27, 0.83, 1.69, 88.6, 14.0,
  "Rofecoxib", "> 25 mg/day, 8–30 days", 2.65, 1.46, 4.67, 99.8, 96.9,
  "Rofecoxib", "≤ 25 mg/day, > 30 days", 1.35, 1.17, 1.62, 99.9, 9.0,
  "Rofecoxib", "> 25 mg/day, > 30 days", 1.56, 1.09, 2.18, 99.0, 59.3)
nsaid |>
  transmute(Drug, Category, `OR (95% CrI)` = sprintf("%.2f (%.2f to %.2f)", or, lo, hi),
            `P(OR > 1)` = sprintf("%.1f%%", p1), `P(OR > 1.5)` = sprintf("%.1f%%", p15)) |>
  kable(align = "llccc")


## -----------------------------------------------------------------------------
#| label: nsaid-approx-check
nsaid_approx <- nsaid |>
  filter(Category == "Any dose, 1–7 days") |>
  mutate(m = log(or), s = (log(hi) - log(lo)) / (2 * 1.96))      # normal approximation, log scale
nsaid_approx |>
  transmute(Drug,
            `P(OR > 1), published` = sprintf("%.1f%%", p1),
            `P(OR > 1), approximation` = sprintf("%.1f%%", 100 * pnorm(log(1), m, s, lower.tail = FALSE)),
            `P(OR > 1.5), published` = sprintf("%.1f%%", p15),
            `P(OR > 1.5), approximation` = sprintf("%.1f%%", 100 * pnorm(log(1.5), m, s, lower.tail = FALSE))) |>
  kable(align = "lcccc",
        caption = "Any dose for 1 to 7 days. Published posterior probabilities and their normal approximation from the 95% CrI.")


## -----------------------------------------------------------------------------
#| label: fig-nsaid-prob
#| fig-cap: "Approximate posterior probability that the odds ratio for 1 to 7 days of use at any dose exceeds each threshold (normal approximation on the log scale, from the published 95% credible intervals)."
#| fig-width: 7.5
#| fig-height: 4.2
nsaid_approx |>
  crossing(threshold = seq(0.8, 2.5, by = 0.01)) |>
  mutate(prob = 100 * pnorm(log(threshold), m, s, lower.tail = FALSE)) |>
  ggplot(aes(threshold, prob, colour = Drug)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_x_log10(breaks = c(0.8, 1, 1.25, 1.5, 2, 2.5)) +
  labs(x = "Odds ratio threshold (log scale)", y = "P(OR > threshold), %", colour = NULL)


## -----------------------------------------------------------------------------
#| label: km-digitised
# read_digitised(): takes the path of a digitised csv file (time, cumulative incidence in %, no
# header) and returns a data frame sorted by time that starts at (0, 0) and never decreases.
# It is needed because hand digitisation produces small negative values and wiggles.
read_digitised <- function(file) {
  read.csv(file, header = FALSE, col.names = c("time", "cuminc")) |>
    bind_rows(tibble::tibble(time = 0, cuminc = 0)) |>
    arrange(time) |>
    mutate(cuminc = cummax(pmax(cuminc, 0)))                 # never negative, never decreasing
}
dig_tavr <- read_digitised("data/ch16/early_tavr_int.csv")
dig_cs   <- read_digitised("data/ch16/early_tavr_cs.csv")
head(dig_cs, 6) |>
  kable(digits = 3, col.names = c("Time (years)", "Cumulative incidence (%)"), align = "cc",
        caption = "EARLY TAVR, surveillance arm. The first six points of the cleaned digitised curve.")
# at(): takes a digitised curve d and a vector of times t, and returns the cumulative incidence (%)
# at those times by linear interpolation (approx() from base R). Used to read the curve at any time.
at <- \(d, t) approx(d$time, d$cuminc, xout = t, rule = 2, ties = max)$y
tibble::tibble(Arm = rep(c("TAVR", "Surveillance"), each = 2), Year = c(2, 5, 2, 5),
               `Printed (%)` = c(17.7, 35.1, 37.5, 51.2),
               `Digitised (%)` = c(at(dig_tavr, c(2, 5)), at(dig_cs, c(2, 5)))) |>
  kable(digits = 1, align = "lccc",
        caption = "EARLY TAVR, cumulative incidence of the primary outcome printed in the paper and read from the digitised curves.")


## -----------------------------------------------------------------------------
#| label: km-one-interval
# when(): takes a digitised curve d and cumulative incidence levels u (%), and returns the first
# time at which the curve reaches each level. It is at() run backwards, and is used to place
# event times where the digitised curve rises.
when <- \(d, u) approx(d$cuminc, d$time, xout = u, rule = 2, ties = min)$y
n0 <- 446; n1 <- 305                                           # surveillance at risk at 0 and 1 year
L  <- n0 - n1                                                  # left the risk set in year 1
ci01 <- at(dig_cs, c(0, 1)) / 100                              # cumulative incidence at 0 and 1 year
p  <- 1 - (1 - ci01[2]) / (1 - ci01[1])                        # risk in year 1, given event-free at 0
d  <- round((n0 - L / 2) * p / (1 - p / 2))                    # events, from the formula above
lev <- 100 * (ci01[1] + c(0.25, 0.5, 0.75) * (ci01[2] - ci01[1]))
tibble::tibble(
  Quantity = c("At risk at 0 years (n)", "At risk at 1 year", "Left the risk set in year 1 (L)",
               "Cumulative incidence at 1 year (%)", "Conditional risk in year 1 (p, %)",
               "Events in year 1 (d)", "Censored in year 1 (L − d)",
               "Time when 1/4 of the year-1 rise is reached (years)",
               "Time when 1/2 of the year-1 rise is reached (years)",
               "Time when 3/4 of the year-1 rise is reached (years)"),
  Value = c(n0, n1, L, sprintf("%.1f", 100 * ci01[2]), sprintf("%.1f", 100 * p), d, L - d,
            sprintf("%.2f", when(dig_cs, lev)))) |>
  kable(align = "lc", caption = "EARLY TAVR, surveillance arm, year 1 worked by hand.")


## -----------------------------------------------------------------------------
#| label: km-reconstruct
t_risk    <- 0:5
risk_tavr <- c(455, 390, 363, 285, 142, 103)                 # numbers at risk, from the figure
risk_cs   <- c(446, 305, 266, 187, 117, 46)
# reconstruct_ipd(): takes a digitised curve, the numbers at risk, the times at which they are
# given, an arm label, and spread ("curve" to place events where the curve rises, "even" to
# spread them evenly within each interval). Returns one row per patient (time in years,
# event 1/0, arm). It is needed because the published paper gives curves, not patient-level data.
reconstruct_ipd <- function(dig, at_risk, t_risk, arm, spread = "curve") {
  out <- map(seq_len(length(t_risk) - 1), \(i) {             # purrr: loop over the yearly intervals
    a <- t_risk[i]; b <- t_risk[i + 1]
    ci <- at(dig, c(a, b)) / 100
    leaving <- at_risk[i] - at_risk[i + 1]
    p <- 1 - (1 - ci[2]) / (1 - ci[1])                       # risk in (a, b], given event-free at a
    events <- min(round((at_risk[i] - leaving / 2) * p / (1 - p / 2)), leaving)
    t_event <- if (spread == "curve") {
      # random levels of cumulative incidence within the interval, read back to times
      pmin(pmax(when(dig, runif(events, 100 * ci[1], 100 * ci[2])), a), b)
    } else runif(events, a, b)                                # even spread within the interval
    tibble::tibble(time = c(t_event, runif(leaving - events, a, b)),   # censoring spread evenly
                   event = rep(c(1, 0), c(events, leaving - events)))
  })
  bind_rows(out, tibble::tibble(time = last(t_risk), event = rep(0, last(at_risk)))) |>
    mutate(arm = arm)
}
# make_ipd(): takes the spread option and returns one random reconstruction of both arms, with
# surveillance as the reference level. A function, so the reconstruction can be repeated below.
make_ipd <- \(spread = "curve") bind_rows(reconstruct_ipd(dig_tavr, risk_tavr, t_risk, "TAVR", spread),
                                          reconstruct_ipd(dig_cs, risk_cs, t_risk, "Surveillance", spread)) |>
  mutate(arm = factor(arm, levels = c("Surveillance", "TAVR")))
set.seed(2026)
ipd      <- make_ipd()                                       # events placed along the curve, used from here on
ipd_even <- make_ipd("even")                                 # events spread evenly, for comparison only
ipd |> arrange(arm, time) |> slice_head(n = 5, by = arm) |>
  kable(digits = 3, col.names = c("Time (years)", "Event (1 = yes)", "Arm"), align = "ccl",
        caption = "EARLY TAVR, the first five reconstructed patients in each arm, sorted by time.")
count(ipd, arm, event) |>
  mutate(event = if_else(event == 1, "Event", "Censored")) |>
  pivot_wider(names_from = event, values_from = n) |>       # tidyr: one row per arm
  mutate(Total = Event + Censored) |>
  kable(col.names = c("Arm", "Censored", "Events", "Total"), align = "lccc",
        caption = "EARLY TAVR, reconstructed patients by arm and outcome.")


## -----------------------------------------------------------------------------
#| label: fig-km-validate
#| fig-cap: "EARLY TAVR. Digitised published curves (points) and Kaplan-Meier curves of the reconstructed data. Solid lines place event times along the digitised curve, dashed lines spread them evenly within each year."
#| fig-width: 7
#| fig-height: 4.2
# km_curve(): takes reconstructed data and a label, and returns the Kaplan-Meier cumulative
# incidence (%) by arm as a data frame for plotting. Needed to draw both reconstructions alike.
km_curve <- function(data, method) {
  k <- survfit(Surv(time, event) ~ arm, data = data)         # survival: Kaplan-Meier curve per arm
  tibble::tibble(time = c(0, k$time[1:k$strata[1]], 0, k$time[-(1:k$strata[1])]),
                 cuminc = 100 * (1 - c(1, k$surv[1:k$strata[1]], 1, k$surv[-(1:k$strata[1])])),
                 arm = rep(c("Surveillance", "TAVR"), k$strata + 1), method = method)
}
km <- survfit(Surv(time, event) ~ arm, data = ipd)
km_df <- bind_rows(km_curve(ipd, "Along the curve"), km_curve(ipd_even, "Evenly within each year"))
bind_rows(mutate(dig_tavr, arm = "TAVR"), mutate(dig_cs, arm = "Surveillance")) |>
  ggplot(aes(time, cuminc, colour = arm)) +
  geom_point(size = 0.6, alpha = 0.35) +
  geom_step(data = km_df, aes(linetype = method), linewidth = 0.8) +
  scale_colour_manual(values = c(Surveillance = "#E69F00", TAVR = "#041E42"), name = NULL) +
  scale_linetype_manual(values = c("Along the curve" = "solid", "Evenly within each year" = "dashed"),
                        name = "Event times placed") +
  labs(x = "Years since randomisation", y = "Cumulative incidence (%)") +
  theme(legend.position = "top", legend.box = "vertical")


## -----------------------------------------------------------------------------
#| label: tbl-km-early-check
#| tbl-cap: "EARLY TAVR. Cumulative incidence (%) read from the digitised curve and from the two reconstructions, at early and late times."
t_chk <- c(0.25, 0.5, 0.75, 1, 2, 5)
# ci_at(): takes reconstructed data and times, and returns a matrix of Kaplan-Meier cumulative
# incidence (%) with one column per arm (surveillance, TAVR). 4.99 is used for 5 years because
# everyone still at risk is censored at exactly 5 years.
ci_at <- \(data, t) matrix(100 * (1 - summary(survfit(Surv(time, event) ~ arm, data = data),
                                               times = pmin(t, 4.99), extend = TRUE)$surv), ncol = 2)
ci_curve <- ci_at(ipd, t_chk); ci_even <- ci_at(ipd_even, t_chk)
tibble::tibble(`Time (years)` = t_chk,
               `Surveillance, digitised` = at(dig_cs, t_chk),
               `Surveillance, along the curve` = ci_curve[, 1],
               `Surveillance, evenly` = ci_even[, 1],
               `TAVR, digitised` = at(dig_tavr, t_chk),
               `TAVR, along the curve` = ci_curve[, 2],
               `TAVR, evenly` = ci_even[, 2]) |>
  kable(digits = c(2, 1, 1, 1, 1, 1, 1), align = "ccccccc")


## -----------------------------------------------------------------------------
#| label: tbl-km-validate
#| tbl-cap: "EARLY TAVR. Published values and the same quantities from the reconstructed data."
# hr_txt(): takes a fitted Cox model with one coefficient and returns text "HR (lower to upper)"
# with the 95% CI, back-transformed from the log scale. Used for every HR in this section.
hr_txt <- function(fit) { x <- exp(c(coef(fit), confint(fit))); sprintf("%.2f (%.2f to %.2f)", x[1], x[2], x[3]) }
cox_full <- coxph(Surv(time, event) ~ arm, data = ipd)
s <- summary(km, times = c(2, 4.99))$surv     # survival at 2 and just before 5 years, surveillance then TAVR
tibble::tibble(
  Quantity = c("Events, TAVR", "Events, surveillance", "Cumulative incidence at 2 years, TAVR / surveillance (%)",
               "Cumulative incidence at 5 years, TAVR / surveillance (%)", "Hazard ratio (95% CI)"),
  Published = c("122", "202", "17.7 / 37.5", "35.1 / 51.2", "0.50 (0.40 to 0.63)"),
  Reconstructed = c(sum(ipd$event[ipd$arm == "TAVR"]), sum(ipd$event[ipd$arm == "Surveillance"]),
                    sprintf("%.1f / %.1f", 100 * (1 - s[3]), 100 * (1 - s[1])),
                    sprintf("%.1f / %.1f", 100 * (1 - s[4]), 100 * (1 - s[2])), hr_txt(cox_full))) |>
  kable(align = "lcc")


## -----------------------------------------------------------------------------
#| label: tbl-km-landmark
#| tbl-cap: "EARLY TAVR, reconstructed data. Hazard ratios by period, and restricted mean event-free time (RMST) differences, TAVR minus surveillance, in months."
yr1 <- ipd |> mutate(event = event * (time <= 1), time = pmin(time, 1))
lmk <- ipd |> filter(time > 1) |> mutate(time = time - 1)        # event-free at 1 year; clock restarted
# rmst_diff(): takes patient-level data (time, event, arm) and a horizon in years, and returns
# text "difference (lower to upper)" for the RMST difference, TAVR minus surveillance, in months,
# with a 95% CI. Needed to give an absolute summary that does not assume proportional hazards.
rmst_diff <- function(data, horizon) {
  tab <- summary(survfit(Surv(time, event) ~ arm, data = data), rmean = horizon)$table
  d <- unname(diff(tab[, "rmean"])); se <- sqrt(sum(tab[, "se(rmean)"]^2))
  sprintf("%.1f (%.1f to %.1f)", 12 * d, 12 * (d - 1.96 * se), 12 * (d + 1.96 * se))
}
cox_yr1 <- coxph(Surv(time, event) ~ arm, yr1)
cox_lmk <- coxph(Surv(time, event) ~ arm, lmk)
tibble::tibble(Period = c("Whole follow-up (5 years)", "Year 1 only", "After year 1 (landmark, 4 years)"),
               `HR (95% CI)` = c(hr_txt(cox_full), hr_txt(cox_yr1), hr_txt(cox_lmk)),
               `RMST difference, months (95% CI)` = c(rmst_diff(ipd, 5), rmst_diff(ipd, 1), rmst_diff(lmk, 4))) |>
  kable(align = "lcc")


## -----------------------------------------------------------------------------
#| label: km-rmst-decomp
# rm_arm(): takes data and a horizon and returns each arm's RMST in months (surveillance, TAVR)
rm_arm <- \(data, h) 12 * unname(summary(survfit(Surv(time, event) ~ arm, data = data), rmean = h)$table[, "rmean"])
r5 <- rm_arm(ipd, 5); r1 <- rm_arm(ipd, 1); r4 <- rm_arm(lmk, 4)
S1 <- summary(km, times = 1)$surv                               # event-free at 1 year, surveillance then TAVR
parts <- c(`Gain within year 1` = r1[2] - r1[1],
           `Gap in event-free proportion at 1 year, carried over 4 years` = (S1[2] - S1[1]) * r4[1],
           `Gain after the landmark, among TAVR patients event-free at 1 year` = S1[2] * (r4[2] - r4[1]))
tibble::tibble(Component = c(names(parts), "Sum of the three", "5-year RMST difference, computed directly"),
               `Months` = c(parts, sum(parts), r5[2] - r5[1])) |>
  kable(digits = 1, align = "lc", caption = "EARLY TAVR, reconstructed data. The 5-year RMST difference (TAVR minus surveillance) split into three parts.")


## -----------------------------------------------------------------------------
#| label: km-repeat
hr_rep <- replicate(200, {
  d <- make_ipd()
  l <- d |> filter(time > 1) |> mutate(time = time - 1)
  c(whole = exp(coef(coxph(Surv(time, event) ~ arm, d))),
    landmark = exp(coef(coxph(Surv(time, event) ~ arm, l))))
})
hr_q <- apply(hr_rep, 1, quantile, c(0.025, 0.5, 0.975))     # columns: whole, landmark
tibble::tibble(Analysis = c("Whole follow-up", "After the 1-year landmark"),
               `Median HR` = hr_q[2, ], `2.5th percentile` = hr_q[1, ], `97.5th percentile` = hr_q[3, ]) |>
  kable(digits = 2, align = "lccc",
        caption = "EARLY TAVR, spread of the hazard ratio (TAVR vs surveillance) over 200 random reconstructions.")

