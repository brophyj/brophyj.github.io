# R code for chapter: 12-bias-bridge-bayes.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch12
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
  library(purrr)
})


## -----------------------------------------------------------------------------
#| label: avr-data
avr <- tibble::tribble(
  ~study,       ~treat,              ~n_int, ~n_cs, ~fu_yr, ~xover12, ~hr,  ~lo,  ~hi,
  "RECOVERY",   "SAVR",                  73,    72,   6.2,      9,   0.09, 0.01, 0.67,
  "AVATAR",     "SAVR",                  78,    79,   5.2,     12,   0.46, 0.23, 0.90,
  "EVOLVED",    "SAVR 75%, TAVR 25%",   113,   111,   3.5,     31,   0.79, 0.44, 1.43,
  "EARLY TAVR", "TAVR",                 455,   446,   3.8,    208,   0.50, 0.40, 0.63) |>
  mutate(yi = log(hr), sei = (log(hi) - log(lo)) / (2 * 1.96))   # log HR and SE from the 95% CI

avr |>
  transmute(Trial = study, `Early replacement` = treat, `n (early / surveillance)` = paste(n_int, "/", n_cs),
            `Median follow-up (years)` = fu_yr,
            `Surveillance patients replaced in year 1` = sprintf("%d (%.0f%%)", xover12, 100 * xover12 / n_cs),
            `Published HR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi)) |>
  kable(align = "llcccc", caption = "Four trials of early valve replacement versus surveillance in asymptomatic severe aortic stenosis.")


## -----------------------------------------------------------------------------
#| label: avr-ma
m_avr <- rma(yi, sei = sei, data = avr, slab = study, method = "REML", test = "knha")
# print(m_avr)    # full random-effects summary. The pooled HR, tau^2 and Q test are quoted after the forest plot


## -----------------------------------------------------------------------------
#| label: fig-avr-forest
#| fig-cap: "Conventional random-effects meta-analysis of the four trials (REML, Hartung-Knapp interval). Squares are sized by the trial's weight in the pooled estimate."
#| fig-width: 8
#| fig-height: 3.4
fp <- bind_rows(
  avr |> transmute(study, hr, lo, hi, w = weights(m_avr)),       # weights() from metafor, in %
  tibble::tibble(study = "Pooled (random effects)", hr = exp(m_avr$b[1]),
                 lo = exp(m_avr$ci.lb), hi = exp(m_avr$ci.ub), w = NA)) |>
  mutate(study = factor(study, levels = rev(study)),
         label = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi),
         wlab  = ifelse(is.na(w), "", sprintf("%.0f%%", w)))
ggplot(fp, aes(hr, study)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi)) +
  geom_point(data = filter(fp, !is.na(w)), aes(size = w), shape = 15, colour = "#041E42") +
  geom_point(data = filter(fp, is.na(w)), shape = 18, size = 7, colour = "#B22222") +
  scale_x_log10(breaks = c(0.01, 0.1, 0.5, 1, 2), labels = c("0.01", "0.1", "0.5", "1", "2")) +
  geom_text(aes(x = 4, label = label), hjust = 0, size = 3.6) +                # text columns at the right
  geom_text(aes(x = 400, label = wlab), hjust = 0, size = 3.6) +
  annotate("text", x = c(4, 400), y = 5.5, label = c("HR (95% CI)", "Weight"), hjust = 0, fontface = "bold", size = 3.6) +
  coord_cartesian(xlim = c(0.008, 1500), ylim = c(1, 5.5)) +
  scale_size_area(max_size = 6, guide = "none") +
  labs(x = "Hazard ratio, early replacement vs surveillance (log scale)", y = NULL) +
  theme(panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: avr-crossover
xo   <- escalc(measure = "PLO", xi = xover12, ni = n_cs, data = avr, slab = study)  # logit of a proportion
m_xo <- rma(yi, vi, data = xo, method = "REML", subset = study != "EARLY TAVR")      # the three surgical trials
xo_surg <- predict(m_xo, transf = transf.ilogit)                                     # back to a proportion
# print(xo_surg)  # pooled crossover proportion with 95% CI, quoted in the text below


## -----------------------------------------------------------------------------
#| label: avr-ipd
ipd <- readRDS("data/ch12/dat_all_km.rds") |>                # reconstructed IPD, 1427 patients
  mutate(time  = if_else(study == "AVATAR", time / 12, time), # AVATAR digitised in months
         trt   = as.integer(group != "Clinical Surveillance"),
         study = recode(study, EARLY = "EARLY TAVR"))

# cox_hr(): takes the patient-level data of ONE trial (columns time, event, trt) and returns a
# one-row tibble with the log hazard ratio (yi) and its standard error (sei) from a Cox model.
# It puts every trial's estimate on the same scale as the published log HRs, ready for rma().
cox_hr <- function(d) {
  f <- coxph(Surv(time, event) ~ trt, data = d)              # coxph(), Surv() from survival
  tibble::tibble(yi = unname(coef(f)), sei = sqrt(vcov(f)[1, 1]))   # vcov()[1, 1] is the variance of the log HR
}
yr1 <- ipd |>                                                # events in year 1 only
  mutate(event = if_else(time > 1, 0, event), time = pmin(time, 1)) |>
  filter(study != "RECOVERY") |>                             # 2 events in year 1, no estimate
  group_by(study) |> group_modify(\(d, k) cox_hr(d)) |> ungroup()  # dplyr: apply cox_hr() to each trial
# \(d, k) is R shorthand for function(d, k). d is one trial's rows and k its name (unused here)
lmk <- ipd |>                                                # landmark, from year 1 onwards
  filter(time > 1) |> mutate(time = time - 1) |>
  group_by(study) |> group_modify(\(d, k) cox_hr(d)) |> ungroup()
# print(yr1)      # Cox log HRs and SEs for the first year, shown as HRs in the landmark table below
# print(lmk)      # landmark Cox log HRs and SEs, shown in the same table and used in Step 4


## -----------------------------------------------------------------------------
#| label: avr-ipd-look
ipd |>
  summarise(.by = c(study, trt),
            Patients = n(),
            `Events in year 1` = sum(event == 1 & time <= 1),
            `Event-free and followed at 1 year` = sum(time > 1)) |>
  mutate(Arm = if_else(trt == 1, "Early replacement", "Surveillance")) |>
  select(Trial = study, Arm, everything(), -trt) |>
  arrange(Trial, Arm) |>
  kable(align = "llccc", caption = "Reconstructed individual patient data, by trial and arm.")


## -----------------------------------------------------------------------------
#| label: fig-early-tavr-km
#| fig-cap: "EARLY TAVR, reconstructed data. Cumulative incidence of the primary outcome by arm. The vertical line marks the one-year landmark."
#| fig-width: 7.5
#| fig-height: 4
km <- survfit(Surv(time, event) ~ trt, data = filter(ipd, study == "EARLY TAVR"))  # Kaplan-Meier, by arm
tibble::tibble(time = km$time, inc = 1 - km$surv,      # km stacks the two arms, trt = 0 first
               arm = rep(c("Surveillance", "Early TAVR"), km$strata)) |>   # km$strata = rows per arm
  ggplot(aes(time, inc, colour = arm)) +
  geom_step(linewidth = 1) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c("Early TAVR" = "#041E42", Surveillance = "#B22222"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Years from randomisation", y = "Cumulative incidence") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-avr-landmark
#| tbl-cap: "Hazard ratios (95% CI), early replacement vs surveillance, from reconstructed individual patient data, with each trial's weight (%) in the conventional (Step 1) and landmark random-effects models."
# hr_txt(): takes a data frame with columns yi (log HR) and sei (its SE) and returns text
# "HR (lower to upper)" with a 95% CI, back-transformed from the log scale for display.
hr_txt <- \(d) sprintf("%.2f (%.2f to %.2f)", exp(d$yi), exp(d$yi - 1.96 * d$sei), exp(d$yi + 1.96 * d$sei))
m_lmk <- rma(yi, sei = sei, data = lmk, method = "REML", test = "knha")   # pooled landmark HR
# print(m_lmk)    # pooled landmark log HR with Hartung-Knapp CI, tau^2 and Q test, quoted in the text below
tibble::tibble(Trial = avr$study, `Weight, Step 1 (%)` = sprintf("%.0f", weights(m_avr))) |>
  left_join(tibble::tibble(Trial = yr1$study, `Year 1 only` = hr_txt(yr1)), by = "Trial") |>
  left_join(tibble::tibble(Trial = lmk$study, `After year 1 (landmark)` = hr_txt(lmk),
                           `Weight, landmark (%)` = sprintf("%.0f", weights(m_lmk))), by = "Trial") |>
  mutate(across(everything(), \(x) tidyr::replace_na(x, "too few events"))) |>
  select(Trial, `Year 1 only`, `After year 1 (landmark)`, `Weight, Step 1 (%)`, `Weight, landmark (%)`) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: avr-landmark-numbers
et1 <- filter(yr1, study == "EARLY TAVR"); etl <- filter(lmk, study == "EARLY TAVR")
s_km   <- summary(km, times = c(1, 4))                                  # KM estimates at 1 and 4 years
km_gap <- tibble::tibble(time = s_km$time, trt = rep(c(0, 1), each = 2), inc = 1 - s_km$surv) |>
  pivot_wider(names_from = trt, values_from = inc, names_prefix = "arm") |>
  transmute(time, surv0 = arm0, trt1 = arm1, gap = arm0 - arm1)         # incidence by arm and the gap
# print(km_gap)   # cumulative incidence, surveillance (surv0) and early TAVR (trt1), quoted in the text


## -----------------------------------------------------------------------------
#| label: conjugate
# update_normal(): takes a normal prior (mean m0, SD s0) and a normally distributed estimate
# (est, with standard error se), all on the log scale. It returns the posterior mean and SD,
# using the precision-weighting formulas above. No simulation is needed for this case.
update_normal <- function(m0, s0, est, se) {
  prec <- 1 / s0^2 + 1 / se^2
  c(mean = (m0 / s0^2 + est / se^2) / prec, sd = sqrt(1 / prec))
}
est <- log(0.50); se <- 0.20                                          # the hypothetical trial
ci_txt <- \(m, s) sprintf("%.2f (%.2f to %.2f)", exp(m), exp(m - 1.96 * s), exp(m + 1.96 * s))
tibble::tibble(Prior = c("Vague, N(0, 1.5²)", "Sceptical, N(0, 0.20²)"), s0 = c(1.5, 0.20)) |>
  mutate(post = map(s0, \(s) update_normal(m0 = 0, s0 = s, est = est, se = se)),  # map() from purrr
         `Prior HR, median (95% range)`   = ci_txt(0, s0),
         `Trial HR (95% CI)`              = ci_txt(est, se),
         `Posterior HR, median (95% CrI)` = ci_txt(map_dbl(post, "mean"), map_dbl(post, "sd"))) |>
  select(-s0, -post) |>
  kable(align = "lccc", caption = "Normal-normal updating of a trial with HR 0.50 (SE 0.20 on the log scale) under two priors.")


## -----------------------------------------------------------------------------
#| label: grid-toy
toy <- filter(avr, study != "RECOVERY") |> select(study, yi, sei)   # three trials, to keep it small
toy_grid <- expand.grid(mu  = seq(-1.2, 0.3, by = 0.25),             # 7 candidate values of mu
                        tau = seq(0, 1.2, by = 0.2))                  # 7 candidate values of tau
# expand.grid() (base R) makes one row for every combination, here 7 x 7 = 49 rows
toy_grid <- toy_grid |>
  mutate(prior = dnorm(mu, 0, 1.5) * 2 * dt(tau, df = 3),            # step 2, prior on mu x prior on tau
         lik   = dnorm(toy$yi[1], mu, sqrt(toy$sei[1]^2 + tau^2)) *  # step 2, likelihood, one normal
                 dnorm(toy$yi[2], mu, sqrt(toy$sei[2]^2 + tau^2)) *  #   density per trial with
                 dnorm(toy$yi[3], mu, sqrt(toy$sei[3]^2 + tau^2)),   #   variance SE^2 + tau^2
         prior_x_lik = prior * lik,                                  # step 3, numerator of Bayes
         post  = prior_x_lik / sum(prior_x_lik))                     # step 3, rescale to sum to 1
toy_grid |>
  arrange(desc(post)) |> slice_head(n = 8) |>
  transmute(`μ (log HR)` = mu, HR = sprintf("%.2f", exp(mu)), `τ` = tau,
            Prior = sprintf("%.3f", prior), Likelihood = sprintf("%.3f", lik),
            `Prior × likelihood` = sprintf("%.3f", prior_x_lik),
            `Posterior probability` = sprintf("%.3f", post)) |>
  kable(align = "ccccccc",
        caption = "Toy grid for three AVR trials. The 8 most probable of the 49 grid points.")


## -----------------------------------------------------------------------------
#| label: fig-grid-toy
#| fig-cap: "Posterior probability (in %) of each of the 49 points of the toy grid. Darker cells are more probable. Each column is a value of μ, labelled with its HR."
#| fig-width: 7.5
#| fig-height: 4
ggplot(toy_grid, aes(factor(mu), factor(tau), fill = post)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f", 100 * post),
                colour = post > 0.4 * max(post)), size = 3.4, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +   # readable text on dark cells
  scale_fill_gradient(low = "#F2F2F2", high = "#041E42", guide = "none") +
  scale_x_discrete(labels = \(m) sprintf("%s\n(HR %.2f)", m, exp(as.numeric(m)))) +
  labs(x = "μ, pooled log HR", y = "τ, between-trial SD")


## -----------------------------------------------------------------------------
#| label: grid-toy-draws
set.seed(12)
rows      <- sample(nrow(toy_grid), 10000, replace = TRUE, prob = toy_grid$post)  # step 4
toy_draws <- tibble::as_tibble(toy_grid[rows, c("mu", "tau")])                   # 10 000 (mu, tau) pairs
toy_draws |> slice_head(n = 6) |>
  transmute(Draw = 1:6, `μ (log HR)` = mu, HR = sprintf("%.2f", exp(mu)), `τ` = tau) |>
  kable(align = "cccc", caption = "The first six posterior draws from the toy grid.")


## -----------------------------------------------------------------------------
#| label: bayes-grid-fn
# bayes_nn(): Bayesian normal-normal random-effects meta-analysis by grid approximation.
# Takes study estimates yi and standard errors sei, a normal prior on mu (mu_mean, mu_sd),
# a prior density for tau (tau_prior, a function of tau), the grid limits and size, and the
# number of posterior draws. Returns a tibble of draws of mu, tau and the true effect in a
# new study (new). We need it because metafor gives only frequentist answers, and a grid
# makes every step of the Bayesian calculation visible. It repeats the toy example's steps.
bayes_nn <- function(yi, sei, mu_mean = 0, mu_sd = 1.5,
                     tau_prior = \(t) 2 * dt(t, df = 3),      # half-t(3) on tau, scale 1
                     mu_range = c(-4, 3), tau_max = 4, grid = 400, n_draws = 40000) {
  g  <- expand.grid(mu = seq(mu_range[1], mu_range[2], length.out = grid),   # step 1, every (mu, tau) pair
                    tau = seq(0, tau_max, length.out = grid))
  lp <- dnorm(g$mu, mu_mean, mu_sd, log = TRUE) + log(tau_prior(g$tau))   # step 2, log prior
  for (i in seq_along(yi))                                                # + log likelihood, study by study
    lp <- lp + dnorm(yi[i], g$mu, sqrt(sei[i]^2 + g$tau^2), log = TRUE)
  s  <- g[sample(nrow(g), n_draws, replace = TRUE, prob = exp(lp - max(lp))), ]  # steps 3 and 4, subtract max to avoid underflow
  dm <- diff(mu_range) / (grid - 1); dt_ <- tau_max / (grid - 1)          # jitter within a cell
  s$mu  <- s$mu + runif(n_draws, -dm / 2, dm / 2)
  s$tau <- abs(s$tau + runif(n_draws, -dt_ / 2, dt_ / 2))
  tibble::tibble(mu = s$mu, tau = s$tau, new = rnorm(n_draws, s$mu, s$tau))  # theta_new ~ N(mu, tau^2)
}


## -----------------------------------------------------------------------------
#| label: tbl-grid-toy-fine
#| tbl-cap: "Three AVR trials. Posterior summaries from the 7 × 7 toy grid and from the 400 × 400 grid of bayes_nn(), same priors."
# q_ci(): takes posterior draws x of a log HR (or of tau, with trans = identity) and returns
# "median (2.5th to 97.5th percentile)", back-transformed to the HR scale by default.
q_ci <- \(x, trans = exp) sprintf("%.2f (%.2f to %.2f)", trans(median(x)),
                                  trans(quantile(x, 0.025)), trans(quantile(x, 0.975)))
set.seed(12)
toy_fine <- bayes_nn(toy$yi, toy$sei)                       # same three trials, default priors
bind_rows(toy_draws |> mutate(Grid = "Toy grid, 7 × 7 = 49 points"),
          toy_fine  |> mutate(Grid = "bayes_nn(), 400 × 400 = 160 000 points")) |>
  summarise(.by = Grid,
            `Pooled HR, median (95% CrI)` = q_ci(mu),
            `Pr(HR < 1)` = sprintf("%.3f", mean(mu < 0)),
            `τ, median (95% CrI)` = q_ci(tau, trans = identity)) |>
  kable(align = "lccc")


## -----------------------------------------------------------------------------
#| label: tbl-grid-scaling
#| tbl-cap: "Number of grid points, and time at a billion evaluations per second, as the number of parameters grows."
# how_long(): takes a number of seconds and returns it as readable text in seconds, hours, days or years
how_long <- \(s) case_when(s < 1     ~ "under 1 second",
                           s < 3600  ~ sprintf("%.0f seconds", s),
                           s < 86400 ~ sprintf("%.1f hours", s / 3600),
                           s < 3.15e7 ~ sprintf("%.0f days", s / 86400),
                           TRUE      ~ sprintf("%.1e years", s / 3.15e7))
# n_txt(): takes a count and returns it with thousands separated, or in powers of 10 above a billion
n_txt <- \(n) ifelse(n < 1e9, format(n, big.mark = " ", scientific = FALSE, trim = TRUE), sprintf("%.1e", n))
tibble::tibble(Parameters = c(2, 3, 5, 10)) |>
  mutate(`Grid points, 7 values each`   = n_txt(7^Parameters),
         `Grid points, 400 values each` = n_txt(400^Parameters),
         `Time, 400 values each`        = how_long(400^Parameters / 1e9)) |>
  kable(align = "cccc")


## -----------------------------------------------------------------------------
#| label: avr-brms
#| eval: false
# library(brms)
# pri <- c(prior(normal(0, 1.5), class = Intercept),     # mu, log HR
#          prior(student_t(3, 0, 1), class = sd))        # tau, brms truncates sd priors at zero
# fit_pub <- brm(yi | se(sei) ~ 1 + (1 | study), data = avr, prior = pri,   # brm() fits the model by MCMC
#                iter = 6000, warmup = 1000, control = list(adapt_delta = 0.99), seed = 2026)
# fit_lmk <- update(fit_pub, newdata = lmk, seed = 2026)                    # same model, landmark data
# # summary(fit_pub)   # mu is the "Intercept" row, tau the "sd(Intercept)" row under ~study (posterior means)


## -----------------------------------------------------------------------------
#| label: avr-bayes
set.seed(2026)
post_avr <- bind_rows(
  bayes_nn(avr$yi, avr$sei) |> mutate(analysis = "Published HRs"),
  bayes_nn(lmk$yi, lmk$sei) |> mutate(analysis = "One-year landmark")) |>
  mutate(analysis = factor(analysis, levels = c("Published HRs", "One-year landmark")))
# q_txt(): takes posterior draws of a log HR and returns "median (2.5th to 97.5th percentile)" on the HR scale
q_txt <- \(x) sprintf("%.2f (%.2f to %.2f)", exp(median(x)), exp(quantile(x, 0.025)), exp(quantile(x, 0.975)))
avr_tab <- post_avr |>
  summarise(.by = analysis, `Pooled HR, median (95% CrI)` = q_txt(mu),
            `HR in a new trial, 95% prediction interval` = sprintf("%.2f to %.2f", exp(quantile(new, 0.025)), exp(quantile(new, 0.975))),
            `Pr(HR < 1)` = sprintf("%.2f", mean(mu < 0)), `Pr(HR < 0.9)` = sprintf("%.2f", mean(mu < log(0.9))),
            `Pr(HR < 0.8)` = sprintf("%.2f", mean(mu < log(0.8))),
            `τ, posterior median` = sprintf("%.2f", median(tau))) |>
  rename(`Data analysed` = analysis)
avr_tab |> kable(align = "lcccccc", caption = "Bayesian random-effects re-analysis of the four trials, from the published hazard ratios and from the one-year landmark analysis.")


## -----------------------------------------------------------------------------
#| label: fig-avr-posterior
#| fig-cap: "Posterior distributions of the pooled hazard ratio, from the published hazard ratios and from the one-year landmark analysis."
#| fig-width: 7.5
#| fig-height: 3.6
ggplot(post_avr, aes(exp(mu), fill = analysis)) +
  geom_density(alpha = 0.55, colour = NA, adjust = 1.5) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2)) +
  coord_cartesian(xlim = c(0.08, 3)) +                 # zoom without dropping draws
  scale_fill_manual(values = c("#041E42", "#E69F00"), name = NULL) +
  labs(x = "Pooled hazard ratio (log scale)", y = "Posterior density") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-avr-compare
#| tbl-cap: "Landmark analysis. Frequentist and Bayesian summaries of the same four estimates."
f_z  <- rma(yi, sei = sei, data = lmk, method = "REML")                 # Wald interval
f_hk <- rma(yi, sei = sei, data = lmk, method = "REML", test = "knha")  # Hartung-Knapp interval
pl   <- filter(post_avr, analysis == "One-year landmark")
# fmt3(): takes a log HR estimate and its lower and upper limits and returns "HR (lower to upper)"
fmt3 <- \(m, l, u) sprintf("%.2f (%.2f to %.2f)", exp(m), exp(l), exp(u))
tibble::tibble(
  Analysis = c("REML, Wald interval", "REML, Hartung-Knapp interval", "Bayesian, median and 95% credible interval"),
  `τ` = c(sprintf("%.2f (point estimate)", sqrt(f_z$tau2)), sprintf("%.2f (point estimate)", sqrt(f_hk$tau2)),
          sprintf("posterior median %.2f", median(pl$tau))),
  `Pooled HR (95% interval)` = c(fmt3(f_z$b[1], f_z$ci.lb, f_z$ci.ub), fmt3(f_hk$b[1], f_hk$ci.lb, f_hk$ci.ub),
                  fmt3(median(pl$mu), quantile(pl$mu, 0.025), quantile(pl$mu, 0.975)))) |>
  kable(align = "llc")


## -----------------------------------------------------------------------------
#| label: tbl-avr-brms-grid
#| tbl-cap: "Grid approximation and brms (MCMC) fits of the same Bayesian model. Posterior medians and 95% credible intervals."
brms_res <- tibble::tribble(          # from one run of the avr-brms chunk (brms 2.20.4, seed = 2026)
  ~analysis,           ~hr_txt,                   ~tau_txt,
  "Published HRs",     "0.52 (0.26 to 0.98)",     "0.32 (0.01 to 1.47)",
  "One-year landmark", "0.61 (0.20 to 1.37)",     "0.64 (0.09 to 2.04)")
grid_res <- post_avr |>
  summarise(.by = analysis, hr_txt = q_ci(mu), tau_txt = q_ci(tau, trans = identity)) |>
  mutate(analysis = as.character(analysis))
bind_rows(mutate(grid_res, Method = "Grid, bayes_nn()"),
          mutate(brms_res, Method = "MCMC, brms")) |>
  arrange(factor(analysis, levels = c("Published HRs", "One-year landmark")), Method) |>
  select(`Data analysed` = analysis, Method,
         `Pooled HR, median (95% CrI)` = hr_txt, `τ, median (95% CrI)` = tau_txt) |>
  kable(align = "llcc")


## -----------------------------------------------------------------------------
#| label: lead-data
lead <- tibble::tribble(        # harmonised regression coefficients and SEs, Sell et al., Table 2
  ~study,                     ~yi,   ~sei,
  "Bauer 2020",              -0.10,  0.87,
  "Crump 2013",              -3.31,  0.63,
  "Dantzer 2020",            -5.71,  1.61,
  "Desrochers-Couture 2018",  0.02,  0.06,
  "Earl 2016",               -5.86,  2.22,
  "Hong 2015",               -3.14,  1.37,
  "Lee 2021",                -3.83,  2.25,
  "Lucchini 2019",           -1.10,  0.84,
  "Lucchini 2012",           -3.48,  1.48,
  "Menezes-Filho 2018",      -3.74,  1.29,
  "Roy 2013",                -4.70,  1.66,
  "Schnaas 2006",             0.17,  0.81)
m_lead_ee <- rma(yi, sei = sei, data = lead, method = "EE")   # fixed-effect, for comparison only
# print(m_lead_ee) # fixed-effect summary, for comparison only


## -----------------------------------------------------------------------------
#| label: lead-fits
m_lead  <- rma(yi, sei = sei, data = lead, slab = study, method = "REML", test = "knha")
pr_lead <- predict(m_lead)    # pooled estimate, CI and prediction interval
ci_lead <- confint(m_lead)    # Q-profile CIs for tau^2, tau, I^2

set.seed(2026)
post_lead <- bayes_nn(lead$yi, lead$sei, mu_mean = -1, mu_sd = 2,    # the paper's priors
                      tau_prior = \(t) 2 * dnorm(t, 0, 2),          # half-normal(0, 2) on tau
                      mu_range = c(-10, 6), tau_max = 10, grid = 500)
# print(m_lead)      # REML random-effects summary
# print(ci_lead)     # 95% CIs for tau^2 and I^2
# summary(post_lead) # posterior draws of mu, tau and a new study's effect


## -----------------------------------------------------------------------------
#| label: tbl-lead-compare
#| tbl-cap: "Blood lead and IQ. Frequentist (REML, Hartung-Knapp, estimate and 95% CI) and Bayesian (posterior median and 95% credible interval) results."
# fmt(): takes an estimate and its lower and upper limits and returns "estimate (lower to upper)"
fmt <- \(m, l, u) sprintf("%.2f (%.2f to %.2f)", m, l, u)
tibble::tibble(
  Quantity = c("Pooled effect μ", "τ²", "95% prediction interval, new study"),
  Frequentist = c(fmt(m_lead$b[1], m_lead$ci.lb, m_lead$ci.ub),
                  fmt(m_lead$tau2, ci_lead$random["tau^2", "ci.lb"], ci_lead$random["tau^2", "ci.ub"]),
                  sprintf("%.2f to %.2f", pr_lead$pi.lb, pr_lead$pi.ub)),
  Bayesian = c(fmt(median(post_lead$mu), quantile(post_lead$mu, 0.025), quantile(post_lead$mu, 0.975)),
               fmt(median(post_lead$tau^2), quantile(post_lead$tau^2, 0.025), quantile(post_lead$tau^2, 0.975)),
               sprintf("%.2f to %.2f", quantile(post_lead$new, 0.025), quantile(post_lead$new, 0.975)))) |>
  kable(align = "lcc")


## -----------------------------------------------------------------------------
#| label: tbl-lead-weights
#| tbl-cap: "Blood lead and IQ. Each study's estimate (IQ points per log unit of blood lead), standard error and weight (%) without and with between-study heterogeneity."
lead |>
  mutate(`Fixed-effect weight (%), τ = 0` = sprintf("%.1f", weights(m_lead_ee)),
         `Random-effects weight (%), REML τ` = sprintf("%.1f", weights(m_lead))) |>
  rename(Study = study, Estimate = yi, SE = sei) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: tbl-lead-probs
#| tbl-cap: "Posterior probabilities for questions a regulator might ask."
tibble::tibble(
  Question = c("Is lead harmful at all?  Pr(μ < 0)",
               "Loss of more than 1 IQ point per log unit?  Pr(μ < −1)",
               "Loss of more than 2 IQ points?  Pr(μ < −2)",
               "Loss of more than 3 IQ points?  Pr(μ < −3)",
               "Would a new study's true effect be harmful?  Pr(θ_new < 0)",
               "Is heterogeneity substantial?  Pr(τ > 1)"),
  `Posterior probability` = c(mean(post_lead$mu < 0), mean(post_lead$mu < -1),
                              mean(post_lead$mu < -2), mean(post_lead$mu < -3),
                              mean(post_lead$new < 0), mean(post_lead$tau > 1))) |>
  mutate(`Posterior probability` = if_else(`Posterior probability` > 0.995, "> 0.99",   # not "1.00", which reads as certainty
                                           sprintf("%.2f", `Posterior probability`))) |>
  kable(align = "lc")


## -----------------------------------------------------------------------------
#| label: smallk-sim
sei_pool <- lead$sei[lead$sei > 0.1]                  # SEs of the real studies, minus the outlier
# one_sim(): takes the number of studies k and the true mu and tau. It simulates k study
# estimates and the true effect in one new study, fits the frequentist and Bayesian models,
# and returns a one-row tibble saying whether REML set tau^2 to zero and whether each
# 95% prediction interval contained the new study's true effect. Returns NULL if REML fails.
# Repeating it many times estimates each interval's coverage.
one_sim <- function(k, mu = -2.4, tau = 1.8) {
  sei <- sample(sei_pool, k, replace = TRUE)
  yi  <- rnorm(k, mu + rnorm(k, 0, tau), sei)         # observed = true + sampling error
  new <- rnorm(1, mu, tau)                            # true effect in a new study
  m   <- tryCatch(rma(yi, sei = sei, method = "REML", test = "knha",
                      control = list(stepadj = 0.5, maxiter = 500)),   # gentler steps help REML converge
                  error = \(e) NULL)                     # tryCatch() returns NULL instead of stopping if rma() fails
  if (is.null(m)) return(NULL)
  pz <- predict(update(m, test = "z")); pk <- predict(m)   # Wald and Hartung-Knapp prediction intervals
  pb <- quantile(bayes_nn(yi, sei, mu_mean = -1, mu_sd = 2, tau_prior = \(t) 2 * dnorm(t, 0, 2),
                          mu_range = c(-12, 8), tau_max = 8, grid = 150, n_draws = 4000)$new,  # coarser grid, for speed
                 c(0.025, 0.975))
  tibble::tibble(k = k, tau_zero = m$tau2 < 1e-4,
                 `Frequentist (Wald)` = new > pz$pi.lb & new < pz$pi.ub,
                 `Frequentist (Hartung-Knapp)` = new > pk$pi.lb & new < pk$pi.ub,
                 Bayesian = new > pb[1] & new < pb[2])
}
set.seed(629)
smallk <- map_dfr(rep(c(4, 6, 12), each = 600), one_sim) |>   # map_dfr() from purrr: run and stack rows
  summarise(.by = k, tau0 = mean(tau_zero), across(c(starts_with("Freq"), Bayesian), mean))
# print(smallk)   # coverage of each prediction interval by number of studies, plotted in @fig-smallk


## -----------------------------------------------------------------------------
#| label: fig-smallk
#| fig-cap: "Coverage of 95% prediction intervals for the true effect in a new study, by number of studies (600 simulated meta-analyses at each size, true μ = −2.4, τ = 1.8)."
#| fig-width: 7.5
#| fig-height: 3.8
smallk |>
  pivot_longer(-c(k, tau0), names_to = "Method", values_to = "coverage") |>   # tidyr, stacks the three coverage columns into one
  mutate(Method = factor(Method, levels = c("Frequentist (Wald)", "Frequentist (Hartung-Knapp)", "Bayesian"))) |>
  ggplot(aes(factor(k), coverage, colour = Method, group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  scale_colour_manual(values = c("#D55E00", "#E69F00", "#0072B2"), name = NULL) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(0.6, 1)) +
  labs(x = "Number of studies", y = "Coverage of 95% prediction interval") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-smallk
#| tbl-cap: "Simulation results behind the coverage figure. Coverage (%) of 95% prediction intervals, with Monte Carlo standard errors in brackets, 600 simulated meta-analyses at each size."
# cov_txt(): takes a coverage proportion p from 600 simulations and returns "p% (MC SE)"
cov_txt <- \(p) sprintf("%.0f (%.1f)", 100 * p, 100 * sqrt(p * (1 - p) / 600))
smallk |>
  transmute(`Number of studies` = k, `REML τ² = 0 (%)` = sprintf("%.0f", 100 * tau0),
            `Frequentist (Wald)` = cov_txt(`Frequentist (Wald)`),
            `Frequentist (Hartung-Knapp)` = cov_txt(`Frequentist (Hartung-Knapp)`),
            Bayesian = cov_txt(Bayesian)) |>
  kable(align = "ccccc")


## -----------------------------------------------------------------------------
#| label: tbl-lead-prior
#| tbl-cap: "Blood lead and IQ. Sensitivity of the posterior to the prior on τ (the prior on μ is essentially flat, N(0, 100²))."
set.seed(1)
tau_sds <- c("Strong shrinkage, half-normal(0, 0.67)" = 0.67, "Half-normal(0, 1)" = 1,
             "Default, half-normal(0, 2)" = 2, "Weak shrinkage, half-normal(0, 6)" = 6)
imap_dfr(tau_sds, \(sd, nm) {
  p <- bayes_nn(lead$yi, lead$sei, mu_mean = 0, mu_sd = 100, tau_prior = \(t) 2 * dnorm(t, 0, sd),
                mu_range = c(-10, 6), tau_max = 10)
  tibble::tibble(`Prior on τ` = nm,
                 `μ, median (95% CrI)` = fmt(median(p$mu), quantile(p$mu, 0.025), quantile(p$mu, 0.975)),
                 `τ, median` = sprintf("%.2f", median(p$tau)),
                 `95% prediction interval, new study` = sprintf("%.1f to %.1f", quantile(p$new, 0.025), quantile(p$new, 0.975)))
}) |> kable(align = "lccc")

