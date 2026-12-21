# R code for chapter: 21-cochrane-single-trial.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch21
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
clr_prior <- "#3182bd"; clr_lik <- "#e6550d"; clr_post <- "#31a354"; clr_sig <- "#756bb1"


## -----------------------------------------------------------------------------
#| label: fig-living
#| fig-cap: "A simulated living review of 12 trials of a treatment with a true OR of 0.75, pooled (common effect) after each new trial. Whether the 95% CI excludes 1 depends on when the review is read."
#| fig-width: 7
#| fig-height: 4.2
set.seed(42)
true_or  <- 0.75; n_trials <- 12
trial_events <- sample(80:400, n_trials)            # number of events in each trial
trial_se <- sqrt(4 / trial_events)                       # approximate SE of a log OR, sqrt(4 / events)
trial_y  <- rnorm(n_trials, log(true_or), 0.25)     # observed log ORs (spread 0.25, a little wider than the SEs)
# purrr::map_dfr() runs the function for k = 1, ..., 12 and stacks the results as rows of one table
cumulative <- map_dfr(1:n_trials, function(k) {
  m <- rma(trial_y[1:k], sei = trial_se[1:k], method = "EE")   # metafor: common-effect pool of trials 1..k
  tibble::tibble(update = k, pooled = exp(coef(m)), lo = exp(m$ci.lb), hi = exp(m$ci.ub),
                 sig = m$ci.ub < 0,                             # TRUE when the CI lies wholly below OR = 1
                 p_benefit = pnorm(0, coef(m), m$se))           # posterior P(OR < 1), vague prior
})
# print(cumulative)   # pooled OR, 95% CI and significance after each update, tabulated after the figure
ggplot(cumulative, aes(update, pooled, colour = sig)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey60") +
  geom_hline(yintercept = true_or, linetype = 3, colour = "#041E42") +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.9) +
  geom_point(size = 2.5) +
  annotate("text", x = 12, y = true_or - 0.04, label = "true OR = 0.75", hjust = 1, colour = "#041E42") +
  scale_colour_manual(values = c(`FALSE` = "#de2d26", `TRUE` = clr_post),
                      labels = c("CI includes 1", "CI excludes 1"), name = NULL) +
  scale_x_continuous(breaks = 1:12) +
  labs(x = "Update (trials included so far)", y = "Pooled OR (95% CI)") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: living-table
cumulative |>
  transmute(Update = update,
            `Pooled OR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", pooled, lo, hi),
            `CI excludes 1` = ifelse(sig, "yes", "no"),
            `P(OR < 1), vague prior` = sprintf("%.3f", p_benefit)) |>
  kable(align = "lccc", caption = "Simulated living review, results after each update.")


## -----------------------------------------------------------------------------
#| label: living-null
set.seed(4242)
null_reviews <- replicate(2000, {
  ev  <- sample(80:400, 12); s <- sqrt(4 / ev)       # events and SEs of the 12 trials
  y   <- rnorm(12, 0, s)                             # observed log ORs, true OR = 1
  w   <- 1 / s^2
  est <- cumsum(w * y) / cumsum(w)                   # pooled log OR after each update
  sig <- abs(est * sqrt(cumsum(w))) > 1.96           # CI excludes 1 at that update
  c(any_update = any(sig), final_update = sig[12])
})
tibble::tibble(`When the review is tested` = c("At any of the 12 updates", "At the final update only"),
               `Share of null reviews with a CI excluding 1` = sprintf("%.1f%%", 100 * rowMeans(null_reviews))) |>
  kable(align = "lc", caption = "False-positive rate of a living review of a useless treatment (2,000 simulations).")


## -----------------------------------------------------------------------------
#| label: decaf-inputs
HR <- 0.61; CI_lo <- 0.42; CI_hi <- 0.89
y_obs <- log(HR)                                        # observed log HR, coffee vs abstinence
se    <- (log(CI_hi) - log(CI_lo)) / (2 * qnorm(0.975))  # its standard error, from the CI
z_obs <- y_obs / se                                     # z value, estimate / SE
tibble::tibble(Quantity = c("log HR", "SE of log HR, from the 95% CI", "SE of log HR, from the events",
                            "z = log HR / SE"),
               Value = c(y_obs, se, sqrt(1 / 47 + 1 / 64), z_obs)) |>
  kable(digits = 3, caption = "DECAF on the log scale.")


## -----------------------------------------------------------------------------
#| label: fig-sigfilter
#| fig-cap: "Risk differences in 10,000 simulated trials with 100 patients per arm and a true difference of −7.5 percentage points (green line). Trials reaching p < 0.05 are in purple. The dashed line marks the size of DECAF's observed difference, 17 points."
#| fig-width: 7
#| fig-height: 4
set.seed(629)
p0 <- 0.50; p1 <- 0.425; n <- 100
sims <- tibble::tibble(e0 = rbinom(1e4, n, p0), e1 = rbinom(1e4, n, p1)) |>
  mutate(rd  = (e1 - e0) / n,                                        # observed risk difference
         se  = sqrt(e1 / n * (1 - e1 / n) / n + e0 / n * (1 - e0 / n) / n),
         sig = abs(rd / se) > 1.96)                                  # TRUE if p < 0.05
# print(sims)   # one row per simulated trial; power and Type M quoted below are summaries of it
ggplot(sims, aes(rd, fill = sig)) +
  geom_histogram(binwidth = 0.01, colour = "white", boundary = 0) +
  geom_vline(xintercept = p1 - p0, linewidth = 1, colour = clr_post) +
  geom_vline(xintercept = -0.17, linetype = 2, colour = clr_lik, linewidth = 1) +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = clr_sig),
                    labels = c("p > 0.05", "p < 0.05"), name = NULL) +
  labs(x = "Observed risk difference, lower-risk arm minus higher-risk arm", y = "Simulated trials") + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: retrodesign
# retrodesign(): takes a true effect A, the standard error s of its estimate and the
# significance level alpha. Returns the power, the Type S error (share of significant
# results with the wrong sign) and the Type M ratio (mean |estimate| among significant
# results divided by A). Used to judge how a significant result from this design misleads.
retrodesign <- function(A, s, alpha = 0.05, n.sims = 1e5) {
  z     <- qnorm(1 - alpha / 2)
  p.hi  <- 1 - pnorm(z - A / s)              # significant, correct sign
  p.lo  <- pnorm(-z - A / s)                 # significant, wrong sign
  power <- p.hi + p.lo
  est   <- A + s * rnorm(n.sims)             # replicate estimates
  sig   <- abs(est) > s * z
  c(power = power, type_s = p.lo / power, type_m = mean(abs(est[sig])) / A)
}
s_design <- sqrt(0.5 * 0.5 / 100 + 0.425 * 0.575 / 100)   # SE of a risk difference, 100 per arm
set.seed(1)
retro <- rbind(`Design: RD 20.5%`    = retrodesign(0.205, s_design),
               `Realistic: RD 7.5%`  = retrodesign(0.075, s_design),
               `RD 5%`               = retrodesign(0.05,  s_design),
               `RD 10%`              = retrodesign(0.10,  s_design),
               `RD 15%`              = retrodesign(0.15,  s_design))
A_true <- c(0.205, 0.075, 0.05, 0.10, 0.15)                 # true effects, same order as the rows
tibble::tibble(`True risk difference` = c("20.5 points (design)", "7.5 points (simulated above)",
                                          "5 points", "10 points", "15 points"),
               Power = retro[, "power"], `Type S` = retro[, "type_s"],
               `Type M (exaggeration ratio)` = retro[, "type_m"],
               `Average significant result (points)` = 100 * A_true * retro[, "type_m"]) |>
  arrange(desc(Power)) |>
  kable(digits = 2, caption = "Power, Type S and Type M errors of a trial with 100 patients per arm.")


## -----------------------------------------------------------------------------
#| label: conjugate
m0 <- 0.871; s0 <- 0.5
w0 <- 1 / s0^2; w <- 1 / se^2                                   # precisions of prior and trial
m1 <- (w0 * m0 + w * y_obs) / (w0 + w); s1 <- sqrt(1 / (w0 + w)) # posterior mean and SD
ma <- rma(yi = c(m0, y_obs), sei = c(s0, se), method = "EE")     # the same, as a meta-analysis
tibble::tibble(Method = c("Closed-form formulas", "metafor::rma(), prior as a second study"),
               HR = exp(c(m1, ma$b)),
               `95% interval, lower` = exp(c(m1 - 1.96 * s1, ma$ci.lb)),   # CrI for the formulas, CI for metafor
               `95% interval, upper` = exp(c(m1 + 1.96 * s1, ma$ci.ub))) |>
  kable(digits = 2, caption = "DECAF combined with the design prior N(0.871, 0.5²), two ways.")
tibble::tibble(`P(HR < 1)` = pnorm(log(1), m1, s1), `P(HR < 0.9)` = pnorm(log(0.9), m1, s1),
               `P(HR < 0.8)` = pnorm(log(0.8), m1, s1)) |>
  mutate(across(everything(), \(p) sprintf("%.2f", p))) |>
  kable(align = "ccc", caption = "Posterior probabilities of benefit from coffee, design prior.")


## -----------------------------------------------------------------------------
#| label: fig-decaf-hr
#| fig-cap: "Design prior (centred on harm from coffee), DECAF likelihood, and posterior for the HR of coffee versus abstinence. The shaded area is P(HR < 0.9)."
#| fig-width: 8
#| fig-height: 3.8
th <- seq(-1.3, 2.4, length.out = 800)                 # grid of log HR values
dd <- bind_rows(
  tibble::tibble(th, d = dnorm(th, m0, s0),    what = "Prior (design, abstinence better)"),
  tibble::tibble(th, d = dnorm(th, y_obs, se), what = "Likelihood (DECAF)"),
  tibble::tibble(th, d = dnorm(th, m1, s1),    what = "Posterior")) |>
  mutate(what = factor(what, levels = unique(what)))
ggplot(dd, aes(th, d, colour = what)) +
  geom_area(data = filter(dd, what == "Posterior", th < log(0.9)), aes(th, d),
            fill = clr_post, alpha = 0.25, colour = NA, inherit.aes = FALSE) +
  geom_line(linewidth = 1.1) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  scale_colour_manual(values = c(clr_prior, clr_lik, clr_post), name = NULL) +
  scale_x_continuous(breaks = log(c(0.3, 0.5, 0.75, 1, 1.5, 2.5, 5, 10)),
                     labels = c(0.3, 0.5, 0.75, 1, 1.5, 2.5, 5, 10)) +
  labs(x = "HR, coffee vs abstinence (log scale)", y = "Density") + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: decaf-brms
#| eval: false
# library(brms)
# decaf <- tibble::tibble(abst = c(0, 1), events = c(47, 64), n = c(100, 100))
# pri_rd <- c(prior(normal(0, 1.5), class = b, coef = Intercept),     # a, logit risk with coffee
#             prior(normal(-0.871, 0.5), class = b, coef = abst))     # b, log OR abstinence vs coffee
# fit_rd <- brm(events | trials(n) ~ 0 + Intercept + abst, data = decaf, family = binomial,
#               prior = pri_rd, chains = 4, iter = 6000, warmup = 1000, seed = 2026)
# draws <- as_draws_df(fit_rd)[, c("b_Intercept", "b_abst")]          # posterior draws of a and b


## -----------------------------------------------------------------------------
#| label: decaf-rd
rd_trial <- 0.47 - 0.64                                             # trial alone, coffee minus abstinence
se_trial <- sqrt(0.47 * 0.53 / 100 + 0.64 * 0.36 / 100)
draws <- read.csv("data/ch21/decaf_rd_draws.csv")
rd <- plogis(draws$b_Intercept) - plogis(draws$b_Intercept + draws$b_abst)   # posterior draws of RD
tibble::tibble(Analysis = c("DECAF alone (95% CI)", "DECAF with design prior (95% CrI)"),
               `RD, points` = 100 * c(rd_trial, mean(rd)),
               Lower = 100 * c(rd_trial - 1.96 * se_trial, quantile(rd, 0.025)),
               Upper = 100 * c(rd_trial + 1.96 * se_trial, quantile(rd, 0.975))) |>
  kable(digits = 1, caption = "Risk difference in recurrence, coffee minus abstinence (percentage points).")
tibble::tibble(`P(RD < 0)` = mean(rd < 0), `P(RD < -2 points)` = mean(rd < -0.02)) |>
  mutate(across(everything(), \(p) sprintf("%.2f", p))) |>
  kable(align = "cc", caption = "Posterior probabilities of benefit from coffee on the absolute scale.")


## -----------------------------------------------------------------------------
#| label: decaf-scales
lor  <- log((47 / 53) / (64 / 36))                        # log OR, coffee vs abstinence, from the counts
slor <- sqrt(1 / 47 + 1 / 53 + 1 / 64 + 1 / 36)           # its SE
conj <- function(y, s, m0 = 0.871, s0 = 0.5) (y / s^2 + m0 / s0^2) / (1 / s^2 + 1 / s0^2)   # posterior mean
scales <- tibble::tibble(
  Scale = c("log HR (published)", "log OR (from the counts)"),
  Estimate = c(y_obs, lor), SE = c(se, slor), z = c(y_obs / se, lor / slor),
  `Trial weight / prior weight` = (1 / c(se, slor)^2) / (1 / 0.5^2),
  `Posterior mean` = c(conj(y_obs, se), conj(lor, slor)))
scales |>
  mutate(`Share moved towards prior mean` = sprintf("%.0f%%", 100 * (Estimate - `Posterior mean`) / (Estimate - 0.871))) |>
  kable(digits = 2, caption = "The same design prior N(0.871, 0.5²) on the two scales.")
# brms check, posterior mean of the log OR coffee vs abstinence (minus b_abst) from the stored draws
round(mean(-draws$b_abst), 2)


## -----------------------------------------------------------------------------
#| label: tbl-decaf-sens
#| tbl-cap: "DECAF combined with six priors for the HR of coffee versus abstinence (normal approximation)."
# post_norm(): takes the mean m0 and SD s0 of a normal prior for the log HR. Uses DECAF's
# estimate y_obs and its precision w from above. Returns a one-row table with the posterior HR,
# its 95% CrI, P(HR < 1) and P(HR < 0.8). Needed to repeat the conjugate update for each prior.
post_norm <- function(m0, s0) {
  w0 <- 1 / s0^2; m <- (w0 * m0 + w * y_obs) / (w0 + w); s <- sqrt(1 / (w0 + w))
  tibble::tibble(post_hr = exp(m), post_lo = exp(m - 1.96 * s), post_hi = exp(m + 1.96 * s),
                 p1 = pnorm(0, m, s), p08 = pnorm(log(0.8), m, s))
}
# post_norm(0.871, 0.5)   # check, reproduces the design-prior posterior of the conjugate chunk
hr_design <- log(1 - 0.295) / log(1 - 0.50)        # abstinence vs coffee, proportional hazards
sens <- tibble::tibble(
  Prior = c("1. Vague, N(0, 10²)", "2. Weakly sceptical, N(0, 0.5²)",
            sprintf("3. Sceptical, as precise as the trial, N(0, %.2f²)", se),
            sprintf("4. Design as an HR, N(%.3f, 0.5²)", log(1 / hr_design)),
            "5. Design as an OR, N(0.871, 0.5²)", "6. Design held firmly, N(0.871, 0.25²)"),
  m0 = c(0, 0, 0, log(1 / hr_design), 0.871, 0.871), s0 = c(10, 0.5, se, 0.5, 0.5, 0.25)) |>
  mutate(prior_p1 = pnorm(0, m0, s0), post = map2(m0, s0, post_norm)) |>   # purrr::map2() calls post_norm() row by row
  unnest(post)                                                            # tidyr: spread each one-row result into columns
sens |>
  transmute(Prior, `Prior P(HR < 1)` = sprintf("%.2f", prior_p1),
            `Posterior HR (95% CrI)` = sprintf("%.2f (%.2f to %.2f)", post_hr, post_lo, post_hi),
            `P(HR < 1)` = sprintf("%.2f", p1), `P(HR < 0.8)` = sprintf("%.2f", p08)) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: eb
sd_z  <- c(1.17, 1.74, 2.38, 5.73); p_mix <- c(0.32, 0.31, 0.30, 0.07)   # van Zwet mixture
sd_snr <- sqrt(sd_z^2 - 1)                         # tau_k, removing the unit noise
post_w <- p_mix * dnorm(z_obs, 0, sd_z); post_w <- post_w / sum(post_w)   # step 1
Bk <- sd_snr^2 / (sd_snr^2 + 1)                    # step 2, shrinkage factor per component
set.seed(2026); N <- 2e5
comp   <- sample.int(4, N, TRUE, post_w)           # choose a component for each draw
snr_EB <- rnorm(N, Bk[comp] * z_obs, sqrt(Bk[comp]))   # posterior draws of the SNR
hr_EB  <- exp(snr_EB * se)                         # back to the HR scale
tibble::tibble(Component = 1:4, `Prior weight` = p_mix, `SD of z` = sd_z,
               `SD of true SNR` = sd_snr, `Posterior weight` = post_w,
               `Shrinkage B` = Bk, `Shrunken z` = Bk * z_obs) |>
  kable(digits = 2, caption = "The four Cochrane mixture components and how DECAF's z is updated in each.")
tibble::tibble(`HR (median)` = median(hr_EB), `95% CrI, lower` = quantile(hr_EB, 0.025),
               `95% CrI, upper` = quantile(hr_EB, 0.975), `P(HR < 1)` = mean(hr_EB < 1),
               `P(HR < 0.8)` = mean(hr_EB < 0.8)) |>
  mutate(across(everything(), \(p) sprintf("%.2f", p))) |>
  kable(align = "ccccc", caption = "DECAF under the empirical Bayes (Cochrane) prior.")


## -----------------------------------------------------------------------------
#| label: tbl-four-priors
#| tbl-cap: "DECAF under four priors on the signal-to-noise scale. Type S is the posterior probability that the true effect is on the other side of 1. Type M is the median factor by which |z| overstates the true |SNR|. Replication is the probability that a same-size repeat is significant in the same direction."
# normal_post_snr(): takes the mean mu0 and SD tau of a normal prior for the SNR. Uses DECAF's
# z_obs and the number of draws N from above. Returns N draws from the posterior SNR, N(B z + (1 - B) mu0, B).
# Needed to put the normal priors on the same footing as the empirical Bayes draws snr_EB.
normal_post_snr <- function(mu0, tau) {
  B <- tau^2 / (tau^2 + 1); rnorm(N, B * z_obs + (1 - B) * mu0, sqrt(B))
}
set.seed(2026)
snr <- list(`Empirical Bayes (Cochrane)` = snr_EB,
            `Vague N(0, 10²)`            = normal_post_snr(0, 10),
            `Sceptical N(0, 1²)`         = normal_post_snr(0, 1),
            `Design prior`               = normal_post_snr(0.871 / se, 0.5 / se))
# purrr::imap_dfr() runs the function on each element of the list, with its name, and stacks the rows
imap_dfr(snr, function(s, nm) {
  z2 <- s + rnorm(length(s))                       # simulated same-size replications
  tibble::tibble(`Prior on SNR` = nm,
                 `Posterior HR (95% CrI)` = sprintf("%.2f (%.2f to %.2f)", median(exp(s * se)),
                                                    quantile(exp(s * se), .025), quantile(exp(s * se), .975)),
                 `Type S` = round(mean(sign(s) != sign(z_obs)), 3),
                 `Type M` = round(median(abs(z_obs / s)), 2),
                 Replication = round(mean(z2 < -1.96), 2))
}) |> kable(align = "lcccc")

