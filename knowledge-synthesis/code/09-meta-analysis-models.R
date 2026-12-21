# R code for chapter: 09-meta-analysis-models.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch09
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
ctl <- list(stepadj = 0.5, maxiter = 1000)   # gentler optimiser for iterative tau^2 estimators


## -----------------------------------------------------------------------------
#| label: vote-sim
set.seed(629)
k      <- 33
p0     <- 0.10                                # control risk
rr     <- 0.80                                # true risk ratio
n_arm  <- round(runif(k, 100, 800))           # patients per arm
ev_c   <- rbinom(k, n_arm, p0)
ev_t   <- rbinom(k, n_arm, p0 * rr)

vote <- escalc(measure = "RR", ai = ev_t, n1i = n_arm, ci = ev_c, n2i = n_arm,
               data = data.frame(trial = 1:k, n_arm, ev_t, ev_c))
vote <- summary(vote) |>                      # adds ci.lb, ci.ub and the z test
  mutate(signif = ci.ub < 0)                  # upper limit of log RR below 0, i.e. RR CI entirely below 1
fit_vote <- rma(yi, vi, data = vote, method = "REML")   # REML is explained in @sec-models-tau

n_sig  <- sum(vote$signif)
n_harm <- sum(vote$ci.lb > 0)
# power.prop.test() (base R stats package) gives the power of a two-arm comparison of proportions
power  <- mean(map_lgl(n_arm, \(n) power.prop.test(n = n, p1 = p0, p2 = p0 * rr)$power > 0.8))
n_need <- power.prop.test(p1 = p0, p2 = p0 * rr, power = 0.8)$n   # patients per arm for 80% power

tibble::tibble(
  Approach = c("Vote count", "Vote count", "Point estimates", "Power", "Meta-analysis (random effects)"),
  Quantity = c("Trials significantly favouring treatment", "Trials significantly favouring control",
               "Trials with point estimate favouring treatment", "Trials with 80% power for RR 0.80",
               "Pooled risk ratio (95% CI)"),
  Result   = c(sprintf("%d of %d", n_sig, k), sprintf("%d of %d", n_harm, k),
               sprintf("%d of %d", sum(vote$yi < 0), k), sprintf("%d of %d", round(power * k), k),
               sprintf("%.2f (%.2f to %.2f)", exp(fit_vote$b[1]), exp(fit_vote$ci.lb), exp(fit_vote$ci.ub)))) |>
  kable(align = "llr", caption = "Thirty-three simulated trials (true risk ratio 0.80), summarised by a vote count and by a meta-analysis.")


## -----------------------------------------------------------------------------
#| label: fig-vote
#| fig-cap: "Thirty-three simulated trials of a treatment with a true risk ratio of 0.80. Filled points have a confidence interval that excludes 1. Point size is proportional to trial size, and the largest trials are at the top. The dashed red line is the true risk ratio of 0.80. The diamond is the random-effects pooled estimate."
#| fig-width: 7.5
#| fig-height: 7.5
vote_plot <- vote |>
  mutate(rr = exp(yi), lo = exp(ci.lb), hi = exp(ci.ub),
         trial = reorder(factor(trial), n_arm))
pooled <- with(fit_vote, c(est = exp(b[1]), lo = exp(ci.lb), hi = exp(ci.ub)))

ggplot(vote_plot, aes(y = trial)) +
  geom_vline(xintercept = 1, colour = "grey40") +
  geom_vline(xintercept = rr, colour = "#B22222", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = "grey45") +
  geom_point(aes(x = rr, shape = signif, size = n_arm), colour = "#041E42") +
  annotate("polygon", x = pooled[c("lo", "est", "hi", "est")],
           y = c(-1, -0.4, -1, -1.6), fill = "#E69F00") +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16),
                     labels = c("Not significant", "Significant"), name = NULL) +
  scale_size_area(max_size = 3.5, guide = "none") +
  scale_x_log10(breaks = c(0.25, 0.5, 0.8, 1, 2, 4)) +
  scale_y_discrete(labels = NULL, expand = expansion(add = c(2.2, 0.6))) +
  labs(x = "Risk ratio with 95% CI (log scale), trials ordered by size", y = NULL) +
  theme(legend.position = "top", panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: vote-accumulate
# vote_once() takes a number of trials k, simulates k trials exactly as in vote-sim,
# and returns the % of trials significantly favouring treatment and the width of the
# pooled random-effects 95% CI for the risk ratio. It shows how both change as k grows.
vote_once <- function(k) {
  n  <- round(runif(k, 100, 800))
  et <- rbinom(k, n, p0 * rr)
  ec <- rbinom(k, n, p0)
  d  <- summary(escalc(measure = "RR", ai = et, n1i = n, ci = ec, n2i = n))
  f  <- rma(yi, vi, data = d, method = "REML", control = ctl)   # ctl, gentler optimiser (see text)
  c(pct_sig = 100 * mean(d$ci.ub < 0), width = exp(f$ci.ub) - exp(f$ci.lb))
}
set.seed(633)
vote_acc <- map_dfr(c(33, 66, 132), \(k) {
  r <- replicate(200, vote_once(k))
  tibble::tibble(k = k, pct_sig = mean(r["pct_sig", ]), width = median(r["width", ]))
})
vote_acc |>
  kable(digits = c(0, 0, 2),
        col.names = c("Number of trials", "Trials significant (%, average)",
                      "Width of pooled 95% CI for the RR (median)"),
        caption = "Vote count and meta-analysis as underpowered trials accumulate, 200 simulations at each number of trials (true risk ratio 0.80).")


## -----------------------------------------------------------------------------
#| label: fe-hand
logRR <- c(-0.35, -0.28, -0.41)               # three studies, log risk ratios
se    <- c(0.12, 0.08, 0.15)
w     <- 1 / se^2
theta <- sum(w * logRR) / sum(w)
se_th <- sqrt(1 / sum(w))

fe_check <- rma(yi = logRR, sei = se, method = "EE")   # metafor's "equal effects" model
tibble::tibble(
  Study  = c("1", "2", "3", "Pooled (by hand)", "Pooled (rma)"),
  `log RR (SE)` = c(sprintf("%.3f (%.3f)", logRR, se),
                    sprintf("%.3f (%.3f)", theta, se_th),
                    sprintf("%.3f (%.3f)", fe_check$b[1], fe_check$se)),
  `Weight (%)` = c(sprintf("%.0f", 100 * w / sum(w)), "", ""),
  `Risk ratio` = sprintf("%.2f", exp(c(logRR, theta, fe_check$b[1]))),
  `95% CI` = c(sprintf("%.2f to %.2f", exp(logRR - 1.96 * se), exp(logRR + 1.96 * se)),
               sprintf("%.2f to %.2f", exp(theta - 1.96 * se_th), exp(theta + 1.96 * se_th)),
               sprintf("%.2f to %.2f", exp(fe_check$ci.lb), exp(fe_check$ci.ub)))) |>
  kable(align = "lrrrr",
        caption = "Inverse-variance fixed-effect meta-analysis of three hypothetical studies, by hand and with rma().")


## -----------------------------------------------------------------------------
#| label: bcg-weights
bcg0 <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
               data = dat.bcg)
fe_bcg <- rma(yi, vi, data = bcg0, method = "EE")
re_bcg <- rma(yi, vi, data = bcg0, method = "REML")
f_rr   <- \(m) sprintf("%.2f (%.2f to %.2f)", exp(m$b[1]), exp(m$ci.lb), exp(m$ci.ub))
tibble::tibble(
  Trial = c(paste(dat.bcg$author, dat.bcg$year), "Pooled RR (95% CI)"),
  `Fixed-effect weight (%)`  = c(sprintf("%.1f", weights(fe_bcg)), f_rr(fe_bcg)),
  `Random-effects weight (%)` = c(sprintf("%.1f", weights(re_bcg)), f_rr(re_bcg))) |>
  kable(align = "lrr",
        caption = "Weights and pooled risk ratio for the 13 BCG trials under the fixed-effect and random-effects (REML) models.")


## -----------------------------------------------------------------------------
#| label: reml-vs-dl
fits_dl_reml <- list(DL   = rma(yi, vi, data = bcg0, method = "DL"),
                     REML = rma(yi, vi, data = bcg0, method = "REML"))

imap_dfr(fits_dl_reml, function(f, nm) {
  p <- predict(f, transf = exp)                  # back to the risk ratio scale
  tibble(Estimator = nm,
         tau2  = sprintf("%.3f", f$tau2),
         tau   = sprintf("%.2f", sqrt(f$tau2)),
         I2    = sprintf("%.0f", f$I2),
         pooled = sprintf("%.2f (%.2f to %.2f)", p$pred, p$ci.lb, p$ci.ub),
         pi    = sprintf("%.2f to %.2f", p$pi.lb, p$pi.ub))
}) |>
  kable(col.names = c("τ² estimator", "τ² (log RR scale)", "τ", "I² (%)",
                      "Pooled RR (95% CI)", "95% prediction interval (RR)"),
        caption = "The 13 BCG trials analysed with the DerSimonian-Laird (DL) and REML estimators of τ².")


## -----------------------------------------------------------------------------
#| label: reml-vs-dl-sim
set.seed(2026)
# sim_dl_reml() takes a number of trials k and a true tau^2, simulates one meta-analysis
# with average RR 0.80, fits it with DL and with REML, and returns for each estimator the
# estimated tau^2 and whether the Wald, HKSJ ("knha") and guarded HKSJ ("adhoc") 95% CIs
# contain the true log RR. It is the building block of the simulation table below.
sim_dl_reml <- function(k, tau2) {
  se <- runif(k, 0.1, 0.5)                              # trial standard errors
  yi <- rnorm(k, log(0.8), sqrt(tau2 + se^2))           # observed log RRs
  covers <- \(f) f$ci.lb <= log(0.8) & f$ci.ub >= log(0.8)   # does the CI contain the truth?
  map_dfr(c("DL", "REML"), function(m) {
    f  <- rma(yi, sei = se, method = m, control = ctl)                   # Wald CI (default)
    fk <- rma(yi, sei = se, method = m, test = "knha", control = ctl)    # HKSJ CI
    fa <- rma(yi, sei = se, method = m, test = "adhoc", control = ctl)   # HKSJ, never narrower than Wald
    tibble(method = m, tau2_hat = f$tau2,
           covered = covers(f), covered_hk = covers(fk), covered_adhoc = covers(fa))
  })
}

sim_tau <- expand_grid(k = c(5, 13), tau2 = c(0.05, 0.30)) |>
  mutate(res = map2(k, tau2, \(k, t2) map_dfr(1:1000, \(r) sim_dl_reml(k, t2)))) |>
  unnest(res) |>
  group_by(k, tau2, method) |>
  summarise(mean_tau2 = mean(tau2_hat),
            pct_zero  = 100 * mean(tau2_hat == 0),
            coverage  = 100 * mean(covered),
            cov_hk    = 100 * mean(covered_hk),
            cov_adhoc = 100 * mean(covered_adhoc), .groups = "drop")

sim_tau |>
  kable(digits = c(0, 2, 0, 3, 0, 0, 0, 0),
        col.names = c("Number of trials", "True τ²", "τ² estimator",
                      "Average estimated τ²", "Analyses with τ² = 0 (%)",
                      "Wald 95% CI contains true μ (%)",
                      "HKSJ 95% CI contains true μ (%)",
                      "Guarded HKSJ 95% CI contains true μ (%)"),
        caption = "DL and REML compared in 1000 simulated meta-analyses for each combination of number of trials and true τ². The last two columns are explained in the next section.")
sim_cell <- function(k, t2, m, col) sim_tau[[col]][sim_tau$k == k & sim_tau$tau2 == t2 & sim_tau$method == m]


## -----------------------------------------------------------------------------
#| label: hksj-example
# ci_three() takes a vector of log RRs and their variances, fits REML with each of the
# three interval types, and returns one row per type, so the three can be compared.
ci_three <- function(yi, vi, data_name) {
  fits <- list(Wald = rma(yi, vi, method = "REML", control = ctl),
               HKSJ = rma(yi, vi, method = "REML", test = "knha", control = ctl),
               `Guarded HKSJ` = rma(yi, vi, method = "REML", test = "adhoc", control = ctl))
  imap_dfr(fits, \(f, nm) tibble(
    Data = data_name, Interval = nm,
    k    = f$k,
    Q    = f$QE,
    mult = if (nm == "Wald") qnorm(0.975) else qt(0.975, f$k - 1),  # 1.96 or t(k-1)
    se   = f$se,
    rescale = (f$se / fits$Wald$se)^2,       # 1 for Wald by definition
    ci   = sprintf("%.2f to %.2f", exp(f$ci.lb), exp(f$ci.ub)),
    width = exp(f$ci.ub) - exp(f$ci.lb)))
}
hk_tab <- bind_rows(ci_three(bcg0$yi, bcg0$vi, "13 BCG trials"),
                    ci_three(logRR, se^2, "3 hypothetical studies"))
hk_tab |>
  select(-k) |>
  kable(digits = c(0, 0, 1, 2, 3, 2, 0, 2),
        col.names = c("Data", "Interval", "Cochran's Q", "Multiplier", "SE of pooled log RR",
                      "Rescaling factor", "95% CI (RR)", "Width of 95% CI (RR)"),
        caption = "Wald, HKSJ and guarded HKSJ 95% confidence intervals for the pooled risk ratio (REML), for the 13 BCG trials and the three hypothetical studies.")


## -----------------------------------------------------------------------------
#| label: bcg-het
bcg <- escalc(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
              data = dat.bcg, slab = paste(author, year))
m_bcg  <- rma(yi, vi, data = bcg, method = "REML")
ci_het <- confint(m_bcg)$random                 # Q-profile intervals for tau^2, I^2
pr_bcg <- predict(m_bcg, transf = exp)
# Printing is switched off to keep the page short. Remove the # to see the results.
# print(m_bcg)    # full random-effects summary (estimate, tau^2, I^2, Q test)
# print(ci_het)   # 95% CIs for tau^2, tau, I^2 and H^2
# print(pr_bcg)   # pooled RR with its 95% CI and 95% prediction interval


## -----------------------------------------------------------------------------
#| label: i2-study-size
expand_grid(tau = c(0.03, 0.30), se = c(0.50, 0.10, 0.01)) |>
  mutate(heterogeneity = if_else(tau == 0.03, "Trivial", "Important"),
         true_range = sprintf("%.2f to %.2f", exp(log(0.8) - 1.96 * tau),
                                               exp(log(0.8) + 1.96 * tau)),
         events = round(2 / se^2),                  # var(log RR) is about 2/events per arm
         I2 = 100 * tau^2 / (tau^2 + se^2)) |>
  select(heterogeneity, tau, true_range, se, events, I2) |>
  kable(digits = c(0, 2, 0, 2, 0, 0),
        col.names = c("Heterogeneity", "τ (log RR scale)", "95% of true RRs lie between",
                      "Within-study SE of log RR", "Approx. events per arm", "I² (%)"),
        caption = "The same between-study spread gives very different I² depending on study size. Average risk ratio 0.80 throughout.")


## -----------------------------------------------------------------------------
#| label: bcg-pi-by-hand
mu   <- m_bcg$b[1]                                     # pooled log RR (REML)
s_pi <- sqrt(m_bcg$tau2 + m_bcg$se^2)                  # sqrt(tau^2 + Var(mu hat))
kb   <- m_bcg$k
m_bcg_hk <- rma(yi, vi, data = bcg, method = "REML", test = "knha")
pr_hk    <- predict(m_bcg_hk, transf = exp)
tibble::tibble(
  Method = c("predict() after Wald fit (normal quantile)", "By hand, normal quantile",
             "By hand, t with k-2 df (formula above)", "predict() after HKSJ fit (t with k-1 df)"),
  Multiplier = c(qnorm(0.975), qnorm(0.975), qt(0.975, kb - 2), qt(0.975, kb - 1)),
  `95% prediction interval (RR)` = c(
    sprintf("%.2f to %.2f", pr_bcg$pi.lb, pr_bcg$pi.ub),
    sprintf("%.2f to %.2f", exp(mu - qnorm(0.975) * s_pi), exp(mu + qnorm(0.975) * s_pi)),
    sprintf("%.2f to %.2f", exp(mu - qt(0.975, kb - 2) * s_pi), exp(mu + qt(0.975, kb - 2) * s_pi)),
    sprintf("%.2f to %.2f", pr_hk$pi.lb, pr_hk$pi.ub))) |>
  kable(digits = 2, caption = "The 95% prediction interval for the 13 BCG trials computed four ways.")


## -----------------------------------------------------------------------------
#| label: fig-ci-pi
#| fig-cap: "Width of the 95% confidence interval for the mean and of the 95% prediction interval, as studies are added. Simulated trials have true log risk ratios drawn from N(log 0.5, 0.56²) and within-study standard errors of 0.15 to 0.6. Each point is the median of 500 simulations at that size. The dashed line is the width of the true 95% range of effects."
#| fig-width: 7.5
#| fig-height: 4.2
sim_width <- function(k, tau = 0.56, mu = log(0.5)) {
  se  <- runif(k, 0.15, 0.6)
  yi  <- rnorm(k, mu, tau) + rnorm(k, 0, se)
  fit <- rma(yi, sei = se, method = "REML", test = "knha", control = ctl)
  p   <- predict(fit)
  c(ci = fit$ci.ub - fit$ci.lb, pi = p$pi.ub - p$pi.lb)
}
set.seed(2026)
widths <- map_dfr(c(5, 10, 20, 40, 80), \(k) {
  w <- replicate(500, tryCatch(sim_width(k), error = \(e) c(ci = NA, pi = NA)))
  tibble::tibble(k = k, `Confidence interval for the mean` = median(w["ci", ], na.rm = TRUE),
                 `Prediction interval` = median(w["pi", ], na.rm = TRUE))
}) |>
  pivot_longer(-k, names_to = "interval", values_to = "width")

ggplot(widths, aes(k, width, colour = interval)) +
  geom_hline(yintercept = 2 * 1.96 * 0.56, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_x_log10(breaks = c(5, 10, 20, 40, 80)) +
  scale_colour_manual(values = c("#041E42", "#B22222"), name = NULL) +
  labs(x = "Number of studies (log scale)", y = "Median width of 95% interval (log RR scale)") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: fig-mcid
#| fig-cap: "Five hypothetical risk ratios (95% CI) compared with no effect (RR 1.0) and a minimal clinically important difference (RR 0.85)."
#| fig-width: 8.5
#| fig-height: 3.4
scen <- tibble::tibble(
  id    = LETTERS[1:5],
  label = c("Not significant, important effect unlikely",
            "Not significant, important effect possible",
            "Significant, not clinically important",
            "Significant, important effect possible",
            "Significant and clinically important"),
  lo = c(0.884, 0.712, 0.865, 0.757, 0.609),
  hi = c(1.118, 1.074, 0.989, 0.926, 0.777)) |>
  mutate(est = sqrt(lo * hi), y = factor(id, levels = rev(LETTERS[1:5])))

ggplot(scen, aes(y = y)) +
  geom_vline(xintercept = 1, colour = "#041E42") +
  geom_vline(xintercept = 0.85, colour = "#E69F00", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, colour = "#041E42") +
  geom_point(aes(x = est), size = 2.4, colour = "#B22222") +
  geom_text(aes(x = 1.17, label = label), hjust = 0, size = 3.5) +
  annotate("text", x = 0.84, y = 5.6, label = "MCID", hjust = 1, colour = "#b07800") +
  annotate("text", x = 1.01, y = 5.6, label = "No effect", hjust = 0) +
  scale_x_log10(limits = c(0.58, 2.3), breaks = c(0.6, 0.7, 0.85, 1, 1.15)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(x = "Risk ratio (95% CI), log scale", y = "Scenario") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())


## -----------------------------------------------------------------------------
#| label: heparin-data
heparin <- tibble::tribble(
  ~study,           ~ev_asa, ~n_asa, ~ev_hep, ~n_hep,
  "Theroux 1988",        4,    121,       2,    122,
  "RISC 1990",           7,    189,       3,    210,
  "Cohen 1990",          1,     32,       0,     37,
  "Cohen 1994",          9,    109,       4,    105,
  "Holdright 1994",     40,    131,      42,    154,
  "Gurfinkel 1995",      7,     73,       4,     70)

# escalc() (metafor package) returns yi = log RR or log OR and vi = its variance
# escalc() adds 0.5 to all four cells of a trial with a zero cell (Cohen 1990)
hep_rr <- escalc(measure = "RR", ai = ev_hep, n1i = n_hep, ci = ev_asa, n2i = n_asa,
                 data = heparin, slab = study)
hep_or <- escalc(measure = "OR", ai = ev_hep, n1i = n_hep, ci = ev_asa, n2i = n_asa,
                 data = heparin, slab = study)

heparin |>
  mutate(Aspirin = sprintf("%d/%d (%.1f%%)", ev_asa, n_asa, 100 * ev_asa / n_asa),
         `Aspirin + heparin` = sprintf("%d/%d (%.1f%%)", ev_hep, n_hep, 100 * ev_hep / n_hep)) |>
  select(Trial = study, `Aspirin, events/patients (%)` = Aspirin,
         `Aspirin + heparin, events/patients (%)` = `Aspirin + heparin`) |>
  kable(align = "lrr", caption = "Myocardial infarction or death during treatment in the six heparin trials, from @oler1996.")


## -----------------------------------------------------------------------------
#| label: heparin-reproduce
dl_rr <- rma(yi, vi, data = hep_rr, method = "DL")
dl_or <- rma(yi, vi, data = hep_or, method = "DL")
f_ci  <- \(m) sprintf("%.2f (%.2f to %.2f)", exp(m$b[1]), exp(m$ci.lb), exp(m$ci.ub))
tibble::tibble(Analysis = c("As published", "DerSimonian-Laird, risk ratio",
                            "DerSimonian-Laird, odds ratio"),
               `Summary (95% CI)` = c("0.67 (0.44 to 1.02)", f_ci(dl_rr), f_ci(dl_or))) |>
  kable(caption = "Aspirin plus heparin versus aspirin alone. The published summary compared with DerSimonian-Laird pooling of risk ratios and of odds ratios.")


## -----------------------------------------------------------------------------
#| label: heparin-knha
hep_ci <- map_dfr(c(Wald = "z", HKSJ = "knha", `Guarded HKSJ` = "adhoc"), \(t) {
  f <- rma(yi, vi, data = hep_or, method = "DL", test = t)
  tibble(Q = f$QE, se = f$se,
         ci = sprintf("%.2f to %.2f", exp(f$ci.lb), exp(f$ci.ub)))
}, .id = "Interval") |>
  mutate(rescale = (se / se[1])^2)
hep_ci |>
  kable(digits = c(0, 2, 3, 0, 2),
        col.names = c("Interval", "Cochran's Q (5 df)", "SE of pooled log OR",
                      "95% CI (OR)", "Rescaling factor"),
        caption = "The published DerSimonian-Laird analysis of the heparin trials with three kinds of 95% confidence interval.")


## -----------------------------------------------------------------------------
#| label: heparin-grid
ests <- c("DL", "HE", "PM", "ML", "REML", "EB", "SJ")
fit_one <- function(method, dat) {
  z  <- rma(yi, vi, data = dat, method = method, control = ctl)
  hk <- rma(yi, vi, data = dat, method = method, test = "adhoc", control = ctl)
  pk <- predict(hk, transf = exp)
  tibble::tibble(method, tau2 = z$tau2, est = exp(z$b[1]),
                 wald_lo = exp(z$ci.lb), wald_hi = exp(z$ci.ub),
                 hk_lo = exp(hk$ci.lb), hk_hi = exp(hk$ci.ub),
                 pi_lo = pk$pi.lb, pi_hi = pk$pi.ub)
}
grid <- bind_rows(
  map_dfr(ests, fit_one, dat = hep_or) |> mutate(scale = "Odds ratio"),
  map_dfr(ests, fit_one, dat = hep_rr) |> mutate(scale = "Risk ratio"))
g <- \(m, s = "Odds ratio") filter(grid, method == m, scale == s)
# print(grid)     # one row per estimator and scale, the numbers plotted in @fig-heparin-choices


## -----------------------------------------------------------------------------
#| label: fig-heparin-choices
#| fig-cap: "The heparin meta-analysis repeated with seven estimators of τ², on the odds ratio and risk ratio scales. The thick bar is the Wald 95% CI, the thin bar the HKSJ 95% CI (never narrower than Wald), and the red bar the 95% prediction interval. When τ² is 0 the prediction interval equals the HKSJ interval. Labels give the estimated τ²."
#| fig-width: 8.5
#| fig-height: 5
grid |>
  mutate(method = factor(method, levels = rev(ests))) |>
  ggplot(aes(y = method)) +
  geom_vline(xintercept = 1, colour = "grey40") +
  geom_errorbarh(aes(xmin = pi_lo, xmax = pi_hi), height = 0, colour = "#B22222",
                 linewidth = 0.6, position = position_nudge(y = -0.25)) +
  geom_errorbarh(aes(xmin = hk_lo, xmax = hk_hi), height = 0, colour = "#041E42",
                 linewidth = 0.5) +
  geom_errorbarh(aes(xmin = wald_lo, xmax = wald_hi), height = 0, colour = "#041E42",
                 linewidth = 2.2) +
  geom_point(aes(x = est), shape = 21, fill = "#E69F00", size = 2.5) +
  geom_text(aes(x = 4.2, label = sprintf("tau^2 == '%.3f'", tau2)), parse = TRUE,
            hjust = 1, size = 3.2) +
  facet_wrap(~ scale) +
  scale_x_log10(limits = c(0.25, 4.2), breaks = c(0.25, 0.5, 1, 2)) +
  labs(x = "Summary (aspirin + heparin vs aspirin), log scale",
       y = "Estimator of the between-study variance")


## -----------------------------------------------------------------------------
#| label: heparin-mh-peto
iv   <- rma(yi, vi, data = hep_or, method = "EE")
mh   <- rma.mh(measure = "OR", ai = ev_hep, n1i = n_hep, ci = ev_asa, n2i = n_asa, data = heparin)
peto <- rma.peto(ai = ev_hep, n1i = n_hep, ci = ev_asa, n2i = n_asa, data = heparin)
tibble::tibble(Method = c("Inverse variance (0.5 added to Cohen 1990)", "Mantel-Haenszel", "Peto"),
               `Odds ratio (95% CI)` = c(f_ci(iv), f_ci(mh), f_ci(peto))) |>
  kable(caption = "Fixed-effect odds ratio (aspirin + heparin vs aspirin) for the heparin trials, three ways.")


## -----------------------------------------------------------------------------
#| label: simpson-toy
toy <- tibble::tibble(trial = c("A (high risk, 4:1 allocation)", "B (low risk, 1:4 allocation)"),
                      ev_t = c(160, 8), n_t = c(400, 100), ev_c = c(50, 40), n_c = c(100, 400))
toy_or <- escalc(measure = "OR", ai = ev_t, n1i = n_t, ci = ev_c, n2i = n_c, data = toy)
odds   <- \(e, n) e / (n - e)
added  <- with(toy, odds(sum(ev_t), sum(n_t)) / odds(sum(ev_c), sum(n_c)))
mh_toy <- rma.mh(measure = "OR", ai = ev_t, n1i = n_t, ci = ev_c, n2i = n_c, data = toy)
pct    <- \(e, n) sprintf("%d/%d (%.0f%%)", e, n, 100 * e / n)
tibble::tibble(
  Analysis = c(toy$trial, "Both trials added into one table", "Mantel-Haenszel, by trial"),
  `Treated, events/patients (%)` = c(with(toy, pct(ev_t, n_t)), with(toy, pct(sum(ev_t), sum(n_t))), ""),
  `Control, events/patients (%)` = c(with(toy, pct(ev_c, n_c)), with(toy, pct(sum(ev_c), sum(n_c))), ""),
  `Odds ratio` = sprintf("%.2f", c(exp(toy_or$yi), added, exp(mh_toy$b[1])))) |>
  kable(align = "lrrr", caption = "Two hypothetical trials analysed separately, added into one table, and pooled by Mantel-Haenszel.")

