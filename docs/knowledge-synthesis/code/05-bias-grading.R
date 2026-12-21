# R code for chapter: 05-bias-grading.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch05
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
suppressPackageStartupMessages({
  library(tidyr)
  library(robvis)
})


## -----------------------------------------------------------------------------
#| label: fig-phrases
#| fig-cap: "Probability assigned to 19 verbal phrases by more than 5000 respondents. The circle is the median, the coloured bar the interquartile range (redder for wider ranges) and the grey bar the 10th to 90th percentiles. Adapted from J. Lopes' visualisation 'The Scale of Chaos' [@lopes2026chaos] for [TidyTuesday, 10 March 2026](https://rfordatascience.github.io/tidytuesday/data/2026/2026-03-10/readme.html), with data from the CAPphrase dataset [@kucharski2026capphrase]."
#| fig-width: 8
#| fig-height: 6
#| fig-alt: "Horizontal interval chart of 19 probability phrases ordered by median. Phrases such as Realistic Possibility, Could Happen, Might Happen and May Happen have very wide ranges, while Almost No Chance and Will Happen are narrow."
phrases <- readr::read_csv("data/ch05/absolute_judgements.csv",  # readr: read a csv file
                           show_col_types = FALSE)

phrase_summary <- phrases |>                   # one row per phrase
  group_by(term) |>
  summarise(q10 = quantile(probability, 0.10), q25 = quantile(probability, 0.25),
            median = median(probability),
            q75 = quantile(probability, 0.75), q90 = quantile(probability, 0.90)) |>
  mutate(iqr = q75 - q25) |>
  arrange(median, q25) |>
  mutate(term = factor(term, levels = term))  # fix the factor order to the sorted order, so phrases are drawn by median

ggplot(phrase_summary, aes(y = term)) +
  geom_linerange(aes(xmin = q10, xmax = q90), linewidth = 3, colour = "grey85") +
  geom_linerange(aes(xmin = q25, xmax = q75, colour = iqr), linewidth = 3) +
  geom_point(aes(x = median), shape = 21, fill = "white", size = 2.2) +
  scale_colour_gradient(low = "#2C4A7E", high = "#C8102E",
                        name = "Interquartile range (percentage points)") +
  scale_x_continuous(breaks = seq(0, 100, 20), labels = function(x) paste0(x, "%")) +
  labs(x = "Probability assigned", y = NULL) +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: fig-bias-stages
#| fig-cap: "Where bias enters a trial, and the main tools that detect it."
#| fig-width: 9
#| fig-height: 2.2
#| fig-alt: "Four boxes in sequence (design, conduct, analysis and reporting), with examples of bias and the relevant tools under each."
stages <- tibble::tibble(                    # tibble: build a small data frame by columns
  x     = 1:4,
  stage = c("Design", "Conduct", "Analysis", "Reporting"),
  what  = c("sequence generation\nallocation concealment",
            "blinding, co-interventions\nlosses to follow-up",
            "not as randomised, p-hacking\nstopping early*",
            "selective outcomes\nnon-publication"),
  tool  = c("RoB 2 domain 1", "RoB 2 domains 2-4",
            "RoB 2 domains 2 and 5\n(*no domain for early stopping)", "RoB 2 domain 5, ROB-ME,\nregisters, funnel plots"))
ggplot(stages) +
  geom_tile(aes(x, 2, fill = stage), width = 0.92, height = 0.9, show.legend = FALSE) +
  geom_text(aes(x, 2.25, label = stage), colour = "white", fontface = "bold", size = 5) +
  geom_text(aes(x, 1.85, label = what), colour = "white", size = 3.3, lineheight = 0.9) +
  geom_text(aes(x, 1.38, label = tool), size = 3.3, lineheight = 0.9) +
  annotate("segment", x = 1:3 + 0.47, xend = 1:3 + 0.53, y = 2, yend = 2,
           arrow = arrow(length = unit(2, "mm"))) +
  scale_fill_manual(values = c("#041E42", "#2C4A7E", "#5B7DB1", "#C8102E")) +
  coord_cartesian(ylim = c(1.2, 2.5)) +
  theme_void()


## -----------------------------------------------------------------------------
#| label: fig-meta-epi
#| fig-cap: "Ratios of odds ratios (with 95% intervals) comparing trials with and without each flaw, from three meta-epidemiological studies. Values below 1 mean that flawed trials report more benefit. Data from @schulz1995 (adapted from its Table 2), @wood2008 and @savovic2012 (95% credible intervals)."
#| fig-width: 8.5
#| fig-height: 5
#| fig-alt: "Forest plot of ratios of odds ratios. Schulz 1995 inadequate concealment 0.59. Wood 2008 subjective outcomes 0.69 and 0.75, objective outcomes 0.91 and 1.01. Savovic 2012 0.89, 0.93 and 0.87."
meta_epi <- tibble::tribble(  # tibble: type a small table row by row (lo, hi = 95% interval)
  ~source,                ~flaw,                                        ~ror, ~lo,  ~hi,
  "Schulz 1995",          "Allocation concealment inadequate",          0.59, 0.48, 0.73,
  "Schulz 1995",          "Allocation concealment unclear",             0.67, 0.60, 0.75,
  "Schulz 1995",          "Not double blind",                           0.83, 0.71, 0.96,
  "Wood 2008",            "Concealment inadequate/unclear, subjective outcomes", 0.69, 0.59, 0.82,
  "Wood 2008",            "Concealment inadequate/unclear, objective outcomes",  0.91, 0.80, 1.03,
  "Wood 2008",            "No blinding, subjective outcomes",           0.75, 0.61, 0.93,
  "Wood 2008",            "No blinding, objective outcomes",            1.01, 0.92, 1.10,
  "Savovi\u0107 2012",    "Sequence generation inadequate/unclear",     0.89, 0.82, 0.96,
  "Savovi\u0107 2012",    "Concealment inadequate/unclear",             0.93, 0.87, 0.99,
  "Savovi\u0107 2012",    "Lack of double blinding",                    0.87, 0.79, 0.96) |>
  mutate(source = factor(source, unique(source)),
         flaw = factor(flaw, rev(unique(flaw))))

ggplot(meta_epi, aes(ror, flaw)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#041E42") +
  facet_grid(source ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1)) +
  labs(x = "Ratio of odds ratios, 95% interval (log scale, below 1 means flawed trials show more benefit)",
       y = NULL) +
  theme(strip.text.y = element_text(angle = 0))


## -----------------------------------------------------------------------------
#| label: fig-sponsor
#| fig-cap: "Association between industry sponsorship and favourable results, with 95% confidence intervals. Data from @lexchin2003 (odds ratio) and @lundh2017 (risk ratios). The two measures are not directly comparable."
#| fig-width: 8
#| fig-height: 2.8
#| fig-alt: "Forest plot. Lexchin 2003 odds ratio 4.05 for outcomes favouring the sponsor. Lundh 2017 risk ratios 1.27 for favourable efficacy results, 1.34 for favourable conclusions and 1.37 with a wide interval for harms."
sponsor <- tibble::tribble(
  ~label,                                                ~est, ~lo,  ~hi,
  "Lexchin 2003, outcome favours sponsor (OR)",          4.05, 2.98, 5.51,
  "Lundh 2017, favourable efficacy results (RR)",        1.27, 1.17, 1.37,
  "Lundh 2017, favourable conclusions (RR)",             1.34, 1.19, 1.51,
  "Lundh 2017, favourable harms results (RR)",           1.37, 0.64, 2.93) |>
  mutate(label = factor(label, rev(label)))
ggplot(sponsor, aes(est, label)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#C8102E") +
  geom_text(aes(label = sprintf("%.2f (%.2f to %.2f)", est, lo, hi)), x = log10(7),  # x in log10 units on a log axis, so labels sit at 7
            hjust = 0, size = 3.3) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.5, 16)) +
  labs(x = "Industry vs other sponsorship, estimate and 95% CI (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: tbl-early-stop-twolook
#| tbl-cap: "Two interim looks worked by hand. The estimate at 100 events is the information-weighted average of the two blocks, and the score is a running sum."
info_1 <- 50 / 4;  info_2 <- 100 / 4               # information after 50 and 100 events
score_1 <- log(0.70) * info_1                       # block 1: RR 0.70 from 50 events
score_2 <- score_1 + log(0.90) * (info_2 - info_1)  # block 2 adds its own score
two_looks <- data.frame(
  Events      = c(50, 100),
  Information = c(info_1, info_2),
  SE          = 1 / sqrt(c(info_1, info_2)),
  Score       = c(score_1, score_2),
  RR          = exp(c(score_1 / info_1, score_2 / info_2)),     # estimate = score / information
  Z           = c(score_1 / sqrt(info_1), score_2 / sqrt(info_2)))
kable(two_looks, digits = 3,
      col.names = c("Events", "Information (events / 4)", "SE of log RR", "Score (cumulative)",
                    "Estimated RR", "Z (= log RR / SE)"))


## -----------------------------------------------------------------------------
#| label: early-stop-fn
# one_sequential_trial(): simulate ONE trial with interim looks.
# Takes  true_rr (the true relative risk), looks (cumulative events at each look)
#        and z_stop (the Z boundary for stopping for benefit).
# Returns a named vector: events at the end, stopped (1 = stopped early, 0 = ran to
#        the end) and rr_hat (estimated RR when the trial ended).
# Needed to see how a stopping rule alone selects trials with exaggerated estimates.
one_sequential_trial <- function(true_rr = 0.80,                  # the truth
                                 looks   = seq(50, 1000, by = 50), # events at each look
                                 z_stop  = -2.96) {                # stopping boundary
  info  <- looks / 4                                   # information at each look
  d_inf <- diff(c(0, info))                            # information added between looks
  score <- cumsum(rnorm(length(looks), log(true_rr) * d_inf, sqrt(d_inf)))  # random walk
  z     <- score / sqrt(info)                          # Z statistic at each look
  k     <- which(z < z_stop)[1]                        # first look crossing the boundary
  stopped <- !is.na(k)
  if (!stopped) k <- length(looks)                     # never crossed: run to the end
  c(events  = looks[k],                                # events when the trial ended
    stopped = stopped,                                 # 1 = stopped early for benefit
    rr_hat  = exp(score[k] / info[k]))                 # estimated RR at that point
}


## -----------------------------------------------------------------------------
#| label: tbl-early-stop-demo
#| tbl-cap: "Five simulated trials with a true RR of 0.80, each with up to 20 interim looks."
set.seed(1)
# replicate() calls the function 5 times; t() turns the result into one row per trial
demo_trials <- t(replicate(5, one_sequential_trial(0.80)))
kable(data.frame(Trial = 1:5, demo_trials[, "events"],
                 ifelse(demo_trials[, "stopped"] == 1, "Yes", "No"),
                 round(demo_trials[, "rr_hat"], 2)),
      col.names = c("Trial", "Events when it ended", "Crossed the boundary",
                    "Estimated RR"))


## -----------------------------------------------------------------------------
#| label: fig-early-stop
#| fig-cap: "Estimated relative risk in 5000 simulated trials with a true RR of 0.80 (dashed line), grouped by when they stopped. The dotted line is the average RR of the trials that ran to 1000 events, the comparator used by @bassler2010. The shaded band is where Bassler's ratio of relative risks (0.71, 95% CI 0.65 to 0.77) would place truncated trials relative to that comparator."
#| fig-width: 8
#| fig-height: 4.2
#| fig-alt: "Box plots of estimated relative risk by stopping group. Trials stopped with fewer than 200 events have estimated RRs around 0.5, well below the true 0.80 and at or below the shaded Bassler band. Later-stopped trials are closer to 0.80, and trials run to completion are slightly above 0.80, at about 0.87."
set.seed(2010)
true_rr <- 0.80
seq_trials <- as.data.frame(t(replicate(5000, one_sequential_trial(true_rr)))) |>  # 5000 rows
  mutate(group = case_when(!stopped ~ "Ran to 1000 events",   # dplyr: if-else for many cases
                           events < 200 ~ "Stopped, < 200 events",
                           events < 500 ~ "Stopped, 200-499 events",
                           TRUE ~ "Stopped, 500+ events"),
         group = factor(group, c("Stopped, < 200 events", "Stopped, 200-499 events",
                                 "Stopped, 500+ events", "Ran to 1000 events")))

# Bassler's comparator: the geometric mean RR of trials that ran to completion
# (average the log RRs, then exponentiate back to the RR scale)
rr_completed <- with(seq_trials, exp(mean(log(rr_hat[!stopped]))))

ggplot(seq_trials, aes(group, rr_hat)) +
  annotate("rect", xmin = -Inf, xmax = Inf,                    # Bassler band
           ymin = 0.65 * rr_completed, ymax = 0.77 * rr_completed,
           fill = "#C8102E", alpha = 0.15) +
  geom_hline(yintercept = true_rr, linetype = "dashed") +
  geom_hline(yintercept = rr_completed, linetype = "dotted") +
  geom_boxplot(outlier.alpha = 0.2, fill = "#B9C6DE") +
  annotate("text", x = 0.5, y = true_rr, label = "true RR 0.80",
           vjust = 1.4, hjust = 0, size = 3.2) +
  annotate("text", x = 0.5, y = rr_completed,
           label = sprintf("completed trials %.2f", rr_completed),
           vjust = -0.6, hjust = 0, size = 3.2) +
  annotate("text", x = 3.5, y = 0.71 * rr_completed,
           label = "Bassler 2010, truncated / completed\n= 0.71 (0.65 to 0.77)",
           size = 3, colour = "#C8102E", lineheight = 0.9) +
  scale_y_log10(breaks = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.2)) +
  labs(x = NULL, y = "Estimated relative risk (log scale)")


## -----------------------------------------------------------------------------
#| label: tbl-early-stop
#| tbl-cap: "Simulated trials grouped by when they stopped. Average (geometric mean) estimated RR, compared with the truth and with trials that ran to completion."
early_gm <- seq_trials |>
  group_by(group) |>
  summarise(n       = n(),
            rr      = exp(mean(log(rr_hat))),          # average estimated RR
            vs_true = rr / true_rr,                    # ratio to the true RR (0.80)
            vs_comp = rr / rr_completed)               # Bassler-style ratio of RRs
early_gm |>
  kable(digits = 2, col.names = c("", "Trials", "Average estimated RR",
                                  "Ratio to true RR", "Ratio to completed trials"))


## -----------------------------------------------------------------------------
#| label: early-stop-pooled
w <- seq_trials$events                                   # weight = information (events / 4)
pooled_vs_true <- exp(sum(w * log(seq_trials$rr_hat / true_rr)) / sum(w))
# print(round(pooled_vs_true, 3))   # pooled ratio to the true RR, quoted in the text below


## -----------------------------------------------------------------------------
#| label: fig-rob2-traffic
#| fig-cap: "RoB 2 judgements for four example trials (robvis example data)."
#| fig-width: 6
#| fig-height: 4
#| out-width: "70%"
# head(data_rob2)   # would show the input format (Study, D1-D5, Overall, Weight) to copy in your own extraction sheet
# robvis: rob_traffic_light() draws one row per study, one coloured circle per domain
rob_traffic_light(data_rob2[1:4, ], tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: fig-rob2-summary
#| fig-cap: "Summary of RoB 2 judgements across the example trials."
#| fig-width: 8
#| fig-height: 3
# robvis: rob_summary() shows, for each domain, the share of studies at each level of risk
rob_summary(data_rob2, tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: fig-robins
#| fig-cap: "ROBINS-I judgements for three example non-randomised studies."
#| fig-width: 6.5
#| fig-height: 3.6
#| out-width: "75%"
# The example data are called data_robins in robvis 0.3.0 (CRAN), data_robins_i in later versions
robins_example <- if (exists("data_robins_i")) data_robins_i else data_robins
rob_traffic_light(robins_example[1:3, ], tool = "ROBINS-I")


## -----------------------------------------------------------------------------
#| label: tbl-stride
#| tbl-cap: "STRIDE primary endpoint. Adapted from Table 2 of @bonaca2025stride. Medians and interquartile ranges (IQR) are observed values. The estimated treatment ratio (ETR) is from the trial's model."
stride_tab <- data.frame(
  ` ` = "Maximum walking distance at week 52, ratio to baseline",
  Semaglutide = "n = 338, median 1.21 (IQR 0.95 to 1.55)",
  Placebo     = "n = 345, median 1.08 (IQR 0.86 to 1.36)",
  `ETR (95% CI)` = "1.13 (1.06 to 1.21)",
  P = "0.0004", check.names = FALSE)
kable(stride_tab)


## -----------------------------------------------------------------------------
#| label: rtm-fn
# one_trial(): simulate ONE two-arm trial with a noisy baseline measurement.
# Takes  n (participants per arm), effect (true treatment effect, m) and
#        bl_error_sd (SD of the baseline measurement error, m).
# Returns a named vector with the follow-up-only, change-score and ANCOVA
#        estimates of the effect, and the baseline imbalance (treated - control).
# Needed to compare how the three analyses respond to chance baseline imbalance.
one_trial <- function(n = 396,             # participants per arm
                      effect = 10,         # TRUE treatment effect on walking distance (m)
                      bl_error_sd = 30) {  # SD of baseline measurement error (m)
  true_bl  <- rnorm(2 * n, mean = 185, sd = 40)       # true walking capacity
  obs_bl   <- true_bl + rnorm(2 * n, sd = bl_error_sd) # baseline = truth + measurement error
  treat    <- rep(0:1, each = n)                      # 0 = control, 1 = treated
  followup <- true_bl + effect * treat +              # follow-up = truth + effect (treated only)
              rnorm(2 * n, sd = 30)                   #             + new measurement error
  change   <- followup - obs_bl                       # change from baseline
  c(followup  = unname(diff(tapply(followup, treat, mean))),   # treated - control, follow-up
    change    = unname(diff(tapply(change, treat, mean))),     # treated - control, change
    ancova    = unname(coef(lm(followup ~ treat + obs_bl))["treat"]),  # ANCOVA estimate
    imbalance = unname(diff(tapply(obs_bl, treat, mean))))     # treated - control baseline
}


## -----------------------------------------------------------------------------
#| label: tbl-rtm-one
#| tbl-cap: "One simulated trial (true effect 10 m). The three estimates of the treatment effect and the chance baseline imbalance, in metres."
set.seed(1)
one_example <- one_trial()
kable(data.frame(Quantity = c("Follow-up only estimate", "Change-from-baseline estimate",
                              "ANCOVA estimate", "Baseline imbalance (treated - control)"),
                 Metres = round(one_example, 1)),
      row.names = FALSE)


## -----------------------------------------------------------------------------
#| label: rtm-sim
set.seed(2027)
sims <- as.data.frame(t(replicate(2000, one_trial())))   # 2000 trials, one row each

# Mean and SD of each estimator across the 2000 trials (truth = 10 m)
sims |>
  summarise(across(c(followup, change, ancova), list(mean = mean, sd = sd))) |>  # dplyr across(): mean and sd of each column
  pivot_longer(everything(), names_to = c("analysis", ".value"), names_sep = "_") |>  # tidyr: one row per analysis
  mutate(analysis = c("Follow-up only", "Change from baseline", "ANCOVA")) |>
  kable(digits = 1, col.names = c("Analysis", "Mean estimate (m)", "SD of estimates (m)"),
        caption = "Mean and standard deviation (SD) of the three estimates across 2000 simulated trials (true effect 10 m).")


## -----------------------------------------------------------------------------
#| label: fig-rtm
#| fig-cap: "Estimated treatment effect against the chance difference in observed baseline means (treated minus control), in 2000 simulated trials with a true effect of 10 m (dashed line). The red line is the least-squares fit in each panel. Follow-up-only estimates rise and change-score estimates fall as the treated arm's baseline rises, while ANCOVA estimates do not depend on it."
#| fig-width: 9
#| fig-height: 3.8
sims |>
  pivot_longer(c(followup, change, ancova), names_to = "analysis", values_to = "estimate") |>
  mutate(analysis = factor(analysis, c("followup", "change", "ancova"),
                           c("Follow-up only", "Change from baseline", "ANCOVA"))) |>
  ggplot(aes(imbalance, estimate)) +
  geom_point(alpha = 0.15, size = 0.8, colour = "#041E42") +
  geom_smooth(method = "lm", se = FALSE, colour = "#C8102E") +   # the slope discussed below
  geom_hline(yintercept = 10, linetype = "dashed") +              # true effect
  facet_wrap(~ analysis) +
  labs(x = "Chance baseline imbalance, treated - control (m)", y = "Estimated effect (m)")


## -----------------------------------------------------------------------------
#| label: rtm-slope
# Slope of each estimator on the baseline imbalance, across the 2000 simulated trials
slopes <- sapply(c(followup = "followup", change = "change", ancova = "ancova"),
                 function(a) unname(coef(lm(sims[[a]] ~ sims$imbalance))[2]))
reliability <- 40^2 / (40^2 + 30^2)   # var(true baseline) / var(observed baseline)

# ANCOVA's coefficient on observed baseline, in one large sample with the same set-up
set.seed(2029)
true_cap <- rnorm(20000, 185, 40)                 # true walking capacity
obs_base <- true_cap + rnorm(20000, sd = 30)      # observed baseline
fol_up   <- true_cap + rnorm(20000, sd = 30)      # follow-up (no treatment)
b_ancova <- unname(coef(lm(fol_up ~ obs_base))[2])

kable(data.frame(
  Quantity = c("Slope, follow-up-only estimate on imbalance",
               "Slope, change-score estimate on imbalance",
               "Slope, ANCOVA estimate on imbalance",
               "Reliability of baseline, 40^2 / (40^2 + 30^2)",
               "ANCOVA coefficient on observed baseline"),
  Value = round(c(slopes, reliability, b_ancova), 2)),
  caption = "Dependence of each estimate on the chance baseline imbalance, compared with the reliability of the baseline measurement.")


## -----------------------------------------------------------------------------
#| label: stride-identity
set.seed(2025)
n <- 396
trial_rtb <- tibble::tibble(
  treat    = rep(0:1, each = n),                          # 0 = placebo, 1 = semaglutide
  true_bl  = rlnorm(2 * n, log(185), 0.4),                # true distance, median 185 m
  baseline = true_bl * exp(rnorm(2 * n, sd = 0.2))) |>    # measured with error
  mutate(week52 = true_bl * exp(log(1.13) * treat + rnorm(2 * n, sd = 0.2)))  # true ratio 1.13

fit_ratio <- lm(log(week52 / baseline) ~ treat + log(baseline), data = trial_rtb)
fit_level <- lm(log(week52)            ~ treat + log(baseline), data = trial_rtb)
kable(data.frame(Outcome = c("log(week 52 / baseline)", "log(week 52)"),
                 rbind(coef(fit_ratio), coef(fit_level))),
      digits = 4, row.names = FALSE,
      col.names = c("Outcome", "Intercept", "Treatment (log ratio)", "log(baseline)"),
      caption = "Coefficients of the two baseline-adjusted regressions on one simulated trial.")


## -----------------------------------------------------------------------------
#| label: missing-sim
set.seed(2028)
n <- 396
trial <- tibble(                                   # dplyr re-exports tibble()
  treat    = rep(0:1, each = n),
  baseline = rnorm(2 * n, 185, 40) + rnorm(2 * n, sd = 30)) |>
  mutate(followup = baseline + 10 * treat + rnorm(2 * n, sd = 35))
fit_full <- coef(lm(followup ~ treat + baseline, data = trial))["treat"]   # ANCOVA, all data

# Extreme scenario: the worst 15% of treated and the best 15% of controls go missing
trial_obs <- trial |>
  mutate(gain = followup - baseline) |>
  group_by(treat) |>
  arrange(if_else(treat == 1, -gain, gain), .by_group = TRUE) |>  # treated: best first; controls: worst first
  slice_head(prop = 0.85) |>                                      # dplyr: keep the first 85% of each arm
  ungroup()
fit_miss <- coef(lm(followup ~ treat + baseline, data = trial_obs))["treat"]
kable(data.frame(Data = c("Complete data (792 participants)",
                          paste0("After selective loss (", nrow(trial_obs), " participants)")),
                 Estimate = round(c(fit_full, fit_miss), 1)),
      col.names = c("Data analysed", "ANCOVA estimate of the effect (m), truth = 10"),
      caption = "Effect of a selective 15% loss per arm on the estimated treatment effect.")


## -----------------------------------------------------------------------------
#| label: missing-ratio
set.seed(2030)
n <- 396
trial_null <- tibble::tibble(
  treat    = rep(0:1, each = n),
  true_bl  = rlnorm(2 * n, log(185), 0.4),                  # true distance, median 185 m
  baseline = true_bl * exp(rnorm(2 * n, sd = 0.25))) |>     # measured with error
  mutate(week52 = true_bl * exp(rnorm(2 * n, sd = 0.25)),   # NO treatment effect
         log_ratio = log(week52 / baseline))
# quantile(trial_null$week52 / trial_null$baseline, c(0.25, 0.75))   # IQR of the ratio, quoted above

etr <- function(d) exp(unname(coef(lm(log(week52) ~ treat + log(baseline), data = d))["treat"]))
trial_null_obs <- trial_null |>
  group_by(treat) |>
  arrange(if_else(treat == 1, -log_ratio, log_ratio), .by_group = TRUE) |>  # treated: best first
  filter(row_number() <= if_else(treat == 1, n - 58L, n - 51L)) |>          # drop STRIDE's losses
  ungroup()
kable(data.frame(c("All 792 participants",
                   paste0("After selective loss (", nrow(trial_null_obs), " participants)")),
                 round(c(etr(trial_null), etr(trial_null_obs)), 2)),
      col.names = c("Data analysed", "Estimated treatment ratio (truth = 1.00)"),
      caption = "Selective loss on the ratio scale, in a simulated trial with no true effect.")


## -----------------------------------------------------------------------------
#| label: fig-stride-rob
#| fig-cap: "An illustrative RoB 2 assessment of STRIDE's primary outcome."
#| fig-width: 5.5
#| fig-height: 2.3
#| out-width: "65%"
stride_rob <- data.frame(
  Study = "STRIDE (2025)",
  D1 = "Low", D2 = "Low", D3 = "High", D4 = "Low", D5 = "Some concerns",
  Overall = "High")
rob_traffic_light(stride_rob, tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: fig-pyramids
#| fig-cap: "On the left, a traditional hierarchy of evidence by study design. On the right, an alternative pyramid, adapted from a post by Darren Dahly [@dahly2017pyramid]. GRADE sits between the two. Design sets the starting point, and the quality of the specific studies decides the rating."
#| fig-width: 10
#| fig-height: 4.2
#| fig-alt: "Two triangles. The left one has seven horizontal bands from expert opinion at the base to systematic reviews and meta-analyses at the apex. The right one has a small blue apex labelled thoughtful, well-conducted studies of any design, above a large red base labelled the other garbage."
levels_trad <- c("Expert opinion",
                 "Case reports and case series", "Case-control studies",
                 "Cohort studies", "Non-randomised controlled trials",
                 "Randomised controlled trials",
                 "Systematic reviews and meta-analyses")
# band(): corners of horizontal band i (1 = bottom) of a pyramid split into n bands.
# Takes i and n. Returns a 4-row data frame of x, y corners (a trapezium) that
# geom_polygon() can fill. Needed to build the traditional pyramid band by band.
# For example, band(1, 7) returns x = -0.50, 0.50, 0.43, -0.43 and y = 0, 0, 0.14, 0.14
band <- function(i, n) {
  y0 <- (i - 1) / n; y1 <- i / n
  data.frame(x = c(-(1 - y0), 1 - y0, 1 - y1, -(1 - y1)) / 2, y = c(y0, y0, y1, y1))
}
trad <- do.call(rbind, lapply(seq_along(levels_trad), function(i)
  cbind(band(i, length(levels_trad)), id = i, panel = "Traditional hierarchy")))
labs_trad <- data.frame(y = (seq_along(levels_trad) - 0.5) / length(levels_trad),
                        label = levels_trad, panel = "Traditional hierarchy") |>
  mutate(x = (1 - y) / 2 + 0.03)      # just right of each band
alt <- rbind(
  data.frame(x = c(-0.5, 0.5, 0.15, -0.15), y = c(0, 0, 0.7, 0.7), id = 1),
  data.frame(x = c(-0.15, 0.15, 0, 0), y = c(0.7, 0.7, 1, 1), id = 2)) |>
  mutate(panel = "An alternative view")
labs_alt <- data.frame(x = 0, y = c(0.3, 0.78),
                       label = c("The other garbage",
                                 "Thoughtful,\nwell-conducted\nstudies of\nany design"),
                       panel = "An alternative view")
pyr <- rbind(trad, alt) |>
  mutate(panel = factor(panel, c("Traditional hierarchy", "An alternative view")),
         fill = case_when(panel == "An alternative view" & id == 1 ~ "#E05A55",
                          panel == "An alternative view" ~ "#87C8F5",
                          TRUE ~ colorRampPalette(c("#C8102E", "#F2C14E", "#5B9B5B",
                                                    "#2C4A7E", "#6A3D9A"))(7)[id]))
ggplot(pyr, aes(x, y)) +
  geom_polygon(aes(group = id, fill = fill), colour = "white") +
  geom_text(data = rbind(labs_trad, labs_alt) |>
              mutate(panel = factor(panel, levels(pyr$panel))),
            aes(label = label, hjust = ifelse(panel == "Traditional hierarchy", 0, 0.5)),
            size = 3.2, lineheight = 0.85, fontface = "bold", colour = "black") +
  scale_fill_identity() +
  facet_wrap(~ panel, scales = "free_x") +
  scale_x_continuous(expand = expansion(add = c(0.02, 0.02))) +
  geom_blank(data = data.frame(x = c(-0.5, 1.3), y = 0, panel = "Traditional hierarchy") |>
               mutate(panel = factor(panel, levels(pyr$panel)))) +
  theme_void() +
  theme(strip.text = element_text(size = 12, face = "bold"))

