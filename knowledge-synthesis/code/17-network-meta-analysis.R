# R code for chapter: 17-network-meta-analysis.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch17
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
  library(readr)
  library(lme4)
})


## -----------------------------------------------------------------------------
#| label: plato-data
plato <- tibble::tibble(
  Region = c("US", "Eastern Europe", "Western Europe", "Asia", "Latin America", "Other"),
  tic_O = c(84, 299, 240, 90, 91, 60),   tic_N = c(707, 3820, 2725, 819, 621, 641),
  clo_O = c(67, 394, 281, 114, 104, 54), clo_N = c(706, 3825, 2704, 812, 615, 628)) |>
  mutate(yi  = log((tic_O / tic_N) / (clo_O / clo_N)),                # log RR, ticagrelor vs clopidogrel
         sei = sqrt(1 / tic_O - 1 / tic_N + 1 / clo_O - 1 / clo_N))   # its large-sample SE
# metafor: rma.mh() pools 2x2 tables by Mantel-Haenszel (complete pooling)
pool_mh <- rma.mh(measure = "RR", ai = tic_O, n1i = tic_N, ci = clo_O, n2i = clo_N, data = plato)
# fmt3(): takes a vector (estimate, lower, upper) and returns "est (lo to hi)" to 2 decimals,
# so that estimates and intervals print the same way throughout the chapter
fmt3 <- \(x) sprintf("%.2f (%.2f to %.2f)", x[1], x[2], x[3])
# print(plato)     # regional counts, log RR and SE, shown as risk ratios in @fig-plato
# print(pool_mh)   # Mantel-Haenszel summary, quoted in the first bullet below


## -----------------------------------------------------------------------------
#| label: plato-bayes
# nn_grid(): Bayesian normal-normal random-effects model by grid approximation.
# Takes estimates yi and standard errors sei, the prior SDs for mu (normal) and tau (half-normal),
# the grid size and the number of draws. Returns a list of posterior draws of mu, tau, the true
# effect in a new region (new) and a matrix of each region's true effect (theta, one column per
# region). We need it because metafor gives no posterior, and a grid makes each step visible.
nn_grid <- function(yi, sei, mu_sd = 1, tau_sd = 0.5, grid = 300, n_draws = 40000) {
  # expand.grid(): every combination of the candidate mu and tau values
  g  <- expand.grid(mu = seq(-1.5, 1.5, length.out = grid), tau = seq(0, 1.5, length.out = grid))
  lp <- dnorm(g$mu, 0, mu_sd, log = TRUE) + dnorm(g$tau, 0, tau_sd, log = TRUE)   # log prior
  for (i in seq_along(yi)) lp <- lp + dnorm(yi[i], g$mu, sqrt(sei[i]^2 + g$tau^2), log = TRUE)
  s <- g[sample(nrow(g), n_draws, replace = TRUE, prob = exp(lp - max(lp))), ]
  s$mu  <- s$mu + runif(n_draws, -1.5, 1.5) / (grid - 1)          # jitter within a grid cell
  s$tau <- abs(s$tau + runif(n_draws, -0.75, 0.75) / (grid - 1))
  # each region's true effect, given mu and tau (normal-normal conditional posterior)
  theta <- sapply(seq_along(yi), \(j) {
    w <- s$tau^2 / (s$tau^2 + sei[j]^2)                             # lambda_j, weight on own data
    rnorm(n_draws, w * yi[j] + (1 - w) * s$mu, sqrt(w) * sei[j])
  })
  list(mu = s$mu, tau = s$tau, new = rnorm(n_draws, s$mu, s$tau), theta = theta)
}
set.seed(629)
pp <- nn_grid(plato$yi, plato$sei)
# q3(): takes draws on the log scale, returns the median and 95% CrI as ratios
q3 <- \(x) exp(quantile(x, c(0.5, 0.025, 0.975)))
# q3(pp$mu); q3(pp$new)   # overall RR and prediction for a new region, quoted below the figure


## -----------------------------------------------------------------------------
#| label: plato-brms
#| eval: false
# library(brms)                               # the same model by MCMC
# priors <- c(prior(normal(0, 1), class = Intercept), prior(normal(0, 0.5), class = sd))
# fit_plato <- brm(yi | se(sei) ~ 1 + (1 | Region), data = plato, prior = priors,
#                  chains = 4, iter = 4000, seed = 629, control = list(adapt_delta = 0.99))
# # summary(fit_plato)   # Intercept = mu (log RR), sd(Intercept) = tau


## -----------------------------------------------------------------------------
#| label: fig-plato
#| fig-cap: "PLATO by region. Observed risk ratios with 95% CIs (no pooling), Bayesian partially pooled estimates with 95% CrIs, and overall estimates under complete pooling, partial pooling, and for a new region."
#| fig-width: 9
#| fig-height: 5
fp <- bind_rows(
  plato |> transmute(Region, Analysis = "Observed (no pooling)",
                     est = exp(yi), lo = exp(yi - 1.96 * sei), hi = exp(yi + 1.96 * sei)),
  map_dfr(seq_len(nrow(plato)), \(j) {          # purrr: apply to each region, stack the rows
    q <- q3(pp$theta[, j])
    tibble::tibble(Region = plato$Region[j], Analysis = "Partial pooling (Bayesian)",
                   est = q[1], lo = q[2], hi = q[3]) }),
  tibble::tibble(Region = "Overall",
                 Analysis = c("Complete pooling", "Partial pooling (Bayesian)", "Prediction, new region"),
                 est = c(exp(pool_mh$b), q3(pp$mu)[1], q3(pp$new)[1]),
                 lo  = c(exp(pool_mh$ci.lb), q3(pp$mu)[2], q3(pp$new)[2]),
                 hi  = c(exp(pool_mh$ci.ub), q3(pp$mu)[3], q3(pp$new)[3]))) |>
  mutate(Region = factor(Region, levels = rev(c(plato$Region, "Overall"))),
         Analysis = factor(Analysis, levels = c("Observed (no pooling)", "Partial pooling (Bayesian)",
                                                "Complete pooling", "Prediction, new region")))
ggplot(fp, aes(est, Region, colour = Analysis, shape = Analysis)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6)) +
  scale_x_log10(breaks = c(0.5, 0.7, 0.85, 1, 1.25, 1.5, 2)) +
  scale_colour_manual(values = c("#041E42", "#B22222", "grey45", "#E69F00"), name = NULL) +
  scale_shape_manual(values = c(16, 15, 17, 18), name = NULL) +
  labs(x = "Risk ratio, ticagrelor vs clopidogrel (log scale)", y = NULL) +
  guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2)) +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: tbl-tc4
#| tbl-cap: "TC4, posterior risk ratio for the primary outcome (ticagrelor vs clopidogrel, events 50/450 vs 64/555) under each prior, with probabilities of meaningful benefit (RR < 0.9), practical equivalence (0.9 to 1.1) and meaningful harm (RR > 1.1), as published [@kutcher2025tc4]."
tibble::tribble(
  ~Prior,                    ~`RR (95% CrI)`,       ~`P(benefit)`, ~`P(equivalence)`, ~`P(harm)`,
  "Vague",                   "0.95 (0.67 to 1.35)", "37%", "42%", "21%",
  "Focused (primary)",       "1.12 (0.91 to 1.39)", "2%",  "41%", "57%",
  "Enthusiastic",            "0.85 (0.78 to 0.93)", "89%", "11%", "0%",
  "Modified enthusiastic",   "1.03 (0.73 to 1.44)", "22%", "35%", "43%",
  "Summary (earlier NMA)",   "0.99 (0.69 to 1.38)", "30%", "44%", "26%") |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: tbl-tc4-priors
#| tbl-cap: "The five TC4 priors for MACE as published (risk ratio, ticagrelor vs clopidogrel, with 95% prior interval), with the source of each, and the prediction for a new PLATO region computed in this chapter."
tc4_priors <- tibble::tribble(
  ~Prior,                  ~Source,                                                        ~`Prior RR (95% interval)`,
  "Vague",                 "Student t, 3 degrees of freedom, scale 5, centred on no effect (RR 1)", "very wide",
  "Focused (primary)",     "PLATO patients in North America (1,814 patients)",              "1.25 (0.93 to 1.67)",
  "Enthusiastic",          "All of PLATO, regions assumed identical",                       "0.84 (0.77 to 0.92)",
  "Modified enthusiastic", "All of PLATO, through an earlier hierarchical model of its regions", "0.84 (0.57 to 1.11)",
  "Summary (earlier NMA)", "Bayesian NMA of 17 earlier trials (57,814 patients), before TC4", "0.95 (0.81 to 1.14)")
tc4_priors |>
  add_row(Prior = "For comparison, new PLATO region",
          Source = "Prediction `pp$new` from the grid model of this chapter",
          `Prior RR (95% interval)` = fmt3(q3(pp$new))) |>
  kable(align = "llc")


## -----------------------------------------------------------------------------
#| label: tc4-by-hand
# se95(): takes the limits of a 95% interval for a ratio, returns the SE of the log ratio
se95 <- \(lo, hi) (log(hi) - log(lo)) / (2 * 1.96)
tc4_data <- c(est = log(0.95), se = se95(0.67, 1.35))   # TC4 with a vague prior, i.e. the data
focused  <- c(est = log(1.25), se = se95(0.93, 1.67))   # PLATO North America, the focused prior
w_prior  <- 1 / focused["se"]^2; w_data <- 1 / tc4_data["se"]^2   # precisions
post_m   <- (w_prior * focused["est"] + w_data * tc4_data["est"]) / (w_prior + w_data)
post_se  <- 1 / sqrt(w_prior + w_data)
tibble::tibble(
  Quantity = c("TC4 data (vague-prior posterior)", "Focused prior", "Posterior, by hand",
               "Posterior, as published"),
  `RR (95% interval)` = c(fmt3(exp(tc4_data["est"] + c(0, -1.96, 1.96) * tc4_data["se"])),
                          fmt3(exp(focused["est"] + c(0, -1.96, 1.96) * focused["se"])),
                          fmt3(exp(post_m + c(0, -1.96, 1.96) * post_se)), "1.12 (0.91 to 1.39)"),
  `Weight in the posterior` = c(sprintf("%.0f%%", 100 * w_data / (w_prior + w_data)),
                                sprintf("%.0f%%", 100 * w_prior / (w_prior + w_data)), "", "")) |>
  kable(align = "lcc", caption = "TC4, focused-prior posterior reproduced by precision weighting (log RR scale, shown as RRs).")


## -----------------------------------------------------------------------------
#| label: fig-dapt-direct
#| fig-cap: "Direct evidence only. Bayesian pairwise meta-analyses of the head-to-head trials (posterior median hazard ratio for MACE and 95% CrI, T = ticagrelor, P = prasugrel, C = clopidogrel)."
#| fig-width: 7.5
#| fig-height: 3.2
dp <- read_csv("data/ch17/direct_pairwise.csv", show_col_types = FALSE)   # readr: read a csv file
dp |>
  mutate(label = factor(sprintf("%s (%d RCTs, %s patients)", comparison, trials, format(patients, big.mark = ",")),
                        levels = rev(sprintf("%s (%d RCTs, %s patients)", comparison, trials,
                                             format(patients, big.mark = ","))))) |>
  ggplot(aes(median_HR, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo95_HR, xmax = hi95_HR), colour = "#041E42") +
  geom_text(aes(label = sprintf("%.2f (%.2f to %.2f)", median_HR, lo95_HR, hi95_HR)), vjust = -1, size = 3.5) +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.1, 1.2)) +
  labs(x = "Hazard ratio for MACE (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: bucher
# se_ci(): takes the lower and upper limits of a 95% interval for a ratio, returns the SE of the
# log ratio. Needed because the pairwise results are reported as intervals, not SEs.
se_ci <- \(lo, hi) (log(hi) - log(lo)) / (2 * 1.96)
d_tc <- filter(dp, comparison == "T vs C"); d_pc <- filter(dp, comparison == "P vs C")
d_pt <- filter(dp, comparison == "P vs T")
ind  <- log(d_pc$median_HR) - log(d_tc$median_HR)               # indirect log HR, P vs T
se_ind <- sqrt(se_ci(d_pc$lo95_HR, d_pc$hi95_HR)^2 + se_ci(d_tc$lo95_HR, d_tc$hi95_HR)^2)
tibble::tibble(
  `P vs T estimate` = c("Direct (5 head-to-head trials)", "Indirect through clopidogrel (by hand)"),
  `HR (95% CrI, approximate for indirect)` = c(fmt3(c(d_pt$median_HR, d_pt$lo95_HR, d_pt$hi95_HR)),
                          fmt3(exp(ind + c(0, -1.96, 1.96) * se_ind))),
  `Ratio of upper to lower limit` = sprintf("%.2f", c(d_pt$hi95_HR / d_pt$lo95_HR,
                                                     exp(2 * 1.96 * se_ind)))) |>
  kable(align = "lcc", caption = "Prasugrel vs ticagrelor for MACE, direct and indirect (Bucher) estimates.")


## -----------------------------------------------------------------------------
#| label: combine-by-hand
se_dir <- se_ci(d_pt$lo95_HR, d_pt$hi95_HR)            # SE of the direct log HR, P vs T
est_pt <- c(Direct = log(d_pt$median_HR), Indirect = ind)
w_pt   <- 1 / c(se_dir, se_ind)^2                       # inverse-variance weights
comb   <- sum(w_pt * est_pt) / sum(w_pt); se_comb <- 1 / sqrt(sum(w_pt))
tibble::tibble(
  `P vs T estimate` = c("Direct", "Indirect", "Combined by inverse variance"),
  `SE (log HR)` = sprintf("%.3f", c(se_dir, se_ind, se_comb)),
  Weight = c(sprintf("%.0f%%", 100 * w_pt / sum(w_pt)), "100%"),
  `HR (95% interval)` = c(fmt3(exp(est_pt[1] + c(0, -1.96, 1.96) * se_dir)),
                          fmt3(exp(est_pt[2] + c(0, -1.96, 1.96) * se_ind)),
                          fmt3(exp(comb + c(0, -1.96, 1.96) * se_comb)))) |>
  kable(align = "lccc", caption = "Prasugrel vs ticagrelor for MACE, direct and indirect estimates pooled by hand.")


## -----------------------------------------------------------------------------
#| label: dapt-data
mace  <- read_csv("data/ch17/input_mace.csv", show_col_types = FALSE)
bleed <- read_csv("data/ch17/input_bleed.csv", show_col_types = FALSE)
mace |> filter(study %in% c("PLATO", "TRITON-TIMI 38", "ISAR-REACT 5")) |>   # one row per trial arm
  transmute(Trial = study, Drug = treat, `MACE events` = r, Patients = n, `Follow-up (years)` = time_yr,
         `PCI trial` = ifelse(pci_only, "Yes", "No")) |>
  kable(align = "lcrrcc", caption = "Arm-level MACE data for three of the 20 trials (C = clopidogrel, T = ticagrelor, P = prasugrel).")


## -----------------------------------------------------------------------------
#| label: fig-network
#| fig-cap: "The DAPT network. Nodes are sized by patients randomised and edges by number of trials."
#| fig-width: 7
#| fig-height: 4.5
drug_names <- c(C = "Clopidogrel", T = "Ticagrelor", P = "Prasugrel")
comps <- mace |>                                  # one row per trial, with its comparison and size
  summarise(.by = study, comp = paste(sort(unique(treat), decreasing = TRUE), collapse = " vs "), N = sum(n)) |>
  mutate(comp = recode(comp, "T vs P" = "P vs T"))   # dplyr: rename one value
nodes <- tibble::tibble(drug = c("Prasugrel", "Clopidogrel", "Ticagrelor"), x = c(0, 1, -1), y = c(1, -0.4, -0.4)) |>
  left_join(mace |> summarise(.by = treat, n = sum(n)) |> mutate(drug = drug_names[treat]), by = "drug")
edges <- tibble::tibble(from = c("Prasugrel", "Prasugrel", "Ticagrelor"),
                        to = c("Clopidogrel", "Ticagrelor", "Clopidogrel"), comp = c("P vs C", "P vs T", "T vs C")) |>
  left_join(comps |> summarise(.by = comp, trials = n(), N = sum(N)), by = "comp") |>
  left_join(select(nodes, from = drug, x1 = x, y1 = y), by = "from") |>   # coordinates of each end
  left_join(select(nodes, to = drug, x2 = x, y2 = y), by = "to")
ggplot() +
  geom_segment(data = edges, aes(x1, y1, xend = x2, yend = y2, linewidth = trials), colour = "grey70") +
  geom_label(data = edges, aes((x1 + x2) / 2, (y1 + y2) / 2,
                               label = paste0(trials, " RCTs\n", format(N, big.mark = ","), " pts")),
             size = 3.5, label.size = 0, lineheight = 0.9) +
  geom_point(data = nodes, aes(x, y, size = n), shape = 21, fill = "#E69F00", colour = "#041E42") +
  geom_text(data = nodes, aes(x, y + ifelse(y > 0, 0.32, -0.32),
                              label = paste0(drug, "\nn = ", format(n, big.mark = ","))),
            fontface = "bold", size = 3.8, lineheight = 0.9) +
  scale_linewidth(range = c(2, 6), guide = "none") +
  scale_size_area(max_size = 20, guide = "none") +   # node area proportional to patients
  coord_cartesian(xlim = c(-1.5, 1.5), ylim = c(-0.95, 1.45)) +
  theme_void()


## -----------------------------------------------------------------------------
#| label: tbl-transitivity
#| tbl-cap: "Candidate effect modifiers by comparison (MACE network). Non-PCI trials are TREAT and TRILOGY ACS."
mace |>
  summarise(.by = study, time_yr = first(time_yr), pci_only = first(pci_only)) |>   # one row per trial
  left_join(select(comps, study, comp, N), by = "study") |>
  summarise(.by = comp, Trials = n(), Patients = format(sum(N), big.mark = ","),
            `Follow-up, months (range)` = ifelse(min(time_yr) == max(time_yr), sprintf("%g (all)", 12 * min(time_yr)),
                                                 sprintf("%g to %g", 12 * min(time_yr), 12 * max(time_yr))),
            `Non-PCI trials` = ifelse(any(!pci_only), paste(study[!pci_only], collapse = ", "), "None")) |>
  arrange(match(comp, c("T vs C", "P vs C", "P vs T"))) |>
  rename(Comparison = comp) |>
  kable(align = "lcccl")


## -----------------------------------------------------------------------------
#| label: nodesplit-by-hand
d_dir   <- log(d_pt$median_HR)                       # direct log HR, P vs T (se_dir from combine-by-hand)
incons  <- d_dir - ind                               # log of (direct HR / indirect HR)
se_inc  <- sqrt(se_dir^2 + se_ind^2)                 # independent sources, so variances add
p_inc   <- 2 * pnorm(-abs(incons / se_inc))          # two-sided P value for no inconsistency
# print(fmt3(exp(incons + c(0, -1.96, 1.96) * se_inc)))   # ratio and 95% interval, compared below


## -----------------------------------------------------------------------------
#| label: fig-nodesplit
#| fig-cap: "Node-splitting for prasugrel vs ticagrelor (MACE). Upper panel, direct, indirect and network hazard ratios with 95% CrIs, and the shaded band of practical equivalence (0.90 to 1.11). Lower panel, the ratio of direct to indirect hazard ratios with 95% CrI, where 1 means consistency."
#| fig-width: 7.5
#| fig-height: 4
ns <- read_csv("data/ch17/nodesplit_PT.csv", show_col_types = FALSE) |>
  mutate(estimate = factor(estimate, levels = rev(c("direct", "indirect", "network", "ratio_direct_indirect")),
                           labels = rev(c("Direct (5 P vs T trials)", "Indirect (15 C-controlled trials)",
                                          "Network (all 20 trials)", "Ratio direct / indirect"))),
         panel = ifelse(grepl("Ratio", estimate), "Ratio of HRs, 1 = consistency",
                        "Hazard ratio, prasugrel vs ticagrelor"))
ggplot(ns, aes(median_HR, estimate)) +
  geom_rect(data = tibble::tibble(panel = "Hazard ratio, prasugrel vs ticagrelor"),   # band in upper panel only
            aes(xmin = 0.90, xmax = 1.11, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = "#4393C3", alpha = 0.15) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo95_HR, xmax = hi95_HR, colour = grepl("Ratio", estimate)), show.legend = FALSE) +
  scale_colour_manual(values = c("#041E42", "#B22222")) +
  scale_x_log10(breaks = c(0.6, 0.8, 0.9, 1, 1.11, 1.3)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +   # separate panels, own rows
  labs(x = "Ratio (log scale)", y = NULL) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))


## -----------------------------------------------------------------------------
#| label: brms-nma
#| eval: false
# library(brms)
# eff <- read_csv("data/ch17/switch_effective_counts.csv") |> filter(outcome == "MACE")
# dat <- mace |>                                     # SWITCH-SWEDEHEART enters as effective counts
#   mutate(r = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$r0,
#                        study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$r1, TRUE ~ r),
#          n = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$n0,
#                        study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$n1, TRUE ~ n),
#          treat = factor(treat, levels = c("C", "T", "P")), log_time = log(time_yr),
#          r_cc = ifelse(r == 0, 1, r), n_cc = ifelse(r == 0, n + 1, n))   # continuity correction: add 1 event and 1 patient to
#                                     # zero-event arms (Gasecka, Wu), as in the original analysis.
#                                     # Not strictly needed in a binomial model, these trials carry little information
# priors <- c(prior(normal(-2, 1), class = Intercept), prior(normal(0, 0.5), class = b),
#             prior(normal(0, 0.5), class = sd))
# # r_cc | trials(n_cc): r_cc events out of n_cc patients, binomial likelihood
# fit_re <- brm(r_cc | trials(n_cc) ~ treat + offset(log_time) + (treat | study), data = dat,
#               family = binomial(link = "cloglog"), prior = priors,
#               chains = 4, iter = 4000, warmup = 2000, seed = 20260529)
# fit_fe <- update(fit_re, formula. = ~ treat + offset(log_time) + (1 | study))
# # summary(fit_re)   # b_treatT, b_treatP = log HRs vs clopidogrel, sd(treatT), sd(treatP) = tau_T, tau_P


## -----------------------------------------------------------------------------
#| label: draws
draws <- read_csv("data/ch17/posterior_draws.csv", show_col_types = FALSE) |>
  mutate(logHR_PT = logHR_PC - logHR_TC)
rope_lo <- log(0.90); rope_hi <- log(1.11)
# pct(): takes a probability, returns it as a percentage string ("<1%" for very small values)
pct <- \(p) ifelse(p < 0.005, "<1%", sprintf("%.0f%%", 100 * p))
# summ(): takes posterior draws of a log HR, returns a one-row tibble with the HR (95% CrI), the
# probability of any benefit (HR < 1) and the probabilities of meaningful benefit, practical
# equivalence and harm. Used for every comparison.
summ <- \(x) tibble::tibble(HR = sprintf("%.2f (%.2f to %.2f)", exp(median(x)), exp(quantile(x, 0.025)),
                                         exp(quantile(x, 0.975))),
                            pany = mean(x < 0), pben = mean(x < rope_lo), prope = mean(x >= rope_lo & x <= rope_hi),
                            pharm = mean(x > rope_hi))
long <- draws |>                                   # tidyr: one row per draw and comparison
  pivot_longer(starts_with("logHR"), names_to = "comp", values_to = "lh", names_prefix = "logHR_") |>
  mutate(comp = factor(comp, levels = c("TC", "PC", "PT"), labels = c("T vs C", "P vs C", "P vs T")))
res <- long |> group_by(model, comp) |> reframe(summ(lh))   # dplyr: reframe() allows a multi-column result per group
tau_re <- draws |> filter(model == "MACE_RE")
# print(res)   # all models and comparisons, shown in @tbl-fere and @tbl-nma-main


## -----------------------------------------------------------------------------
#| label: tbl-fere
#| tbl-cap: "Fixed- and random-effects NMA of MACE. Posterior median hazard ratios with 95% CrIs and probabilities of a clinically meaningful benefit (HR < 0.90)."
res |> filter(model %in% c("MACE_FE", "MACE_RE")) |>
  select(model, comp, HR, pben) |>
  pivot_wider(names_from = model, values_from = c(HR, pben)) |>   # tidyr: one column per model
  transmute(Comparison = comp, `Fixed effect, HR (95% CrI)` = HR_MACE_FE, `FE, P(HR < 0.9)` = pct(pben_MACE_FE),
            `Random effects, HR (95% CrI)` = HR_MACE_RE, `RE, P(HR < 0.9)` = pct(pben_MACE_RE)) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: freq-check
eff  <- read_csv("data/ch17/switch_effective_counts.csv", show_col_types = FALSE)
dfq <- mace |>
  mutate(r = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$r0[1],
                       study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$r1[1], TRUE ~ r),
         n = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$n0[1],
                       study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$n1[1], TRUE ~ n),
         isT = as.numeric(treat == "T"), isP = as.numeric(treat == "P"), lt = log(time_yr)) |>
  filter(.by = study, sum(r) > 0)
f_fe <- glm(cbind(r, n - r) ~ 0 + factor(study) + isT + isP + offset(lt),
            family = binomial("cloglog"), data = dfq)
# lme4: glmer() fits a generalised linear mixed model. (0 + isT + isP || study) gives each trial
# its own deviations for T and P, uncorrelated, with SDs tau_T and tau_P. bobyqa is a more robust optimiser.
# glmer() prints "boundary (singular) fit" here: lme4's warning that an SD was estimated at exactly 0.
f_re <- glmer(cbind(r, n - r) ~ 0 + factor(study) + isT + isP + (0 + isT + isP || study) + offset(lt),
              family = binomial("cloglog"), data = dfq, control = glmerControl(optimizer = "bobyqa"))
# lme4: fixef() returns the fixed-effect estimates, VarCorr() the estimated between-trial SDs.
# With ||, VarCorr(f_re)$study holds the SD for isT (tau_T) and $study.1 the SD for isP (tau_P).
# hr_row(): takes a log HR and its SE, returns "HR (95% CI)" as a string for the table
hr_row <- \(b, se) sprintf("%.2f (%.2f to %.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se))
tibble::tibble(
  Model = c("Fixed effect (glm)", "Random effects (glmer, ML)"),
  `T vs C, HR (95% CI)` = c(hr_row(coef(f_fe)["isT"], sqrt(vcov(f_fe)["isT", "isT"])),
                            hr_row(fixef(f_re)["isT"], sqrt(vcov(f_re)["isT", "isT"]))),
  `P vs C, HR (95% CI)` = c(hr_row(coef(f_fe)["isP"], sqrt(vcov(f_fe)["isP", "isP"])),
                            hr_row(fixef(f_re)["isP"], sqrt(vcov(f_re)["isP", "isP"]))),
  `Estimated τ (T, P)` = c("0, 0", paste(sprintf("%.2f", attr(VarCorr(f_re)$study, "stddev")),
                                         sprintf("%.2f", attr(VarCorr(f_re)$study.1, "stddev")), sep = ", "))) |>
  kable(align = "lccc", caption = "Frequentist check of the cloglog NMA for MACE (fixed effect has τ = 0 by assumption).")


## -----------------------------------------------------------------------------
#| label: freq-check-cc
dfq_cc <- mace |>                                        # same data as dfq, but keep all 20 trials
  mutate(r = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$r0[1],
                       study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$r1[1], TRUE ~ r),
         n = case_when(study == "SWITCH-SWEDEHEART" & treat == "T" ~ eff$n0[1],
                       study == "SWITCH-SWEDEHEART" & treat == "P" ~ eff$n1[1], TRUE ~ n),
         n = ifelse(r == 0, n + 1, n), r = ifelse(r == 0, 1, r),   # continuity correction
         isT = as.numeric(treat == "T"), isP = as.numeric(treat == "P"), lt = log(time_yr))
f_fe_cc <- glm(cbind(r, n - r) ~ 0 + factor(study) + isT + isP + offset(lt),
               family = binomial("cloglog"), data = dfq_cc)
tibble::tibble(
  `Zero-event trials` = c("Dropped (18 trials)", "Kept with continuity correction (20 trials)"),
  `T vs C, HR (95% CI)` = c(hr_row(coef(f_fe)["isT"], sqrt(vcov(f_fe)["isT", "isT"])),
                            hr_row(coef(f_fe_cc)["isT"], sqrt(vcov(f_fe_cc)["isT", "isT"]))),
  `P vs C, HR (95% CI)` = c(hr_row(coef(f_fe)["isP"], sqrt(vcov(f_fe)["isP", "isP"])),
                            hr_row(coef(f_fe_cc)["isP"], sqrt(vcov(f_fe_cc)["isP", "isP"])))) |>
  kable(align = "lcc", caption = "Fixed-effect cloglog NMA for MACE, with the two zero-event trials dropped or continuity-corrected.")


## -----------------------------------------------------------------------------
#| label: effective-counts
# adj_to_counts(): takes the control-arm events r0 and size n0, the treated-arm size n1, and an
# adjusted OR with its 95% CI (or, lo, hi). Returns effective counts (r0, n0, r1, n1) whose crude OR
# and SE match the adjusted ones, and the design effect. Needed so that a cluster trial can enter an
# arm-based NMA with its proper estimate and weight.
adj_to_counts <- function(r0, n0, n1, or, lo, hi) {
  p0 <- r0 / n0                                       # observed control-arm risk, kept
  p1 <- p0 / (1 - p0) * or / (1 + p0 / (1 - p0) * or) # treated-arm risk implied by the adjusted OR
  se_adj <- (log(hi) - log(lo)) / (2 * qnorm(0.975))  # SE implied by the adjusted CI
  # crude variance of the log OR: 1/(n p (1 - p)) per arm is 1/a + 1/b of @sec-effects-binary-compute
  # written with risks, so the sum is the usual 1/a + 1/b + 1/c + 1/d
  k <- (1 / (n0 * p0 * (1 - p0)) + 1 / (n1 * p1 * (1 - p1))) / se_adj^2   # crude / adjusted variance
  N0 <- round(k * n0); N1 <- round(k * n1)
  tibble::tibble(r0 = round(N0 * p0), n0 = N0, r1 = round(N1 * p1), n1 = N1, design_effect = 1 / k)
}
sw <- bind_rows(MACE     = adj_to_counts(1113, 9444, 7651, 0.90, 0.77, 1.06),
                Bleeding = adj_to_counts(413, 9444, 7651, 0.80, 0.64, 0.99), .id = "Outcome")
# check: an OR computed from the effective counts should reproduce the adjusted estimate
chk <- map_dfr(seq_len(nrow(sw)), \(i) {
  p <- predict(rma(measure = "OR", ai = sw$r1[i], n1i = sw$n1[i], ci = sw$r0[i], n2i = sw$n0[i],
                   method = "EE"), transf = exp)     # metafor: OR and 95% CI from one 2x2 table
  tibble::tibble(check = fmt3(c(p$pred, p$ci.lb, p$ci.ub)))
})
sw |> mutate(published = c("0.90 (0.77 to 1.06)", "0.80 (0.64 to 0.99)"), check = chk$check) |>
  transmute(Outcome, `Ticagrelor events / patients` = paste(r0, "/", format(n0, big.mark = ",")),
            `Prasugrel events / patients` = paste(r1, "/", format(n1, big.mark = ",")),
            `Design effect` = sprintf("%.1f", design_effect),
            `Published adjusted OR (95% CI)` = published, `OR (95% CI) from effective counts` = check) |>
  kable(align = "lccccc", caption = "SWITCH-SWEDEHEART effective counts (crude arms had 9,444 ticagrelor and 7,651 prasugrel patients).")


## -----------------------------------------------------------------------------
#| label: switch-hr
sens <- read_csv("data/ch17/sensitivity_mace.csv", show_col_types = FALSE)   # SA results, used below and in @tbl-nma-sens
cll <- \(p) log(-log(1 - p))                      # cloglog of a one-year risk
hr_eff <- exp(cll(sw$r1[1] / sw$n1[1]) - cll(sw$r0[1] / sw$n0[1]))   # HR implied by effective counts
odds <- \(r, n) r / (n - r)
or_crude <- odds(848, 7651) / odds(1113, 9444)     # crude MACE OR, prasugrel vs ticagrelor
# print(c(hr_eff, or_crude))   # both quoted in the text below


## -----------------------------------------------------------------------------
#| label: tbl-tc4-design
#| tbl-cap: "TC4, design effect for a range of intracluster correlations (1,005 patients in 14 time clusters)."
m_tc4 <- 1005 / 14                                  # average patients per time cluster
tibble::tibble(`Intracluster correlation` = c(0, 0.001, 0.005, 0.01),
               `Design effect` = sprintf("%.2f", 1 + (m_tc4 - 1) * `Intracluster correlation`),
               `Effective patients` = format(round(1005 / (1 + (m_tc4 - 1) * `Intracluster correlation`)),
                                             big.mark = ",")) |>
  kable(align = "ccc")


## -----------------------------------------------------------------------------
#| label: fig-mace-post
#| fig-cap: "Random-effects NMA, posterior distributions of the hazard ratio for MACE. The grey band shows practical equivalence (0.90 to 1.11)."
#| fig-width: 8
#| fig-height: 4
comp_cols <- c("T vs C" = "#B22222", "P vs C" = "#1F78B4", "P vs T" = "#33A02C")
long |> filter(model == "MACE_RE") |>
  ggplot(aes(exp(lh), colour = comp, fill = comp)) +
  annotate("rect", xmin = 0.90, xmax = 1.11, ymin = 0, ymax = Inf, fill = "grey70", alpha = 0.3) +
  geom_density(alpha = 0.25, linewidth = 1) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = comp_cols, name = NULL) + scale_fill_manual(values = comp_cols, name = NULL) +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.11, 1.25, 1.4)) +
  coord_cartesian(xlim = c(0.65, 1.45)) +            # zoom without dropping draws from the densities
  labs(x = "Hazard ratio for MACE (log scale)", y = "Posterior density") +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-nma-main
#| tbl-cap: "Random-effects NMA, posterior median hazard ratios with 95% CrIs and posterior probabilities of any benefit (HR < 1), clinically meaningful benefit (HR < 0.90), practical equivalence (0.90 to 1.11) and meaningful harm (HR > 1.11). For bleeding, 'benefit' means less bleeding with the first-named drug."
res |> filter(model %in% c("MACE_RE", "Bleeding_RE")) |>
  mutate(Outcome = ifelse(model == "MACE_RE", "MACE", "Major bleeding"), across(c(pany, pben, prope, pharm), pct)) |>
  arrange(desc(Outcome == "MACE")) |>
  transmute(Outcome, Comparison = comp, `HR (95% CrI)` = HR, `P(HR < 1)` = pany, `P(benefit)` = pben,
            `P(equivalence)` = prope, `P(harm)` = pharm) |>
  kable(align = "llccccc")


## -----------------------------------------------------------------------------
#| label: nma-probs
#| include: false
# p_of(): takes a model name, a comparison and a column of res, returns that probability (for inline text)
p_of <- \(m, cmp, col) res[[col]][res$model == m & res$comp == cmp]


## -----------------------------------------------------------------------------
#| label: absolute
# abs_diff(): takes draws of a log HR and a baseline risk p0, returns events prevented per 100
# patients (negative values are extra events). Converts relative into absolute effects.
abs_diff <- \(lh, p0) 100 * (p0 - (1 - (1 - p0)^exp(lh)))
# qs(): takes draws, returns "median (2.5th to 97.5th percentile)" to one decimal
qs <- \(x) sprintf("%.1f (%.1f to %.1f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
lhm <- draws$logHR_PC[draws$model == "MACE_RE"]; lhb <- draws$logHR_PC[draws$model == "Bleeding_RE"]
tibble::tibble(`Prasugrel vs clopidogrel, per 100 patients per year` =
                 c("MACE prevented (baseline 10%)", "Extra major bleeds (baseline 3%)",
                   "Extra major bleeds (baseline 8%, high bleeding risk)"),
               `Median (95% CrI)` = c(qs(abs_diff(lhm, 0.10)), qs(-abs_diff(lhb, 0.03)), qs(-abs_diff(lhb, 0.08)))) |>
  kable(align = "lc", caption = "Absolute effects of prasugrel vs clopidogrel at chosen baseline risks.")


## -----------------------------------------------------------------------------
#| label: tbl-nma-sens
#| tbl-cap: "Pre-specified sensitivity analyses (MACE, random effects). P(equivalence) is the probability that the HR lies between 0.90 and 1.11, and P(benefit) that it is below 0.90. In the SA1 row the effect measure is an odds ratio, not a hazard ratio."
sens <- read_csv("data/ch17/sensitivity_mace.csv", show_col_types = FALSE)
sens |>
  mutate(hr = sprintf("%.2f (%.2f to %.2f)", median_HR, lo95_HR, hi95_HR),
         outcome = sub("Primary \\(cloglog RE\\)", "Primary analysis", outcome),
         outcome = sub(": ", ", ", outcome)) |>   # "SA1: log-OR" becomes "SA1, log-OR"
  select(outcome, comparison, hr, pr_clin_benefit, pr_rope) |>
  pivot_wider(names_from = comparison, values_from = c(hr, pr_clin_benefit, pr_rope)) |>
  transmute(Analysis = outcome, `T vs C, P(equivalence)` = pct(`pr_rope_T vs C`),
            `P vs C, HR (95% CrI)` = `hr_P vs C`, `P vs C, P(benefit)` = pct(`pr_clin_benefit_P vs C`),
            `P vs T, P(benefit)` = pct(`pr_clin_benefit_P vs T`)) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: tbl-recon
#| tbl-cap: "Trials in the 2026 frequentist NMA (JAMA Cardiology) and in the Bayesian NMA used here. SA numbers refer to the sensitivity analyses of @tbl-nma-sens. RoB, risk of bias."
recon <- read_csv("data/ch17/reconciliation.csv", show_col_types = FALSE) |> mutate(Main = sub(" ★", "", Main))
recon |>
  mutate(Note = Note |> tidyr::replace_na("") |>
           gsub("; ", ", ", x = _) |> gsub(" — ", ", ", x = _) |> gsub(": ", ", ", x = _) |>
           sub("DM+MVD", "diabetes and multivessel disease", x = _, fixed = TRUE) |>
           sub("NA subgroup, no benefit", "full trial included, its North American subgroup showed no benefit", x = _) |>
           sub("no COI", "no conflicts of interest", x = _) |>
           sub("excluded PCI-only SA", "excluded from SA2 (PCI only)", x = _)) |>
  transmute(Trial, Comparison, N = format(N, big.mark = ","), `Follow-up` = Followup,
            `JAMA Cardiol 2026` = JAMA26, `Bayesian NMA` = Main, Note) |>
  kable()


## -----------------------------------------------------------------------------
#| label: tbl-sucra
#| tbl-cap: "Rankings for MACE from the random-effects posterior (rank 1 = lowest hazard)."
rk <- draws |> filter(model == "MACE_RE") |>
  transmute(draw, Clopidogrel = 0, Ticagrelor = logHR_TC, Prasugrel = logHR_PC) |>
  pivot_longer(-draw, names_to = "drug", values_to = "lh") |>
  mutate(.by = draw, rank = rank(lh))               # rank the three drugs within each draw
rank_tab <- rk |> summarise(.by = drug, `P(best)` = mean(rank == 1), `Mean rank` = mean(rank),
                            SUCRA = (3 - mean(rank)) / 2) |> arrange(`Mean rank`)
rank_tab |> mutate(`P(best)` = pct(`P(best)`)) |>
  kable(digits = 2, col.names = c("Treatment", "P(best)", "Mean rank", "SUCRA"))


## -----------------------------------------------------------------------------
#| label: tbl-rank-toy
#| tbl-cap: "Toy example. A tiny but very precise advantage (HR about 0.98 vs a reference) gives a near-certain top rank but no chance of a meaningful benefit."
set.seed(629)
toy <- rnorm(8000, log(0.98), 0.005)               # draws of the log HR, new drug vs reference
tibble::tibble(`HR (95% CrI)` = fmt3(exp(quantile(toy, c(0.5, 0.025, 0.975)))),
               `P(best), i.e. P(HR < 1)` = pct(mean(toy < 0)),
               `P(meaningful benefit, HR < 0.90)` = pct(mean(toy < log(0.90)))) |>
  kable(align = "ccc")

