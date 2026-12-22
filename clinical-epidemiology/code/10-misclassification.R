# R code for chapter: 10-misclassification.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-mis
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


## -----------------------------------------------------------------------------
#| label: packages-mis
#| message: false
library(dplyr)       # data manipulation
library(ggplot2)     # figures
library(knitr)       # kable() tables
library(epiR)        # epi.2by2(), measures of association
library(episensr)    # misclass() and probsens(), quantitative bias analysis


## -----------------------------------------------------------------------------
#| label: fig-mis-cc
#| fig-cap: "The most common misclassification in a case-control study. Arrows show subjects who are recorded in the wrong exposure category. The thick orange arrow is recall bias, unexposed cases who report an exposure."
#| fig-alt: "Two 2 X 2 tables of exposure by case status, the reference population and the study sample. In the study sample thin arrows run in both directions between exposed and unexposed among controls and from exposed to unexposed among cases. A thick orange arrow runs from unexposed to exposed among cases."
#| fig-width: 9
#| fig-height: 4
#| code-fold: true
panels <- c("Reference population (truth)", "Study sample (as recorded)")
cells <- expand.grid(status = 1:2, exposed = 1:2, panel = panels) |>
  mutate(label = paste0(c("Disease", "Healthy")[status], "\n",
                        c("non-exposed", "exposed")[exposed]))
arrows <- tibble(
  panel = panels[2],
  x     = c(0.68, 1.32, 1.68, 2.32),
  from  = c(1.25, 1.75, 1.25, 1.75),
  to    = c(1.75, 1.25, 1.75, 1.25),
  kind  = c("recall", "other", "other", "other"))

ggplot(cells) +
  geom_tile(aes(status, exposed), fill = "#E8EEF6", colour = "white", linewidth = 1.5) +
  geom_text(aes(status, exposed + ifelse(exposed == 2, 0.12, -0.12), label = label),
            size = 4.2, lineheight = 0.95) +
  geom_segment(data = arrows, aes(x, from, xend = x, yend = to, colour = kind, linewidth = kind),
               arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
  facet_wrap(~ factor(panel, panels)) +
  scale_x_continuous(breaks = 1:2, labels = c("Cases", "Controls"), position = "top") +
  scale_y_continuous(breaks = 1:2, labels = c("E-", "E+")) +
  scale_colour_manual(values = c(recall = "#D55E00", other = "black")) +
  scale_linewidth_manual(values = c(recall = 2.4, other = 0.7)) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none", panel.grid = element_blank(), strip.placement = "outside",
        strip.text = element_text(face = "bold"))


## -----------------------------------------------------------------------------
#| label: fig-mis-immortal
#| fig-cap: "Misclassified immortal time, a misclassification bias. The time before the first prescription is untreated, but the analysis counts it as treated."
#| fig-alt: "Two timelines that start at diagnosis. The treated patient has a bar from diagnosis to the event. Its first part, before the first prescription, is coloured orange and labelled misclassified immortal time. The untreated patient has a shorter white bar that ends with an event."
#| fig-width: 9
#| fig-height: 3.6
#| code-fold: true
bars <- tibble(patient = c(2, 2, 1), start = c(0, 4, 0), end = c(4, 6.5, 3.2),
               time = c("Untreated, counted as treated", "Treated", "Untreated"))
ggplot(bars) +
  geom_rect(aes(xmin = start, xmax = end, ymin = patient - 0.14, ymax = patient + 0.14,
                fill = time), colour = "grey30") +
  annotate("segment", x = 0.05, xend = 3.95, y = 2.3, yend = 2.3, colour = "#B34700",
           arrow = arrow(ends = "both", length = unit(0.2, "cm"))) +
  annotate("text", x = 2, y = 2.47, label = "Misclassified immortal time",
           colour = "#B34700", size = 4.2) +
  annotate("point", x = c(0, 0, 4), y = c(2, 1, 2), size = 3) +
  annotate("point", x = c(6.5, 3.2), y = c(2, 1), size = 4, shape = 4, stroke = 1.5) +
  annotate("text", x = c(0, 4, 6.5, 0, 3.2), y = c(1.68, 1.68, 1.68, 0.68, 0.68), size = 3.7,
           lineheight = 0.9,
           label = c("Diagnosis\n(follow-up starts)", "First prescription", "Event",
                     "Diagnosis\n(follow-up starts)", "Event")) +
  scale_y_continuous(breaks = c(1, 2), labels = c("Untreated", "Treated"),
                     limits = c(0.45, 2.6)) +
  scale_x_continuous(expand = expansion(add = 0.8)) +
  scale_fill_manual(values = c("Treated" = "#0072B2", "Untreated" = "white",
                               "Untreated, counted as treated" = "#F0B27A")) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme(legend.position = "bottom", panel.grid = element_blank(), axis.text.x = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-mis-levesque
#| tbl-cap: "Crude rates of starting insulin when the immortal time of statin users is counted as treated or as untreated. Published events and person-years, rates per 100 person-years."
tibble(
  analysis = c("Time-fixed (biased)", "Time-dependent (corrected)"),
  py_statin = c(3221, 1046),        # 2174 person-years move from the statin users ...
  py_none   = c(53446, 55621)) |>   # ... to the non-users
  mutate(rate_statin = 100 * 68 / py_statin,      # the 68 and 1350 events do not move
         rate_none   = 100 * 1350 / py_none) |>
  transmute(Analysis = analysis,
            `Statin users, events / person-years` = paste("68 /", py_statin),
            `Non-users, events / person-years` = paste("1350 /", py_none),
            `Rate, users` = sprintf("%.1f", rate_statin),
            `Rate, non-users` = sprintf("%.1f", rate_none),
            `Rate ratio` = sprintf("%.2f", rate_statin / rate_none)) |>
  kable(align = "lrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-mis-sens
#| tbl-cap: "Example of non-differential misclassification of the exposure, with a sensitivity of 0.7 and a specificity of 1 in both cases and controls"
# observe_exposure() misclassifies the exposure in a case-control table.
# Takes  true_exp, the number truly exposed among cases and among controls
#        n,        the number of cases and of controls
#        se, sp,   the sensitivity and specificity, for cases and for controls
# Returns a data frame with the true and the observed counts.
observe_exposure <- function(true_exp, n, se, sp) {
  observed <- se * true_exp + (1 - sp) * (n - true_exp)   # true positives + false positives
  data.frame(group = c("Cases", "Controls"),
             true_exp, true_unexp = n - true_exp,
             obs_exp = observed, obs_unexp = n - observed)
}
# odds_ratio() takes the exposed and unexposed counts, cases first, and returns
# the odds of exposure in cases divided by the odds in controls.
odds_ratio <- function(exposed, unexposed) {
  (exposed[1] / unexposed[1]) / (exposed[2] / unexposed[2])
}

nondiff <- observe_exposure(true_exp = c(50, 20), n = c(100, 100), se = c(0.7, 0.7), sp = c(1, 1))
or_true <- odds_ratio(nondiff$true_exp, nondiff$true_unexp)
or_obs  <- odds_ratio(nondiff$obs_exp, nondiff$obs_unexp)

tibble(
  Classification = c("True", "True", "Observed", "Observed"),
  Exposure = c("E+", "E-", "E+", "E-"),
  Cases    = c(nondiff$true_exp[1], nondiff$true_unexp[1], nondiff$obs_exp[1], nondiff$obs_unexp[1]),
  Controls = c(nondiff$true_exp[2], nondiff$true_unexp[2], nondiff$obs_exp[2], nondiff$obs_unexp[2]),
  `Odds ratio, calculation` = c("(50/50) / (20/80)", "", "(35/65) / (14/86)", ""),
  `Odds ratio` = c(sprintf("%.1f", or_true), "", sprintf("%.1f", or_obs), "")) |>
  kable(align = "llrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-mis-patterns
#| tbl-cap: "Observed odds ratio for different patterns of exposure misclassification, 100 cases and 100 controls"
# one_pattern() takes a description, the true numbers exposed, and the sensitivity and
# specificity in cases and controls. It returns one row of the table.
one_pattern <- function(pattern, true_exp, se, sp) {
  d <- observe_exposure(true_exp, n = c(100, 100), se, sp)
  tibble(Pattern = pattern,
         `Sensitivity, cases / controls` = paste(se, collapse = " / "),
         `Specificity, cases / controls` = paste(sp, collapse = " / "),
         `True OR` = sprintf("%.1f", odds_ratio(d$true_exp, d$true_unexp)),
         `Observed OR` = sprintf("%.1f", odds_ratio(d$obs_exp, d$obs_unexp)))
}
bind_rows(
  one_pattern("Non-differential, sensitivity only", c(50, 20), c(0.7, 0.7), c(1, 1)),
  one_pattern("Non-differential, both", c(50, 20), c(0.7, 0.7), c(0.9, 0.9)),
  one_pattern("Differential, cases recall better", c(50, 20), c(0.95, 0.7), c(1, 1)),
  one_pattern("Differential, controls recall better", c(50, 20), c(0.5, 0.9), c(1, 1)),
  one_pattern("Differential, cases recall better, no true association",
              c(20, 20), c(0.95, 0.7), c(1, 1)),
  one_pattern("Differential, cases over-report, no true association",
              c(20, 20), c(1, 1), c(0.9, 1))) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: mis-crude
hf_tab <- matrix(c(28, 200,     # with heart failure, cancer and no cancer
                   70, 783),    # without heart failure, cancer and no cancer
                 nrow = 2, byrow = TRUE,
                 dimnames = list(c("Heart failure", "No heart failure"),
                                 c("Cancer", "No cancer")))
hf_tab

crude <- epi.2by2(hf_tab, method = "cohort.count")
crude

# keep the two ratios for the text. ci() takes one of them and returns "estimate (95% CI)"
crude_rr <- crude$massoc.detail$RR.strata.wald
crude_or <- crude$massoc.detail$OR.strata.wald
ci <- function(x) sprintf("%.2f (95%% CI %.2f to %.2f)", x$est, x$lower, x$upper)


## -----------------------------------------------------------------------------
#| label: tbl-mis-hand
#| tbl-cap: "Correction by hand for a sensitivity to detect cancer of 0.9 with heart failure and 0.8 without, and a specificity of 1"
# true_cancers() takes the observed number of cancers, the group size n and the assumed
# sensitivity and specificity. It returns the expected true number of cancers.
true_cancers <- function(observed, n, se, sp) (observed - (1 - sp) * n) / (se - (1 - sp))

n_hf <- 228
n_no <- 853
A <- true_cancers(28, n_hf, se = 0.9, sp = 1)     # heart failure
B <- true_cancers(70, n_no, se = 0.8, sp = 1)     # no heart failure
or_hand <- (A / (n_hf - A)) / (B / (n_no - B))
rr_hand <- (A / n_hf) / (B / n_no)

tibble(Table = c("Observed", "Observed", "Corrected", "Corrected"),
       Group = rep(c("Heart failure", "No heart failure"), 2),
       Cancer = sprintf("%.1f", c(28, 70, A, B)),
       `No cancer` = sprintf("%.1f", c(200, 783, n_hf - A, n_no - B)),
       `Risk (%)` = sprintf("%.1f", 100 * c(28 / n_hf, 70 / n_no, A / n_hf, B / n_no)),
       `Odds ratio` = c(sprintf("%.2f", crude_or$est), "", sprintf("%.2f", or_hand), ""),
       `Risk ratio` = c(sprintf("%.2f", crude_rr$est), "", sprintf("%.2f", rr_hand), "")) |>
  kable(align = "llrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-mis-misclass
#| tbl-cap: "Corrected counts from misclass()"
qba <- misclass(t(hf_tab), type = "outcome", bias_parms = c(0.9, 0.8, 1, 1))
kable(qba$corr_data, digits = 1)


## -----------------------------------------------------------------------------
#| label: tbl-mis-misclass-or
#| tbl-cap: "Corrected measures of association from misclass()"
tibble(Measure = c("Risk ratio", "Odds ratio"),
       Observed = qba$obs_measures[, 1],
       Corrected = qba$adj_measures[, 1]) |>
  kable(digits = 2)


## -----------------------------------------------------------------------------
#| label: tbl-mis-probsens-raw
#| tbl-cap: "Corrected measures returned by probsens(). The systematic rows contain the uncertainty in the bias only, the total rows add the random error."
set.seed(2021)
prob <- probsens(t(hf_tab), type = "outcome", reps = 20000,
                 seca  = list("uniform", c(0.85, 0.95)),
                 seexp = list("uniform", c(0.70, 0.90)),
                 spca  = list("uniform", c(0.99, 1)),
                 spexp = list("uniform", c(0.99, 1)),
                 corr_se = 0.8, corr_sp = 0.8)
adj <- as.data.frame(prob$adj_measures)
rownames(adj) <- c("Risk ratio, systematic", "Risk ratio, total",
                   "Odds ratio, systematic", "Odds ratio, total")
kable(adj, digits = 2, col.names = c("Median", "2.5% limit", "97.5% limit"))


## -----------------------------------------------------------------------------
#| label: tbl-mis-probsens
#| tbl-cap: "Odds ratio for cancer, heart failure versus no heart failure, before and after correction for detection bias. The interval is a 95% CI for the first two rows and a 95% simulation interval for the probabilistic analyses."
# var_logodds() takes the observed cancers, the group size n and a sensitivity (specificity 1).
# It returns the variance of the log odds of the corrected risk (delta method).
var_logodds <- function(observed, n, se) {
  p <- observed / n                 # observed risk
  q <- p / se                       # corrected risk
  (p * (1 - p) / n) / (se * q * (1 - q))^2
}
se_hand <- sqrt(var_logodds(28, n_hf, 0.9) + var_logodds(70, n_no, 0.8))
ci_hand <- exp(log(or_hand) + c(-1, 1) * 1.96 * se_hand)

or_sys <- unlist(adj["Odds ratio, systematic", ])
or_tot <- unlist(adj["Odds ratio, total", ])
above1 <- mean(prob$sim_df$tot_OR > 1)    # proportion of simulated odds ratios above 1

tibble(Analysis = c("Crude", "Simple correction, fixed sensitivities",
                    "Probabilistic, uncertainty in the bias only",
                    "Probabilistic, uncertainty in the bias and random error"),
       `Odds ratio` = sprintf("%.2f", c(crude_or$est, or_hand, or_sys[1], or_tot[1])),
       `95% interval` = c(sprintf("%.2f to %.2f", crude_or$lower, crude_or$upper),
                          sprintf("%.2f to %.2f", ci_hand[1], ci_hand[2]),
                          sprintf("%.2f to %.2f", or_sys[2], or_sys[3]),
                          sprintf("%.2f to %.2f", or_tot[2], or_tot[3])),
       `Simulations above 1` = c("", "", "", sprintf("%.0f%%", 100 * above1))) |>
  kable(align = "lrrr")

