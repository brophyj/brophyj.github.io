# R code for chapter: 08-confounding.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-confounding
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
#| label: packages-confounding
#| message: false
library(dplyr)       # data manipulation
library(tidyr)       # pivot_longer()
library(readr)       # read_csv()
library(ggplot2)     # figures
library(dagitty)     # causal diagrams
library(ggdag)       # drawing of DAGs
library(broom)       # tidy(), regression results as a table
library(epiR)        # epi.2by2(), measures of association
library(sandwich)    # vcovHC(), robust variance
library(ipw)         # ipwpoint(), inverse probability weights
library(EValue)      # evalues.RR(), sensitivity to unmeasured confounding
library(knitr)       # kable() tables

# fmt() takes a number and a number of decimals and returns it as text, 1.50 and not 1.5.
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d, big.mark = ",")
# fmt_ci() takes the two confidence limits and returns the text "lower to upper".
fmt_ci <- function(lower, upper, d = 2) paste(fmt(lower, d), "to", fmt(upper, d))


## -----------------------------------------------------------------------------
#| label: fig-confounding-example
#| fig-cap: "A causal diagram with a confounder. C is a common cause of X and Y and opens the backdoor path X ← C → Y (orange). The random error e is not a confounder, because it causes only Y."
#| fig-alt: "Causal diagram with four circles. An arrow goes from X, the exposure, to Y, the outcome. Two orange arrows go from C, the confounder, to X and to Y. A last arrow goes from e, the random error, to Y."
#| fig-width: 6.5
#| fig-height: 3.8
#| out-width: "70%"
#| code-fold: true
confounder_dag <- dagify(X ~ C, Y ~ X + C + e,
                         coords = list(x = c(X = 1, C = 2, Y = 3, e = 4),
                                       y = c(X = 1, C = 2, Y = 1, e = 2)))
arrows <- as_tibble(tidy_dagitty(confounder_dag))      # one row per arrow
nodes  <- arrows |>
  distinct(name, x, y) |>
  mutate(label = c(C = "Confounder", X = "Exposure", Y = "Outcome", e = "Random error")[name],
         label_y = ifelse(y == 2, y + 0.3, y - 0.3))

ggplot(nodes, aes(x, y)) +
  geom_dag_edges_link(data = filter(arrows, !is.na(xend), name != "C"),
                      aes(x = x, y = y, xend = xend, yend = yend), edge_width = 0.8) +
  geom_dag_edges_link(data = filter(arrows, name == "C"),
                      aes(x = x, y = y, xend = xend, yend = yend),
                      edge_width = 1, edge_colour = "#D55E00") +
  geom_point(shape = 21, fill = "#CFE3F1", size = 13) +
  geom_text(aes(label = name), size = 5) +
  geom_text(aes(y = label_y, label = label), size = 4.4) +
  scale_x_continuous(expand = expansion(add = 0.5)) +
  scale_y_continuous(expand = expansion(add = 0.25)) +
  theme_dag_blank()


## -----------------------------------------------------------------------------
#| label: tbl-confounding-data
#| tbl-cap: "First five simulated individuals. Y0 and Y1 are the potential outcomes without and with the exposure, and Y_obs is the only one that a real study would observe."
set.seed(2017)                                  # makes the random numbers reproducible
n <- 10000
sim <- tibble(
  C  = rbinom(n, 1, 0.4),                       # confounder, 1 = present
  X  = rbinom(n, 1, 0.3 + 0.4 * C),             # exposure, more likely with C
  e  = rnorm(n, mean = 0, sd = sqrt(2)),        # random error, variance 2
  Y0 = 2 * C + e,                               # outcome if unexposed
  Y1 = 1 + 2 * C + e,                           # outcome if exposed
  Y_obs = ifelse(X == 1, Y1, Y0))               # the potential outcome that is observed

sim |> head(5) |> kable(digits = 2)


## -----------------------------------------------------------------------------
#| label: tbl-confounding-check
#| tbl-cap: "Checks of the simulated data."
true_effect  <- mean(sim$Y1 - sim$Y0)           # mean difference of the potential outcomes
percent_C    <- 100 * mean(sim$C)
observed_diff <- mean(sim$Y_obs[sim$X == 1]) - mean(sim$Y_obs[sim$X == 0])

tibble(Quantity = c("Mean causal effect, Y1 - Y0", "Percentage with confounder C",
                    "Observed difference, exposed - unexposed"),
       Value = c(fmt(true_effect), paste0(fmt(percent_C, 1), "%"), fmt(observed_diff))) |>
  kable(align = "lr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-bias
#| tbl-cap: "Expected size of the confounding bias, from the probabilities used in the simulation."
p_C <- 0.4                                        # P(C = 1)
p_X_C1 <- 0.7; p_X_C0 <- 0.3                      # P(X = 1 | C)
p_X <- p_C * p_X_C1 + (1 - p_C) * p_X_C0          # P(X = 1)
p_C_X1 <- p_C * p_X_C1 / p_X                      # P(C = 1 | X = 1)
p_C_X0 <- p_C * (1 - p_X_C1) / (1 - p_X)          # P(C = 1 | X = 0)
bias <- 2 * (p_C_X1 - p_C_X0)                     # effect of C times the imbalance in C

tibble(Quantity = c("P(C = 1 | X = 1)", "P(C = 1 | X = 0)", "Bias = 2 x difference",
                    "Causal effect + bias"),
       Value = fmt(c(p_C_X1, p_C_X0, bias, 1 + bias), 3)) |>
  kable(align = "lr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-lm
#| tbl-cap: "Difference in the observed outcome associated with exposure X, without and with adjustment for C. The true causal effect is 1."
lm_crude    <- lm(Y_obs ~ X, data = sim)
lm_adjusted <- lm(Y_obs ~ X + C, data = sim)

lm_results <- bind_rows(
  tidy(lm_crude, conf.int = TRUE)    |> mutate(Model = "Unadjusted, Y_obs ~ X"),
  tidy(lm_adjusted, conf.int = TRUE) |> mutate(Model = "Adjusted, Y_obs ~ X + C")) |>
  filter(term == "X")

lm_results |>
  transmute(Model, `Effect of X` = fmt(estimate), `Standard error` = fmt(std.error, 3),
            `95% CI` = fmt_ci(conf.low, conf.high)) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: confounding-plot-function
#| code-fold: true
# plot_mixture(): draws the distribution of an outcome in each panel, split by C.
# Takes   d, a data frame with the columns value (outcome), C (0 or 1), w (weight),
#         and panel, a factor with the name of the panel each row belongs to.
# Returns a ggplot. The two coloured areas are the groups C = 0 and C = 1. The size of
#         each area is the share of that group in the panel, so the areas add up to the
#         black curve, which is everybody. The dashed line is the overall mean.
# Needed  to see that the overall mean depends on the shares of C = 0 and C = 1.
plot_mixture <- function(d) {
  d <- d |>
    group_by(panel) |>
    mutate(w = w / sum(w)) |>                     # weights add up to 1 in each panel
    ungroup() |>
    mutate(C = factor(C, levels = c(0, 1), labels = c("C = 0", "C = 1")))
  means <- d |>
    group_by(panel) |>
    summarise(mean = sum(w * value))
  shares <- d |>
    group_by(panel) |>
    summarise(share = 100 * sum(w[C == "C = 1"]))
  labels <- left_join(means, shares, by = "panel") |>
    mutate(text = paste0("mean ", fmt(mean, 1), "\n", fmt(share, 0), "% have C"))
  ggplot(d, aes(value, weight = w)) +
    geom_density(aes(y = after_stat(wdensity), fill = C), bw = 0.35, alpha = 0.55,
                 colour = NA, position = "identity") +
    geom_density(aes(y = after_stat(wdensity)), bw = 0.35, linewidth = 0.9) +
    geom_vline(data = means, aes(xintercept = mean), linetype = "dashed") +
    geom_text(data = labels, aes(x = 4.6, y = 0.25, label = text), inherit.aes = FALSE,
              size = 4, hjust = 0, lineheight = 0.95) +
    facet_wrap(~ panel, ncol = 2) +
    scale_fill_manual(values = c("C = 0" = "#E69F00", "C = 1" = "#0072B2")) +
    scale_x_continuous(breaks = seq(-4, 8, 2)) +
    coord_cartesian(xlim = c(-4.5, 8.5), ylim = c(0, 0.3)) +
    labs(x = "Outcome", y = "Density", fill = NULL) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          strip.text = element_text(size = 12))
}


## -----------------------------------------------------------------------------
#| label: fig-confounding-potential
#| fig-cap: "Potential outcomes of the whole population, if nobody (left) or everybody (right) were exposed. The coloured areas are the groups without and with C, the black curve is everybody and the dashed line is the overall mean."
#| fig-alt: "Two density plots of the same shape. The left one, Y0, has a mean of 0.8 and the right one, Y1, a mean of 1.8. In both, 40 percent of the individuals have C."
#| fig-width: 10
#| fig-height: 4.2
#| out-width: "100%"
potential <- sim |>
  select(C, Y0, Y1) |>
  pivot_longer(c(Y0, Y1), names_to = "panel", values_to = "value") |>
  mutate(panel = factor(panel, labels = c("Y0, if nobody were exposed", "Y1, if everybody were exposed")),
         w = 1)

plot_mixture(potential)


## -----------------------------------------------------------------------------
#| label: fig-confounding-observed
#| fig-cap: "Observed outcomes of the unexposed (left) and the exposed (right). The means of the coloured groups are the same as in the previous figure, but their shares are not."
#| fig-alt: "Two density plots of different shapes. In the unexposed 23 percent have C and the mean is about 0.5. In the exposed 61 percent have C and the mean is about 2.2."
#| fig-width: 10
#| fig-height: 4.2
#| out-width: "100%"
observed <- sim |>
  transmute(C, value = Y_obs, w = 1,
            panel = factor(X, labels = c("Unexposed only (X = 0)", "Exposed only (X = 1)")))

plot_mixture(observed)


## -----------------------------------------------------------------------------
#| label: tbl-confounding-strata
#| tbl-cap: "Mean observed outcome by exposure, within each level of C, and percentage of each exposure group with the confounder."
strata <- sim |>
  group_by(X) |>
  summarise(c0 = mean(Y_obs[C == 0]), c1 = mean(Y_obs[C == 1]), p = 100 * mean(C))

tibble(Group = c("Exposed (X = 1)", "Unexposed (X = 0)", "Difference"),
       `Mean, C = 0` = fmt(c(strata$c0[2], strata$c0[1], diff(strata$c0))),
       `Mean, C = 1` = fmt(c(strata$c1[2], strata$c1[1], diff(strata$c1))),
       `Percentage with C = 1` = c(paste0(fmt(strata$p[2:1], 1), "%"), "")) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-weights
#| tbl-cap: "Construction of the pseudo-population. The weighted number is the number of individuals times their weight."
exposure_model <- glm(X ~ C, data = sim, family = binomial)
# tidy(exposure_model)      # the coefficients, on the log odds scale

sim <- sim |>
  mutate(pX  = predict(exposure_model, type = "response"),   # probability of being exposed
         IPW = ifelse(X == 1, 1 / pX, 1 / (1 - pX)))         # 1 / probability of own exposure

cells <- sim |>
  group_by(C, X) |>
  summarise(n = n(), pX = mean(pX), IPW = mean(IPW), .groups = "drop") |>
  mutate(weighted = n * IPW)

cells |>
  transmute(C, X, Individuals = fmt(n, 0), `pX, probability of X = 1` = fmt(pX, 3),
            Weight = fmt(IPW), `Weighted number` = fmt(weighted, 0)) |>
  kable(align = "ccrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-ipw
#| tbl-cap: "Effect of X in the pseudo-population, with three standard errors for the same estimate. The true causal effect is 1."
# robust_ci(): 95% confidence interval for a weighted regression, usually conservative (too wide).
# Takes   a regression fitted with weights (lm or glm) and the name of a coefficient.
# Returns a one-row table with the estimate, its robust SE and the 95% limits.
# Needed  because the usual SE treats the weights as a measure of precision, which they are not.
robust_ci <- function(model, term) {
  est <- coef(model)[[term]]
  se  <- sqrt(vcovHC(model, type = "HC0")[term, term])     # sandwich variance
  tibble(est = est, se = se, lower = est - 1.96 * se, upper = est + 1.96 * se)
}

lm_ipw  <- lm(Y_obs ~ X, data = sim, weights = IPW)
ipw_rob <- robust_ci(lm_ipw, "X")
ipw_mod <- tidy(lm_ipw, conf.int = TRUE) |> filter(term == "X")

# boot_ipw(): bootstrap of a weighted comparison of two groups.
# Takes   the data, the formula of the exposure model, the name of a 0/1 or continuous
#         outcome, a function that compares the two weighted means, and the number of samples.
# Returns the standard deviation of the results, which is the bootstrap standard error.
# Needed  because it estimates the weights again in every sample, as a new study would.
boot_ipw <- function(data, ps_formula, outcome, compare, samples = 300) {
  z <- model.matrix(ps_formula, data)                     # covariates of the exposure model
  rownames(z) <- NULL                                     # row names slow the sampling down
  x <- data[[all.vars(ps_formula)[1]]]                    # the exposure, 0 or 1
  y <- data[[outcome]]
  start <- glm.fit(z, x, family = binomial())$coefficients
  one_sample <- function(i) {
    k <- sample(length(x), replace = TRUE)                # draw people with replacement
    # glm.fit() is the calculation inside glm(). It is faster, more so if it starts near the answer
    p <- glm.fit(z[k, ], x[k], family = binomial(), start = start,
                 control = list(epsilon = 1e-3))$fitted.values
    x <- x[k]
    y <- y[k]
    compare(weighted.mean(y[x == 1], 1 / p[x == 1]),
            weighted.mean(y[x == 0], 1 / (1 - p[x == 0])))
  }
  sd(sapply(seq_len(samples), one_sample))
}
set.seed(2017)
boot_se <- boot_ipw(sim, X ~ C, "Y_obs", compare = function(m1, m0) m1 - m0)

tibble(`Standard error` = c("Usual, from lm(), ignores the weighting", "Robust, treats the weights as known",
                            "Bootstrap, estimates the weights again"),
       `Effect of X` = fmt(rep(ipw_rob$est, 3)),
       SE = fmt(c(ipw_mod$std.error, ipw_rob$se, boot_se), 3),
       `95% CI` = c(fmt_ci(ipw_mod$conf.low, ipw_mod$conf.high),
                    fmt_ci(ipw_rob$lower, ipw_rob$upper),
                    fmt_ci(ipw_rob$est - 1.96 * boot_se, ipw_rob$est + 1.96 * boot_se))) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: fig-confounding-weighted
#| fig-cap: "Potential outcomes of the whole population (top) and observed outcomes after inverse probability weighting (bottom)."
#| fig-alt: "Four density plots. The weighted observed distribution of the unexposed has the same shape and mean, 0.8, as the potential outcome Y0. The weighted distribution of the exposed has the same shape and mean, 1.8, as Y1. In all four, 40 percent have C."
#| fig-width: 10
#| fig-height: 7.4
#| out-width: "100%"
weighted <- sim |>
  transmute(C, value = Y_obs, w = IPW,
            panel = factor(X, labels = c("Unexposed only, weighted", "Exposed only, weighted")))

plot_mixture(bind_rows(potential, weighted) |>
               mutate(panel = factor(panel, levels = c(levels(potential$panel), levels(weighted$panel)))))


## -----------------------------------------------------------------------------
#| label: tbl-confounding-collapse
#| tbl-cap: "Non-collapsibility of the odds ratio in a hypothetical randomized trial without confounding."
odds <- function(p) p / (1 - p)                       # takes a risk, returns the odds
risk0 <- c(0.2, 0.8)                                  # untreated risk in the two strata
risk1 <- 4 * odds(risk0) / (1 + 4 * odds(risk0))      # treated risk, odds multiplied by 4

trial <- tibble(Patients = c("Low risk stratum", "High risk stratum", "Everybody (marginal)"),
                r0 = c(risk0, mean(risk0)), r1 = c(risk1, mean(risk1))) |>
  mutate(rd = r1 - r0, or = odds(r1) / odds(r0))

trial |>
  transmute(Patients, `Risk, untreated` = fmt(r0), `Risk, treated` = fmt(r1),
            `Risk difference` = fmt(rd), `Odds ratio` = fmt(or)) |>
  kable(align = "lrrrr")


## -----------------------------------------------------------------------------
#| label: confounding-rhc-read
# To download the file yourself, run this once. The variables are described at
# https://hbiostat.org/data/repo/rhc
# download.file("https://hbiostat.org/data/repo/rhc.csv", "data/rhc.csv")

rhc <- read_csv("data/rhc.csv", show_col_types = FALSE)
# dim(rhc)     # 5735 patients


## -----------------------------------------------------------------------------
#| label: tbl-confounding-cat1
#| tbl-cap: "Primary disease category of the 5735 patients, and percentage who received a right heart catheter (RHC) and who died within 30 days in each. ARF, acute respiratory failure. CHF, congestive heart failure. MOSF, multiple organ system failure."
left_out <- c("swang1", "death", "dth30", "t3d30", "ptid", "adld3p", "das2d3pc",
              "sadmdte", "dschdte", "dthdte", "lstctdte")
covariates <- setdiff(names(rhc), left_out)                # the 51 covariates
zeros <- c("wtkilo1", "meanbp1", "hrt1", "resp1")          # a recorded 0 becomes missing
gaps  <- c(zeros, "urin1")                                 # variables that get an indicator

rhc_small <- rhc |>
  mutate(treatment = as.numeric(swang1 == "RHC"),          # exposure
         died30    = as.numeric(dth30 == "Yes"),           # main outcome
         died      = as.numeric(death == "Yes"),           # death at any time
         cat1      = relevel(factor(cat1), ref = "COPD"),  # COPD is the reference level
         cat2      = replace_na(cat2, "None"),
         across(all_of(zeros), \(x) na_if(x, 0)),
         across(all_of(gaps), \(x) as.numeric(is.na(x)), .names = "{.col}_missing"),
         across(all_of(gaps), \(x) replace_na(x, median(x, na.rm = TRUE))))

rhc_small |>
  group_by(cat1) |>
  summarise(Patients = n(), RHC = 100 * mean(treatment), Died = 100 * mean(died30)) |>
  arrange(desc(Patients)) |>
  transmute(`Disease category` = cat1, Patients = fmt(Patients, 0),
            `Received RHC` = paste0(fmt(RHC, 0), "%"),
            `Died within 30 days` = paste0(fmt(Died, 0), "%")) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-crude-balance
#| tbl-cap: "The six largest imbalances between the exposure groups, before weighting. Values are means, or percentages for a category. SMD, standardized mean difference (absolute value)."
# reformulate() builds the formula treatment ~ age + sex + ... from the names
ps_formula <- reformulate(c(covariates, paste0(gaps, "_missing")), "treatment")
x_columns  <- as.data.frame(model.matrix(ps_formula, rhc_small)[, -1])   # without the intercept
names(x_columns) <- make.names(names(x_columns))
for (v in c("cat1", "cat2", "ca", "ninsclas", "income", "race")) {   # add the reference levels
  x_columns[[paste0(v, "_reference")]] <- as.numeric(rhc_small[[v]] == levels(factor(rhc_small[[v]]))[1])
}

# smd(): takes a covariate and the weights, returns the absolute standardized mean difference.
smd <- function(x, w = rep(1, length(x))) {
  g <- rhc_small$treatment
  m <- sapply(0:1, \(k) weighted.mean(x[g == k], w[g == k]))
  v <- sapply(0:1, \(k) weighted.mean((x[g == k] - m[k + 1])^2, w[g == k]))
  abs(diff(m)) / sqrt(mean(v))
}
smd_crude <- sapply(x_columns, smd)
labels <- c(aps1 = "APACHE III score", meanbp1 = "Mean blood pressure, mm Hg",
  pafi1 = "PaO2/FiO2", cat1MOSF.w.Sepsis = "MOSF with sepsis, primary", neuroYes = "Neurological diagnosis",
  cat1_reference = "COPD, primary", cardYes = "Cardiovascular diagnosis", crea1 = "Creatinine",
  respYes = "Respiratory diagnosis", hema1 = "Hematocrit", wtkilo1 = "Weight", paco21 = "PaCO2",
  sepsYes = "Sepsis diagnosis", alb1 = "Albumin", dnr1Yes = "Do-not-resuscitate order")

top <- names(sort(smd_crude, decreasing = TRUE))
# show_mean(): takes a column name, returns its mean by group, as a percentage if it is 0/1.
show_mean <- function(v) {
  m <- tapply(x_columns[[v]], rhc_small$treatment, mean)
  if (all(x_columns[[v]] %in% 0:1)) paste0(fmt(100 * m, 1), "%") else fmt(m, 1)
}
means <- sapply(top[1:6], show_mean)
tibble(Covariate = labels[top[1:6]], `No RHC` = means[1, ], RHC = means[2, ],
       SMD = fmt(smd_crude[top[1:6]])) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-deaths
#| tbl-cap: "Deaths within 30 days and at any time during the follow-up, by exposure."
deaths <- rhc_small |>
  group_by(treatment) |>
  summarise(died_n = sum(died30), alive_n = sum(1 - died30), total = n(), any = sum(died)) |>
  arrange(desc(treatment)) |>                       # exposed first
  mutate(risk = died_n / total)

bind_rows(deaths, summarise(deaths, across(c(died_n, alive_n, total, any), sum),
                            risk = died_n / total)) |>
  transmute(Group = c("RHC", "No RHC", "All"), `Died within 30 days` = fmt(died_n, 0),
            `Alive at 30 days` = fmt(alive_n, 0), Total = fmt(total, 0),
            `30-day risk` = paste0(fmt(100 * risk, 1), "%"),
            `Died at any time` = paste0(fmt(100 * any / total, 1), "%")) |>
  kable(align = "lrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-crude
#| tbl-cap: "Crude association between RHC and death within 30 days."
tab_rhc <- as.table(as.matrix(deaths[, c("died_n", "alive_n")]))    # RHC in the first row
detail  <- epi.2by2(tab_rhc, method = "cohort.count")$massoc.detail
crude_rr <- detail$RR.strata.wald
crude_or <- detail$OR.strata.wald

logit_crude <- glm(died30 ~ treatment, data = rhc_small, family = binomial)
logit_or <- exp(c(coef(logit_crude)[["treatment"]],
                  confint.default(logit_crude)["treatment", ]))     # Wald interval

tibble(Measure = c("Risk ratio, epi.2by2()", "Odds ratio, epi.2by2()", "Odds ratio, logistic regression"),
       Estimate = fmt(c(crude_rr$est, crude_or$est, logit_or[1])),
       `95% CI` = c(fmt_ci(crude_rr$lower, crude_rr$upper), fmt_ci(crude_or$lower, crude_or$upper),
                    fmt_ci(logit_or[2], logit_or[3]))) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: fig-confounding-balance
#| fig-cap: "Balance of the 15 most imbalanced covariates before (orange) and after (blue) weighting. The dashed line marks an SMD of 0.1."
#| fig-alt: "Dot plot. Before weighting, the 15 standardized mean differences lie between about 0.2 and 0.5. After weighting, all are below the dashed line at 0.1."
#| fig-width: 8
#| fig-height: 5
# step 1 - propensity score model (could be expanded to include interaction terms)
ps_model <- glm(ps_formula, data = rhc_small, family = binomial)

# step 2 - propensity score of each patient, then the weight
rhc_small <- rhc_small |>
  mutate(ps     = predict(ps_model, type = "response"),
         weight = ifelse(treatment == 1, 1 / ps, 1 / (1 - ps)))

# step 3 - SMD in the pseudo-population
smd_weighted <- sapply(x_columns, smd, w = rhc_small$weight)

tibble(covariate = factor(labels[top[1:15]], levels = rev(labels[top[1:15]])),
       Before = smd_crude[top[1:15]], After = smd_weighted[top[1:15]]) |>
  pivot_longer(c(Before, After), names_to = "Weighting", values_to = "smd") |>
  mutate(Weighting = factor(Weighting, levels = c("Before", "After"))) |>
  ggplot(aes(smd, covariate, colour = Weighting, shape = Weighting)) +
  geom_vline(xintercept = 0.1, linetype = "dashed") +
  geom_point(size = 3) +
  scale_colour_manual(values = c(Before = "#D55E00", After = "#0072B2")) +
  scale_x_continuous(limits = c(0, NA)) +
  labs(x = "Standardized mean difference (absolute value)", y = NULL)


## -----------------------------------------------------------------------------
#| label: tbl-confounding-rr
#| tbl-cap: "Association between RHC and death, before and after weighting. The confidence interval is robust and is for the risk ratio."
# weighted_rr(): takes the data, a vector of weights and the name of a 0/1 outcome.
# Returns a one-row table with the risk ratio and its robust 95% limits.
# family = quasibinomial avoids the warning about non-integer counts caused by the weights.
weighted_rr <- function(data, weights, outcome = "died30") {
  data$w <- weights
  fit <- glm(reformulate("treatment", outcome), data = data, weights = w,
             family = quasibinomial(link = "log"))
  robust_ci(fit, "treatment") |>
    transmute(rr = exp(est), lower = exp(lower), upper = exp(upper))
}

# both_risks(): takes weights and an outcome, returns the two risks and three measures.
both_risks <- function(weights, outcome) {
  risk <- function(g) weighted.mean(rhc_small[[outcome]][rhc_small$treatment == g],
                                    weights[rhc_small$treatment == g])
  tibble(r1 = risk(1), r0 = risk(0), rd = 100 * (r1 - r0),
         or = odds(r1) / odds(r0)) |>                     # odds() was defined above
    bind_cols(weighted_rr(rhc_small, weights, outcome))
}
none <- rep(1, nrow(rhc_small))                           # a weight of 1 gives the crude result
measures <- bind_rows(both_risks(none, "died30"), both_risks(rhc_small$weight, "died30"),
                      both_risks(none, "died"), both_risks(rhc_small$weight, "died"))
rr_ipw <- measures[2, c("rr", "lower", "upper")]          # the main result

measures |>
  transmute(Death = rep(c("Within 30 days", "At any time"), each = 2),
            Analysis = rep(c("Crude", "Weighted"), 2),
            `Risk, RHC` = paste0(fmt(100 * r1, 1), "%"), `Risk, no RHC` = paste0(fmt(100 * r0, 1), "%"),
            `Difference per 100` = fmt(rd, 1), `Risk ratio` = fmt(rr),
            `95% CI` = fmt_ci(lower, upper), `Odds ratio` = fmt(or)) |>
  kable(align = "llrrrrrr")


## -----------------------------------------------------------------------------
#| label: fig-confounding-weights
#| fig-cap: "Inverse probability weights of the 5735 patients. The dashed line marks the truncation at 10. The vertical axis uses a square root scale so that the few large weights can be seen."
#| fig-alt: "Histogram. Most weights are between 1 and 3. A few patients have weights between 10 and 44."
#| fig-width: 8
#| fig-height: 4
# do.call() is needed because ipwpoint() expects the formula to be typed in full
weight_model <- do.call(ipwpoint, list(
  exposure = quote(treatment), family = "binomial", link = "logit",
  denominator = ps_formula[-2], data = as.data.frame(rhc_small)))   # [-2] keeps ~ covariates
rhc_small$ipw_package <- weight_model$ipw.weights
# all.equal(rhc_small$ipw_package, rhc_small$weight, check.attributes = FALSE)   # TRUE

ggplot(rhc_small, aes(ipw_package)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = "#0072B2", colour = "white") +
  geom_vline(xintercept = 10, linetype = "dashed") +
  scale_y_sqrt(breaks = c(10, 100, 500, 1000, 2000, 3000)) +
  labs(x = "Weight", y = "Number of patients")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-weight-summary
#| tbl-cap: "Propensity scores and inverse probability weights by exposure."
rhc_small |>
  group_by(treatment) |>
  summarise(ps = fmt_ci(min(ps), max(ps), 3), med = fmt(median(weight)), mean = fmt(mean(weight)),
            max = fmt(max(weight), 1), large = sum(weight > 10),
            ess = fmt(sum(weight)^2 / sum(weight^2), 0), n = fmt(n(), 0)) |>
  mutate(treatment = c("No RHC", "RHC")) |>
  kable(col.names = c("Group", "Propensity score, range", "Median weight", "Mean weight",
                      "Largest weight", "Weights above 10", "Effective sample size", "Patients"),
        align = "lrrrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-sensitivity
#| tbl-cap: "Weighted risk ratios for RHC under different choices. The outcome is death within 30 days and the interval is robust, unless stated otherwise."
# ps_weights(): takes a formula and a dataset, returns the inverse probability weights.
ps_weights <- function(formula, data) {
  p <- fitted(glm(formula, data = data, family = binomial))
  ifelse(data$treatment == 1, 1 / p, 1 / (1 - p))
}
p_rhc <- mean(rhc_small$treatment)
stabilized <- with(rhc_small, weight * ifelse(treatment == 1, p_rhc, 1 - p_rhc))
truncated  <- pmin(rhc_small$weight, 10)               # weights above 10 become 10
with_zeros <- rhc_small
with_zeros[zeros] <- rhc[zeros]                        # the recorded values, zeros included

# two other intervals for the main result
fit_model <- glm(died30 ~ treatment, data = rhc_small, weights = weight,
                 family = quasibinomial(link = "log"))
ci_model  <- exp(confint(fit_model)["treatment", ])
set.seed(2017)
boot_rhc  <- boot_ipw(rhc_small, ps_formula, "died30", samples = 500,
                      compare = function(m1, m0) log(m1 / m0))     # SE of the log risk ratio
rr_model  <- tibble(rr = rr_ipw$rr, lower = ci_model[[1]], upper = ci_model[[2]])
rr_boot   <- tibble(rr = rr_ipw$rr, lower = rr * exp(-1.96 * boot_rhc),
                    upper = rr * exp(1.96 * boot_rhc))
rr_four   <- weighted_rr(rhc_small, ps_weights(treatment ~ age + sex + meanbp1 + meanbp1_missing + cat1,
                                              rhc_small))
rr_zeros  <- weighted_rr(rhc_small, ps_weights(reformulate(c(covariates, "urin1_missing"), "treatment"),
                                              with_zeros))
rr_any    <- measures[4, c("rr", "lower", "upper")]

bind_rows(`Main result` = rr_ipw,
          `Same, interval from confint()` = rr_model,
          `Same, bootstrap interval` = rr_boot,
          `Weights truncated at 10` = weighted_rr(rhc_small, truncated),
          `Stabilized weights`      = weighted_rr(rhc_small, stabilized),
          `Only four covariates`    = rr_four,
          `Recorded zeros kept` = rr_zeros,
          `Death at any time`       = rr_any, .id = "Analysis") |>
  transmute(Analysis, `Risk ratio` = fmt(rr), `95% CI` = fmt_ci(lower, upper)) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: tbl-confounding-evalue
#| tbl-cap: "E-values for the weighted association between RHC and death within 30 days and at any time."
# e_value(): takes a one-row table with rr, lower and upper (a harmful risk ratio),
# returns the E-values of the estimate and of the lower confidence limit.
e_value <- function(x) {
  e <- evalues.RR(est = x$rr, lo = x$lower, hi = x$upper)
  tibble(point = e["E-values", "point"], limit = e["E-values", "lower"])
}
# check by hand with the equation: rr_ipw$rr + sqrt(rr_ipw$rr * (rr_ipw$rr - 1))
results <- bind_rows(`Death within 30 days (main result)` = rr_ipw,
                     `Death at any time` = rr_any, .id = "Outcome")
ev <- bind_rows(e_value(rr_ipw), e_value(rr_any))

results |>
  transmute(Outcome, `Risk ratio (95% CI)` = paste0(fmt(rr), " (", fmt_ci(lower, upper), ")"),
            `E-value, estimate` = fmt(ev$point),
            `E-value, lower confidence limit` = fmt(ev$limit)) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: fig-confounding-bias-plot
#| fig-cap: "Unmeasured confounding needed to explain away the association between RHC and death within 30 days. Both axes use a log scale. Pairs on the curve or in the shaded area could be strong enough, pairs below the curve cannot be. The point is the E-value."
#| fig-alt: "A curve that falls steeply and then flattens, for associations between 1 and 5 on both axes. The point where both associations are equal is at 1.71. The area below the curve is labelled too weak."
#| fig-width: 7
#| fig-height: 5
rr <- rr_ipw$rr
curve <- tibble(rr_xu = exp(seq(log(rr + 0.001), log(5), length.out = 3000)),
                rr_uy = rr * (rr_xu - 1) / (rr_xu - rr))   # from B = RR

ggplot(curve, aes(rr_xu, rr_uy)) +
  geom_ribbon(aes(ymin = pmin(rr_uy, 5), ymax = 5), fill = "#CFE3F1") +
  geom_line(data = filter(curve, rr_uy <= 5), linewidth = 1, colour = "#0072B2") +
  annotate("point", x = ev$point[1], y = ev$point[1], size = 3.5, colour = "#D55E00") +
  annotate("text", x = ev$point[1] * 1.05, y = ev$point[1] * 1.07, hjust = 0, size = 4.4,
           label = paste0("E-value (", fmt(ev$point[1]), ", ", fmt(ev$point[1]), ")")) +
  annotate("text", x = 2.7, y = 2.9, size = 4.4, label = "Could explain away\nthe association") +
  annotate("text", x = 1.2, y = 1.2, size = 4.4, label = "Too weak") +
  scale_x_log10(breaks = 1:5) + scale_y_log10(breaks = 1:5) +
  coord_cartesian(xlim = c(1, 5), ylim = c(1, 5)) +
  labs(x = "Risk ratio, RHC and unmeasured confounder",
       y = "Risk ratio, unmeasured confounder and\ndeath within 30 days")

