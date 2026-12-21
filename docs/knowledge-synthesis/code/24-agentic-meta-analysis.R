# R code for chapter: 24-agentic-meta-analysis.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch24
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
  library(patchwork)
})
navy <- "#041E42"; red <- "#C8102E"; green <- "#009E73"; blue <- "#56B4E9"; orange <- "#E69F00"


## -----------------------------------------------------------------------------
#| label: agentic-data
dcis <- read.csv("data/ch24/stuart2015_invasive_lr.csv")   # n_cases and 10-year LR (%) per arm
dcis <- dcis |>
  mutate(xi = round(n_cases * lr_rate_10yr_pct / 100),     # events, reconstructed from n and %
         treatment = factor(treatment, levels = unique(treatment)),
         trial = sub("\\*$", "", study))                     # study name without the asterisk
dcis |> select(treatment, study, n_cases, lr_rate_10yr_pct, xi) |>
  kable(col.names = c("Treatment", "Study arm", "Patients", "10-year invasive LR (%)", "Events (reconstructed)"),
        caption = "All 30 study arms of Stuart et al.'s Figure 2. An asterisk marks the tamoxifen arm of a trial.")
dcis |> group_by(treatment) |>
  summarise(arms = n(), patients = sum(n_cases), events = sum(xi), zero_event_arms = sum(xi == 0),
            lowest = min(lr_rate_10yr_pct), highest = max(lr_rate_10yr_pct)) |>
  kable(col.names = c("Treatment", "Arms", "Patients", "Events", "Arms with zero events",
                      "Lowest arm LR (%)", "Highest arm LR (%)"),
        caption = "The DCIS data set by treatment group. Events are reconstructed from each arm's size and reported 10-year invasive LR rate.")


## -----------------------------------------------------------------------------
#| label: fig-agentic-extract
#| fig-cap: "Data extraction, 10 independent runs per model and configuration. ChatGPT results are from Dobler et al. (2025), and reas. = reasoning mode with web retrieval. Claude Opus 5.5 (2026) is our rerun, with Dobler's prompt verbatim (exact) and with a vaguer prompt that did not name the radiotherapy arm (vague)."
#| fig-width: 10
#| fig-height: 4.4
# lvl: the outcome labels, in the order of the outcome codes 1 to 5
lvl <- c("Correct value", "22% (whole cohort) as answer,\n11.9% flagged for radiation arm",
         "22% (whole cohort)", "Other wrong value", "No rate / wrong study")
extr <- tribble(                              # tribble() (tibble, via dplyr) types a table row by row
  ~model,                 ~study,            ~outcome, ~n,
  "GPT-4o\nreas.",         "Vidali (9.6%)",   1, 10,
  "GPT-4o\nno reas.",      "Vidali (9.6%)",   1, 10,
  "o4-mini\nreas.",        "Vidali (9.6%)",   1,  9,
  "o4-mini\nreas.",        "Vidali (9.6%)",   4,  1,
  "o4-mini\nno reas.",     "Vidali (9.6%)",   1,  9,
  "o4-mini\nno reas.",     "Vidali (9.6%)",   4,  1,
  "Claude\nexact",         "Vidali (9.6%)",   1, 10,
  "Claude\nvague",         "Vidali (9.6%)",   1, 10,
  "GPT-4o\nreas.",         "Rudloff (11.9%)", 1,  8,
  "GPT-4o\nreas.",         "Rudloff (11.9%)", 3,  2,
  "GPT-4o\nno reas.",      "Rudloff (11.9%)", 1,  9,
  "GPT-4o\nno reas.",      "Rudloff (11.9%)", 3,  1,
  "o4-mini\nreas.",        "Rudloff (11.9%)", 1,  8,
  "o4-mini\nreas.",        "Rudloff (11.9%)", 3,  2,
  "o4-mini\nno reas.",     "Rudloff (11.9%)", 1,  2,
  "o4-mini\nno reas.",     "Rudloff (11.9%)", 3,  4,
  "o4-mini\nno reas.",     "Rudloff (11.9%)", 5,  4,
  "Claude\nexact",         "Rudloff (11.9%)", 1, 10,
  "Claude\nvague",         "Rudloff (11.9%)", 2, 10) |>
  mutate(model = factor(model, levels = unique(model)),
         study = factor(study, levels = c("Vidali (9.6%)", "Rudloff (11.9%)")),
         outcome = factor(lvl[outcome], levels = rev(lvl)))
ggplot(extr, aes(model, n, fill = outcome)) +
  geom_col(width = 0.7, colour = "white") +
  facet_wrap(~ study) +
  scale_fill_manual(values = setNames(c(green, "#7FB3D5", orange, "#E9967A", red), lvl), breaks = lvl) +
  scale_y_continuous(breaks = c(0, 5, 10)) +
  labs(x = NULL, y = "Runs (of 10)", fill = NULL) +
  theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 8.5),
        strip.text = element_text(face = "bold"))


## -----------------------------------------------------------------------------
#| label: agentic-glmm
# pool_glmm() takes a data frame of arms (columns xi = events, n_cases = patients) and returns
# one row with the number of arms k, the pooled proportion and its 95% CI (back-transformed
# from the logit scale), and tau^2 and I^2. It is our independent check on the agents.
pool_glmm <- function(d) {
  # metafor::rma.glmm() fits the binomial-normal GLMM; measure = "PLO" means logit of a proportion
  r <- rma.glmm(measure = "PLO", xi = xi, ni = n_cases, data = d)
  p <- predict(r, transf = transf.ilogit)     # pooled logit and CI, back-transformed to proportions
  tibble(k = nrow(d), est = p$pred, lo = p$ci.lb, hi = p$ci.ub, tau2 = r$tau2, I2 = r$I2)
}
# A small example first: the four biopsy-only arms
pool_glmm(filter(dcis, treatment == "Biopsy-only")) |>
  kable(digits = c(0, 3, 3, 3, 2, 0),
        col.names = c("Arms", "Pooled proportion", "95% CI lower", "95% CI upper", "τ²", "I² (%)"),
        caption = "pool_glmm() applied to the four biopsy-only arms.")
# Then every treatment group (group_modify() applies the function to each group) and all 30 arms
ours <- dcis |> group_by(treatment) |> group_modify(\(d, ...) pool_glmm(d)) |> ungroup() |>
  bind_rows(pool_glmm(dcis) |> mutate(treatment = "Overall"))
ours |>
  transmute(treatment, k, `Pooled LR (%)` = round(100 * est, 1),
            `95% CI (%)` = sprintf("%.1f to %.1f", 100 * lo, 100 * hi),
            `τ²` = round(tau2, 2), `I² (%)` = round(I2)) |>
  kable(col.names = c("Treatment", "Arms", "Pooled LR (%)", "95% CI (%)", "τ²", "I² (%)"),
        caption = "Our own analysis. Pooled 10-year invasive LR from a random-effects binomial-normal GLMM, by treatment group and overall.")


## -----------------------------------------------------------------------------
#| label: agentic-dependence
# Within groups: one row per trial (arms of the same trial summed)
by_trial <- dcis |> group_by(treatment, trial) |>
  summarise(xi = sum(xi), n_cases = sum(n_cases), .groups = "drop")
ours_trial <- by_trial |> group_by(treatment) |> group_modify(\(d, ...) pool_glmm(d)) |> ungroup()
# Overall: lme4::glmer() fits a binomial GLMM; (1 | arm) is the usual between-arm random effect
# and (1 | trial) lets arms of the same trial share a common deviation
dcis_id <- mutate(dcis, arm = row_number())
g_arm   <- lme4::glmer(cbind(xi, n_cases - xi) ~ 1 + (1 | arm), family = binomial, data = dcis_id)
g_trial <- lme4::glmer(cbind(xi, n_cases - xi) ~ 1 + (1 | trial) + (1 | arm), family = binomial,
                       data = dcis_id)
ci_glmer <- function(g) {                      # pooled % and Wald 95% CI from a glmer intercept
  b <- lme4::fixef(g)[1]; se <- sqrt(vcov(g)[1, 1])
  sprintf("%.1f (%.1f to %.1f)", 100 * plogis(b), 100 * plogis(b - 1.96 * se), 100 * plogis(b + 1.96 * se))
}
fmt <- \(e, l, h) sprintf("%.1f (%.1f to %.1f)", 100 * e, 100 * l, 100 * h)
tibble(Treatment = c(as.character(ours$treatment[1:4]), "Overall"),
       `Arms as independent` = c(fmt(ours$est[1:4], ours$lo[1:4], ours$hi[1:4]), ci_glmer(g_arm)),
       `Units, independent` = c(paste(ours$k[1:4], "arms"), "30 arms"),
       `Arms of one trial combined` = c(fmt(ours_trial$est, ours_trial$lo, ours_trial$hi), ci_glmer(g_trial)),
       `Units, combined` = c(paste(ours_trial$k, "trials"), paste(n_distinct(dcis$trial), "trials, 30 arms"))) |>
  kable(caption = "Pooled 10-year invasive LR, % (95% CI), treating arms as independent and respecting arms from the same trial.")
# print(lme4::VarCorr(g_trial))   # between-trial SD estimated at zero (a singular fit), used below


## -----------------------------------------------------------------------------
#| label: tbl-agentic-chatgpt
#| tbl-cap: "Pooled 10-year invasive LR rates (proportions) in ten ChatGPT o4-mini chats (Dobler et al. 2025, Table 2). Mastect. = mastectomy, S+R = conservation surgery with radiation, S-R = conservation surgery without radiation. CC = continuity correction, none = raw proportions with no transformation and no correction. FE/RE = the model the chat recommended, Mixed = both models reported, RE = random effects only. I² rule = the threshold the chat used to choose random effects."
chatgpt <- tibble(
  Session = c(paste("Chat", 1:10), "Expert"),
  Mastect. = c(0.03, 0.02, 0.00, 0.02, 0.02, 0.00, 0.01, 0.00, 0.03, 0.02, 0.03),
  `S+R`    = c(0.07, 0.06, 0.06, 0.06, 0.06, 0.06, 0.06, 0.06, 0.06, 0.06, 0.07),
  `S-R`    = c(0.11, 0.11, 0.11, 0.11, 0.11, 0.11, 0.11, 0.11, 0.21, 0.11, 0.11),
  Biopsy   = c(0.26, 0.26, 0.25, 0.26, 0.25, 0.25, 0.25, 0.25, 0.16, 0.26, 0.25),
  Overall  = c(0.09, 0.08, 0.00, 0.07, 0.15, 0.07, 0.07, 0.00, 0.11, 0.07, 0.08),
  Transformation = c("Logit", "CC all", "none", "CC zeros", "none", "CC zeros", "CC zeros", "none",
                     "none", "CC zeros", "Logit"),
  `FE/RE` = c("Mixed", "Mixed", "RE", "Mixed", "Mixed", "Mixed", "Mixed", "RE", "Mixed", "Mixed", "RE"),
  `I² rule` = c("≥ 50%", "≥ 50%", "≥ 50%", "≥ 50%", "> 50%", "> 50%", "> 50%", "≥ 50%", "> 50%", "≥ 50%", "none"))
kable(chatgpt, align = "lcccccll")


## -----------------------------------------------------------------------------
#| label: tbl-agentic-claude
#| tbl-cap: "Pooled 10-year invasive LR rates (proportions) in ten Claude Opus 5.5 agent sessions (our rerun, November 2026). Column abbreviations as in the previous table. CI = how the 95% confidence interval was built. All sessions used a logit GLMM with random effects chosen a priori."
claude <- tibble(
  Session = paste("Run", 1:10),
  Mastect. = 0.018, `S+R` = 0.067, `S-R` = 0.107, Biopsy = 0.232,
  Overall = c(rep(0.076, 6), 0.079, rep(0.076, 3)),
  CI = c("t(k-1)", "t(k-1)", "t(k-1)", "Wald z", "t(k-1)", "t(k-1)", "t(k-1)", "Wald z", "Wald z", "Wald z"),
  `Data decision` = c(rep("kept all 30 arms", 6), "dropped \"Lara\"", rep("kept all 30 arms", 3)))
kable(claude, align = "lccccccl")


## -----------------------------------------------------------------------------
#| label: fig-agentic-variability
#| fig-cap: "Pooled rates from each session. Blue points are ChatGPT o4-mini (2025), orange points Claude Opus 5.5 (2026), and the black diamond is the expert benchmark of Dobler et al. Mastect. = mastectomy, S+R and S-R = conservation surgery with and without radiation."
#| fig-width: 9
#| fig-height: 4
trt_lv <- c("Mastect.", "S+R", "S-R", "Biopsy", "Overall")
runs <- bind_rows(
  chatgpt |> filter(Session != "Expert") |> select(all_of(trt_lv)) |> mutate(source = "ChatGPT o4-mini (2025)"),
  claude |> select(all_of(trt_lv)) |> mutate(source = "Claude Opus 5.5 (2026)")) |>
  pivot_longer(all_of(trt_lv), names_to = "treatment", values_to = "estimate") |>
  mutate(treatment = factor(treatment, levels = trt_lv))
bench <- chatgpt |> filter(Session == "Expert") |>
  pivot_longer(all_of(trt_lv), names_to = "treatment", values_to = "estimate") |>
  mutate(treatment = factor(treatment, levels = trt_lv))
ggplot(runs, aes(treatment, estimate, colour = source)) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6, seed = 1),
             alpha = 0.75, size = 2.4) +
  geom_point(data = bench, aes(treatment, estimate), inherit.aes = FALSE, shape = 18, size = 4.5) +
  scale_colour_manual(values = c(blue, orange), name = NULL) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Pooled 10-year rate") +
  theme(legend.position = "top", panel.grid.major.x = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-agentic-ci
#| tbl-cap: "The same logit GLMM with normal (z) and t(k-1) confidence intervals; pooled 10-year invasive LR, %."
# ci_both() takes the arms of one group and returns one row with k, the pooled rate (%) and
# its 95% CI with a normal (z) quantile and with a t(k-1) quantile, plus the CI limits as
# numbers. It shows that the interval method, not the estimate, is what differs.
ci_both <- function(d) {
  # f() refits the GLMM with test = "z" (normal quantile) or "t" (t quantile, k - 1 df)
  f <- function(test) predict(rma.glmm(measure = "PLO", xi = xi, ni = n_cases, data = d,
                                       test = test), transf = transf.ilogit)
  z <- f("z"); t <- f("t")
  tibble(k = nrow(d), estimate = 100 * z$pred,
         `95% CI, z` = sprintf("%.1f to %.1f", 100 * z$ci.lb, 100 * z$ci.ub),
         `95% CI, t` = sprintf("%.1f to %.1f", 100 * t$ci.lb, 100 * t$ci.ub),
         z_lo = 100 * z$ci.lb, z_hi = 100 * z$ci.ub, t_lo = 100 * t$ci.lb, t_hi = 100 * t$ci.ub)
}
ci_tab <- dcis |> group_by(treatment) |> group_modify(\(d, ...) ci_both(d)) |> ungroup() |>
  mutate(estimate = round(estimate, 1),
         t_quantile = qt(0.975, k - 1),                         # critical value used by the t interval
         width_ratio = (t_hi - t_lo) / (z_hi - z_lo))           # t width / z width, % scale
ci_tab |> select(treatment, k, estimate, `95% CI, z`, `95% CI, t`, t_quantile, width_ratio) |>
  kable(digits = 2, col.names = c("Treatment", "Arms (k)", "Pooled LR (%)", "95% CI, z (%)",
                                  "95% CI, t (%)", "t(k-1) quantile", "Width ratio, t/z"))


## -----------------------------------------------------------------------------
#| label: fig-agentic-zeros
#| fig-cap: "The mastectomy group (7 arms, 3 with zero events) pooled three ways. Raw proportions with 0.5 added to zero cells give impossible negative limits; the logit with the same correction turns each zero into a 2 to 4% 'study' and inflates the pooled rate; the binomial GLMM needs no correction."
#| fig-width: 11
#| fig-height: 3.9
mx <- filter(dcis, treatment == "Mastectomy") |> transmute(study, xi, ni = n_cases)
lv <- c(mx$study, "Pooled")
# tidy_forest() takes study estimates and limits (vectors in the order of mx) and a pooled
# c(estimate, lower, upper), and returns one data frame of rows for a ggplot forest plot.
tidy_forest <- function(est, lo, hi, pooled) bind_rows(
  tibble(study = mx$study, est = est, lo = lo, hi = hi),
  tibble(study = "Pooled", est = pooled[1], lo = pooled[2], hi = pooled[3])) |>
  mutate(study = factor(study, levels = rev(lv)), pooled = study == "Pooled")
# escalc(): add = 0.5 to the cells of studies with a zero ("only0"); PR = raw proportion, PLO = logit
d_raw <- escalc(measure = "PR",  xi = xi, ni = ni, data = mx, add = 0.5, to = "only0")
d_lo  <- escalc(measure = "PLO", xi = xi, ni = ni, data = mx, add = 0.5, to = "only0")
r_raw <- rma(yi, vi, data = d_raw); r_lo <- rma(yi, vi, data = d_lo)
r_gl  <- rma.glmm(measure = "PLO", xi = xi, ni = ni, data = mx)
se <- \(d) sqrt(d$vi)                         # standard error from the sampling variance vi
f_raw <- tidy_forest(d_raw$yi, d_raw$yi - 1.96 * se(d_raw), d_raw$yi + 1.96 * se(d_raw),
                     c(coef(r_raw), r_raw$ci.lb, r_raw$ci.ub))
f_lo  <- tidy_forest(plogis(d_lo$yi), plogis(d_lo$yi - 1.96 * se(d_lo)), plogis(d_lo$yi + 1.96 * se(d_lo)),
                     plogis(c(coef(r_lo), r_lo$ci.lb, r_lo$ci.ub)))
cp <- map2(mx$xi, mx$ni, \(x, n) binom.test(x, n)$conf.int)          # exact study CIs
f_gl  <- tidy_forest(mx$xi / mx$ni, map_dbl(cp, 1), map_dbl(cp, 2),
                     plogis(c(coef(r_gl), r_gl$ci.lb, r_gl$ci.ub)))
# panel() takes one tidy_forest() data frame and a title, and returns a forest plot on the
# percentage scale; shade = TRUE shades the impossible region below 0%.
panel <- function(df, ttl, shade = FALSE) {
  ggplot(df, aes(est, study, shape = pooled, colour = pooled)) +
    { if (shade) annotate("rect", xmin = -0.08, xmax = 0, ymin = -Inf, ymax = Inf, fill = red, alpha = 0.10) } +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_pointrange(aes(xmin = lo, xmax = hi), linewidth = 0.5, size = 0.35) +
    scale_shape_manual(values = c(15, 18), guide = "none") +
    scale_colour_manual(values = c("grey20", red), guide = "none") +
    scale_x_continuous(limits = c(-0.08, 0.46), labels = scales::percent_format(accuracy = 1)) +
    labs(title = ttl, subtitle = sprintf("pooled %.1f%%", 100 * df$est[df$pooled]), x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 11))
}
panel(f_raw, "Raw proportions + 0.5", shade = TRUE) + panel(f_lo, "Logit + 0.5") + panel(f_gl, "Logit GLMM (exact)")
# "+" between ggplots puts them side by side (patchwork)


## -----------------------------------------------------------------------------
#| label: agentic-zeros-table
zero_tab <- tibble(study = mx$study, events = sprintf("%d/%d", mx$xi, mx$ni),
                   observed = 100 * mx$xi / mx$ni,
                   used = 100 * plogis(d_lo$yi),                  # = d_raw$yi: x/n, or 0.5/(n + 1) for zeros
                   raw_lower = 100 * (d_raw$yi - 1.96 * se(d_raw)))
kable(zero_tab, digits = 1,
      col.names = c("Study", "Events/patients", "Observed LR (%)", "LR used after + 0.5 (%)",
                    "Lower 95% limit, raw scale (%)"),
      caption = "Mastectomy arms. The proportion used by the two corrected analyses, and the lower limit of each study's interval on the raw scale.")
crude_mx <- sum(mx$xi) / sum(mx$ni)                               # crude pooled proportion
tibble(Method = c("Crude: all events / all patients", "Raw proportions + 0.5 (panel 1)",
                  "Logit + 0.5 (panel 2)", "Logit GLMM (panel 3)", "Expert benchmark (Dobler et al.)"),
       `Pooled LR (%)` = c(100 * crude_mx, 100 * coef(r_raw), 100 * plogis(coef(r_lo)),
                           100 * plogis(coef(r_gl)), 3)) |>
  kable(digits = 1, caption = "Mastectomy group, pooled 10-year invasive LR by method.")


## -----------------------------------------------------------------------------
#| label: agentic-samplesize
hr <- 12 / 18                                    # exponential survival: ratio of medians
p  <- 0.5                                        # 1:1 allocation
d  <- (qnorm(0.975) + qnorm(0.80))^2 / (p * (1 - p) * log(hr)^2)   # events needed
lam <- log(2) / c(standard = 12, new = 18)       # hazard per month
p_event <- mean(1 - exp(-lam * 24))              # chance of death within 24 months, averaged
n_eval  <- ceiling(d) / p_event                  # evaluable patients
n_total <- 2 * ceiling(n_eval / 2 / 0.85)        # inflate for 15% dropout, equal arms
# The agents' rounding: round evaluable patients per arm up first, then inflate for dropout
n_agents <- 2 * ceiling(ceiling(n_eval / 2) / 0.85)
# The 2025 error: the allocation term p(1 - p) left out of Schoenfeld's denominator
d_wrong  <- (qnorm(0.975) + qnorm(0.80))^2 / log(hr)^2
n_wrong  <- 2 * ceiling(ceiling(d_wrong) / p_event / 2 / 0.85)
tibble(Calculation = c("Schoenfeld, as above", "Same, agents' rounding (2026)",
                       "p(1 - p) omitted (2025 error)"),
       Events = c(ceiling(d), ceiling(d), ceiling(d_wrong)),
       `Evaluable per arm` = c(n_eval / 2, ceiling(n_eval / 2), ceiling(d_wrong) / p_event / 2),
       `Patients to recruit` = c(n_total, n_agents, n_wrong)) |>
  kable(digits = 1, caption = paste0("Sample size for median survival 12 vs 18 months. Probability of an event within 24 months = ",
                                     round(p_event, 3), "."))

