# R code for chapter: 04-visualising-evidence.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch04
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
  library(metafor)
})
set.seed(20260318)


## -----------------------------------------------------------------------------
#| label: sim-null
n   <- 400                       # number of comparisons made
se  <- 1                         # standard error of each log(HR)
yi_all <- rnorm(n, mean = 0, sd = se)   # true log(HR) = 0 for every comparison

# Show 8: the most extreme positive, the most extreme negative, and 6 others at random
idx_pos  <- which.max(yi_all)
idx_neg  <- which.min(yi_all)
idx_6    <- sample(setdiff(seq_len(n), c(idx_pos, idx_neg)), 6)
idx_pick <- c(idx_6[1:3], idx_pos, idx_neg, idx_6[4:6])

outcomes <- c("ADHD", "ASD composite", "Asperger syndrome", "Atypical autism",
              "Autistic disorder", "Developmental delay", "Language disorder",
              "Other PDD")
df <- tibble(
  outcome   = outcomes,
  yi        = yi_all[idx_pick],
  ci_lo     = yi - 1.96 * se,
  ci_hi     = yi + 1.96 * se,
  outcome_f = factor(outcome, levels = rev(outcomes)))


## -----------------------------------------------------------------------------
#| label: fig-test
#| fig-cap: "Association between exposure to chemical X and eight neurodevelopmental outcomes."
#| fig-width: 8
#| fig-height: 4.5
df |>
  mutate(label = sprintf("%.2f (%.2f, %.2f)", yi, ci_lo, ci_hi)) |>
  ggplot(aes(x = yi, y = outcome_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = ci_lo, xmax = ci_hi), linewidth = 0.7) +
  geom_point(size = 3, colour = "#041E42") +
  geom_text(aes(x = max(ci_hi) + 0.4, label = label), hjust = 0, size = 3.5) +
  coord_cartesian(xlim = c(min(df$ci_lo) - 0.5, max(df$ci_hi) + 3.5)) +
  labs(x = "log(hazard ratio)", y = NULL)


## -----------------------------------------------------------------------------
#| label: bcg-data
bcg <- escalc(measure = "RR",
              ai = tpos, bi = tneg, ci = cpos, di = cneg,
              data = dat.bcg,
              slab = paste(author, year))
# Fitting from the raw counts (rather than yi and vi) keeps the arm-level
# data in the model object, which labbe() needs later
res_bcg <- rma(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
               data = dat.bcg, slab = paste(author, year), method = "REML")


## -----------------------------------------------------------------------------
#| label: fig-bcg-ggplot
#| fig-cap: "Forest plot of the BCG trials drawn with ggplot2. Red: confidence interval excludes no effect. Dotted line: 95% prediction interval."
#| fig-width: 8
#| fig-height: 5.5
pred <- predict(res_bcg)
k    <- nrow(bcg)
plot_df <- data.frame(study = attr(bcg$yi, "slab"),
                      yi = bcg$yi, se = sqrt(bcg$vi)) |>
  mutate(lo = yi - 1.96 * se, hi = yi + 1.96 * se,
         sig = hi < 0 | lo > 0,
         row = rev(seq_len(k)) + 1)          # leave rows 0-1 for the summary

ggplot(plot_df, aes(x = yi, y = row)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = sig)) +
  geom_point(aes(colour = sig, size = 1 / se^2), shape = 15) +
  annotate("polygon",
           x = c(pred$ci.lb, pred$pred, pred$ci.ub, pred$pred),
           y = c(0.5, 0.85, 0.5, 0.15), fill = "#041E42") +
  annotate("segment", x = pred$pi.lb, xend = pred$pi.ub, y = 0.5, yend = 0.5,
           linetype = "dotted") +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#C8102E"),
                      guide = "none") +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  scale_y_continuous(breaks = c(plot_df$row, 0.5),
                     labels = c(plot_df$study, "Random-effects pooled")) +
  scale_x_continuous(breaks = log(c(0.1, 0.25, 0.5, 1, 2)),
                     labels = c(0.1, 0.25, 0.5, 1, 2)) +
  labs(x = "Risk ratio (log scale)", y = NULL) +
  theme(panel.grid.minor = element_blank())


## -----------------------------------------------------------------------------
#| label: fig-bcg-metafor
#| fig-cap: "The same meta-analysis drawn by metafor."
#| fig-width: 8.5
#| fig-height: 5.5
forest(res_bcg, atransf = exp, at = log(c(0.05, 0.25, 1, 4)),
       showweights = TRUE, addpred = TRUE,
       xlab = "Risk ratio (log scale)", header = "Trial")


## -----------------------------------------------------------------------------
#| label: fig-bcg-meta
#| fig-cap: "The same meta-analysis drawn by meta."
#| fig-width: 9
#| fig-height: 5.5
library(meta)
m_bcg <- metabin(event.e = tpos, n.e = tpos + tneg,
                 event.c = cpos, n.c = cpos + cneg,
                 studlab = paste(author, year), data = dat.bcg,
                 sm = "RR", method.tau = "REML",
                 common = FALSE, random = TRUE, prediction = TRUE)
forest(m_bcg)


## -----------------------------------------------------------------------------
#| label: fig-reveal
#| fig-cap: "All 400 simulated log hazard ratios. Every true effect is zero; red points are the eight shown in the forest plot."
#| fig-width: 8
#| fig-height: 2.8
tibble(yi = yi_all, picked = seq_len(n) %in% idx_pick) |>
  mutate(jitter = runif(n, -0.1, 0.1)) |>
  ggplot(aes(x = yi, y = jitter, colour = picked)) +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(`FALSE` = "grey70", `TRUE` = "#C8102E"),
                      labels = c("Not shown", "Shown in the forest plot"),
                      name = NULL) +
  labs(x = "log(hazard ratio)", y = NULL) +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: blom
blom_max <- qnorm((n - 0.375) / (n + 0.25))
blom     <- qnorm((seq_len(n) - 0.375) / (n + 0.25))   # every order statistic
blom_max


## -----------------------------------------------------------------------------
#| label: tbl-blom
#| tbl-cap: "Expected order statistics of 400 standard normal values: naive plotting position, Blom's formula and simulation."
k_show  <- c(1, 2, 10, 200, 391, 399, 400)
sorted  <- replicate(5000, sort(rnorm(n))[k_show])   # 7 x 5000 matrix
kable(data.frame(k = k_show,
                 naive = qnorm(k_show / n),
                 blom  = qnorm((k_show - 0.375) / (n + 0.25)),
                 simulated = rowMeans(sorted)),
      digits = 2,
      col.names = c("Rank k", "Naive: Φ⁻¹(k/n)", "Blom", "Simulated mean"))


## -----------------------------------------------------------------------------
#| label: monte-carlo
maxima <- replicate(5000, max(rnorm(n)))
mc <- c(mean = mean(maxima), quantile(maxima, c(0.025, 0.975)))
round(mc, 2)


## -----------------------------------------------------------------------------
#| label: fig-maxima
#| fig-cap: "Distribution of the largest of 400 standard normal values, in 5000 simulations. Red dashed line: Blom's approximation. Dotted lines: empirical 95% range."
#| fig-width: 7
#| fig-height: 3.8
ggplot(data.frame(maxima), aes(maxima)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "grey80", colour = "grey50") +
  geom_vline(xintercept = mc[2:3], linetype = "dotted") +
  geom_vline(xintercept = blom_max, linetype = "dashed",
             colour = "#C8102E", linewidth = 1) +
  labs(x = "Largest z value in each simulation", y = "Density")


## -----------------------------------------------------------------------------
#| label: fig-qq
#| fig-cap: "Normal Q–Q plot: the sorted simulated values against the Blom-expected order statistics."
#| fig-width: 5
#| fig-height: 4.5
#| out-width: "60%"
ggplot(tibble(expected = blom, observed = sort(yi_all)),
       aes(expected, observed)) +
  geom_point(size = 0.9, alpha = 0.6, colour = "#041E42") +
  geom_abline(linetype = "dashed", colour = "#C8102E") +
  labs(x = "Blom-expected normal order statistic", y = "Observed log(HR)")


## -----------------------------------------------------------------------------
#| label: tbl-fwer
#| tbl-cap: "Probability of at least one false-positive result among m independent tests of true null hypotheses."
m <- c(1, 5, 10, 20, 50, 400)
kable(data.frame(m = m, fwer = 1 - 0.95^m), digits = 2,
      col.names = c("Tests (m)", "P(at least one false positive)"))


## -----------------------------------------------------------------------------
#| label: corrections
pvals <- tibble(z = yi_all / se,
                p = 2 * pnorm(abs(z), lower.tail = FALSE)) |>
  mutate(Bonferroni = p.adjust(p, "bonferroni"),
         Holm       = p.adjust(p, "holm"),
         BH         = p.adjust(p, "BH"))

n_sig <- pvals |>
  summarise(Uncorrected = sum(p < 0.05),
            Bonferroni  = sum(Bonferroni < 0.05),
            Holm        = sum(Holm < 0.05),
            `Benjamini-Hochberg` = sum(BH < 0.05))
kable(pivot_longer(n_sig, everything(), names_to = "Method",
                   values_to = "Significant (of 400)"))


## -----------------------------------------------------------------------------
#| label: fig-corrections
#| fig-cap: "Adjusted P values against rank for the 400 null comparisons. With so many tests, Bonferroni and Holm adjusted values reach 1 for almost every rank and their lines coincide. Dashed line: 0.05."
#| fig-width: 7
#| fig-height: 4.5
pvals |>
  arrange(p) |>
  mutate(rank = row_number()) |>
  select(rank, Uncorrected = p, `Benjamini-Hochberg` = BH, Holm, Bonferroni) |>
  pivot_longer(-rank, names_to = "method", values_to = "adj_p") |>
  mutate(method = factor(method, c("Uncorrected", "Benjamini-Hochberg",
                                   "Holm", "Bonferroni"))) |>
  ggplot(aes(rank, adj_p, colour = method, linetype = method)) +
  geom_line(linewidth = 0.8) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey40") +
  scale_y_log10() +
  scale_colour_brewer(palette = "Set1", name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "solid", "22"), name = NULL) +
  labs(x = "Rank (smallest to largest P value)", y = "Adjusted P value (log scale)") +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: tbl-power
#| tbl-cap: "380 null and 20 real effects (expected z = 3.5), 1000 simulations: average numbers of true and false positives at α = 0.05."
power_sim <- replicate(1000, {
  real <- rep(c(TRUE, FALSE), c(20, 380))
  z    <- rnorm(400, mean = ifelse(real, 3.5, 0))
  p    <- 2 * pnorm(abs(z), lower.tail = FALSE)
  sapply(c(Uncorrected = "none", Bonferroni = "bonferroni", Holm = "holm",
           `Benjamini-Hochberg` = "BH"), function(method) {
    sig <- p.adjust(p, method) < 0.05
    c(true_pos = sum(sig & real), false_pos = sum(sig & !real))
  })
})
power_tab <- apply(power_sim, c(2, 1), mean)
power_tab |>
  kable(digits = 1, col.names = c("True positives (of 20)", "False positives (of 380)"))


## -----------------------------------------------------------------------------
#| label: funnel-sim
set.seed(42)
n_studies <- 30
se_s  <- runif(n_studies, 0.05, 0.5)
eff_s <- rnorm(n_studies, mean = -0.25, sd = se_s)
published <- !(eff_s > 0 & se_s > 0.25)        # small studies showing harm vanish
df_all <- tibble(yi = eff_s, sei = se_s,
                 status = ifelse(published, "Published", "Unpublished (lost)"))
df_funnel <- filter(df_all, status == "Published")

res_f   <- rma(yi, sei = sei, data = df_funnel, method = "REML")   # what a reviewer sees
res_all <- rma(yi, sei = sei, data = df_all, method = "REML")      # what was actually done

# Pseudo-95% confidence limits around the pooled estimate of the published studies
se_grid <- seq(0, 0.52, length.out = 100)
funnel_lines <- tibble(se = c(se_grid, rev(se_grid)),
                       x  = c(coef(res_f) - 1.96 * se_grid,
                              rev(coef(res_f) + 1.96 * se_grid)))
ref_lines <- tibble(
  x     = c(-0.25, coef(res_all), coef(res_f)),
  which = factor(c("True effect", "Pooled, all 30 studies", "Pooled, published only"),
                 levels = c("True effect", "Pooled, all 30 studies", "Pooled, published only")))


## -----------------------------------------------------------------------------
#| label: fig-funnel
#| fig-cap: "Funnel plot of the simulated studies. Filled circles: published. Open circles: the 'ghost' studies that were done but never published. Dotted funnel: pseudo-95% limits around the pooled estimate of the published studies. Vertical lines: the true effect and the two pooled estimates."
#| fig-width: 7
#| fig-height: 5
ggplot(df_all, aes(yi, sei)) +
  geom_path(data = funnel_lines, aes(x, se), linetype = "dotted", colour = "grey40") +
  geom_vline(data = ref_lines, aes(xintercept = x, colour = which, linetype = which),
             linewidth = 0.8) +
  geom_point(aes(shape = status), size = 2.5, colour = "#041E42", stroke = 1) +
  scale_shape_manual(values = c(Published = 16, `Unpublished (lost)` = 1), name = NULL) +
  scale_colour_manual(values = c("grey20", "#2E7D32", "#C8102E"), name = NULL) +
  scale_linetype_manual(values = c("dashed", "solid", "solid"), name = NULL) +
  scale_y_reverse() +
  labs(x = "log(risk ratio)", y = "Standard error") +
  theme(legend.position = "right")


## -----------------------------------------------------------------------------
#| label: egger
egger <- regtest(res_f, model = "lm")
egger

# The classical form: z statistic against precision
egger_df  <- mutate(df_funnel, z = yi / sei, precision = 1 / sei)
egger_fit <- lm(z ~ precision, data = egger_df)
coef(summary(egger_fit))["(Intercept)", ]


## -----------------------------------------------------------------------------
#| label: fig-egger
#| fig-cap: "Egger's test drawn as a regression. Each point is a published study. Without small-study effects the fitted line would pass through the origin (dotted lines); its intercept is the measure of asymmetry."
#| fig-width: 6.5
#| fig-height: 4.5
#| out-width: "75%"
ggplot(egger_df, aes(precision, z)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
  geom_abline(intercept = coef(egger_fit)[1], slope = coef(egger_fit)[2],
              colour = "#C8102E", linewidth = 0.9) +
  geom_point(size = 2.5, colour = "#041E42") +
  annotate("point", x = 0, y = coef(egger_fit)[1], colour = "#C8102E", size = 3.5, shape = 18) +
  annotate("text", x = 0.5, y = coef(egger_fit)[1],
           label = sprintf("intercept = %.2f, P = %.3f", coef(egger_fit)[1], egger$pval),
           hjust = 0, vjust = -0.6, colour = "#C8102E") +
  expand_limits(x = 0) +
  labs(x = "Precision (1 / SE)", y = "Standardised effect (log RR / SE)")


## -----------------------------------------------------------------------------
#| label: begg
begg <- ranktest(res_f)
begg

# The quantities being correlated
fe <- rma(yi, sei = sei, data = df_funnel, method = "EE")
begg_df <- mutate(df_funnel,
                  vi = sei^2,
                  deviate = (yi - coef(fe)) / sqrt(vi - fe$se^2))


## -----------------------------------------------------------------------------
#| label: fig-begg
#| fig-cap: "Begg's test: standardised deviation of each published study from the fixed-effect estimate, against its variance. The test asks whether the ranks of the two are correlated."
#| fig-width: 6.5
#| fig-height: 4.5
#| out-width: "75%"
ggplot(begg_df, aes(vi, deviate)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
  geom_point(size = 2.5, colour = "#041E42") +
  annotate("text", x = max(begg_df$vi), y = max(begg_df$deviate),
           label = sprintf("Kendall's tau = %.2f, P = %.3f", begg$tau, begg$pval),
           hjust = 1, colour = "#C8102E") +
  labs(x = "Variance of the log risk ratio", y = "Standardised deviate")


## -----------------------------------------------------------------------------
#| label: fig-funnel-contour
#| fig-cap: "Contour-enhanced funnel plot, centred on no effect. White: not statistically significant (P > 0.10); shading: 0.10 > P > 0.05, 0.05 > P > 0.01 and P < 0.01. Open circles: the unpublished studies."
#| fig-width: 7
#| fig-height: 5
z_cut <- qnorm(c(0.95, 0.975, 0.995))            # two-sided P = 0.10, 0.05, 0.01
band <- function(z1, z2, side, label) {
  tibble(se = c(se_grid, rev(se_grid)),
         x  = side * c(z1 * se_grid, rev(z2 * se_grid)), region = label)
}
regions <- bind_rows(
  lapply(c(-1, 1), function(s) bind_rows(
    band(z_cut[1], z_cut[2], s, "0.10 > P > 0.05"),
    band(z_cut[2], z_cut[3], s, "0.05 > P > 0.01"),
    band(z_cut[3], 10,       s, "P < 0.01")) |>
      mutate(group = paste(region, s)))) |>
  mutate(region = factor(region, c("0.10 > P > 0.05", "0.05 > P > 0.01", "P < 0.01")))

ggplot(df_all, aes(yi, sei)) +
  geom_polygon(data = regions, aes(x, se, fill = region, group = group)) +
  geom_vline(xintercept = 0, colour = "grey30") +
  geom_point(aes(shape = status), size = 2.5, colour = "#041E42", stroke = 1) +
  scale_fill_manual(values = c("grey85", "grey70", "grey55"), name = NULL) +
  scale_shape_manual(values = c(Published = 16, `Unpublished (lost)` = 1), name = NULL) +
  scale_y_reverse() +
  coord_cartesian(xlim = c(-1.3, 1.3)) +
  labs(x = "log(risk ratio)", y = "Standard error")


## -----------------------------------------------------------------------------
#| label: lost-sig
lost_p <- with(filter(df_all, status != "Published"), 2 * pnorm(-abs(yi / sei)))


## -----------------------------------------------------------------------------
#| label: trimfill
tf <- trimfill(res_f)
tf_df <- tibble(yi = as.numeric(tf$yi), sei = sqrt(tf$vi),
                status = ifelse(tf$fill, "Imputed by trim and fill", "Published")) |>
  bind_rows(filter(df_all, status != "Published"))


## -----------------------------------------------------------------------------
#| label: fig-trimfill
#| fig-cap: "Trim and fill. Open triangles are the studies imputed by the method; open circles are the studies that were really lost. Imputed studies are assumptions, not data."
#| fig-width: 7
#| fig-height: 5
ggplot(tf_df, aes(yi, sei, shape = status)) +
  geom_vline(xintercept = c(-0.25, coef(tf)), linetype = c("dashed", "solid"),
             colour = c("grey20", "#E69F00"), linewidth = 0.8) +
  geom_point(size = 2.5, colour = "#041E42", stroke = 1) +
  scale_shape_manual(values = c(Published = 16, `Imputed by trim and fill` = 2,
                                `Unpublished (lost)` = 1), name = NULL) +
  scale_y_reverse() +
  labs(x = "log(risk ratio)", y = "Standard error",
       caption = "Dashed: true effect. Orange: trim-and-fill estimate.")


## -----------------------------------------------------------------------------
#| label: fig-labbe
#| fig-cap: "L'Abbé plot of the BCG trials. Point area is proportional to trial size. Dashed line: no effect. Solid line: the pooled random-effects risk ratio."
#| fig-width: 6
#| fig-height: 6
#| out-width: "65%"
labbe(res_bcg, transf = exp, xlab = "Risk in control arm",
      ylab = "Risk in vaccine arm")


## -----------------------------------------------------------------------------
#| label: tbl-radial-resid
#| tbl-cap: "Standardised residuals of the BCG trials from the common-effect model, largest first. Trials beyond ±1.96 lie outside the 95% bounds of the Galbraith plot."
res_bcg_ce <- rma(yi, vi, data = bcg, method = "EE")   # common-effect model
# radial(res_bcg_ce)                                   # metafor's one-line version

galb <- tibble(study     = attr(bcg$yi, "slab"),
               precision = 1 / sqrt(bcg$vi),
               z         = bcg$yi / sqrt(bcg$vi),
               resid     = rstandard(res_bcg_ce)$z) |>
  mutate(outside = abs(resid) > 1.96)
outside <- galb$study[galb$outside]

galb |>
  arrange(desc(abs(resid))) |>
  select(study, resid, outside) |>
  kable(digits = 2, col.names = c("Trial", "Standardised residual", "Beyond ±1.96?"))


## -----------------------------------------------------------------------------
#| label: fig-radial
#| fig-cap: "Galbraith (radial) plot of the BCG trials. Solid line: common-effect estimate (its slope); dashed lines: ±1.96 bounds. Red, labelled: trials with standardised residuals beyond ±1.96."
#| fig-width: 7.5
#| fig-height: 5.5
ggplot(galb, aes(precision, z)) +
  geom_abline(intercept = 0, slope = coef(res_bcg_ce), colour = "#041E42") +
  geom_abline(intercept = c(-1.96, 1.96), slope = coef(res_bcg_ce),
              linetype = "dashed", colour = "grey40") +
  geom_point(aes(colour = outside), size = 2.8) +
  ggrepel::geom_text_repel(data = filter(galb, outside), aes(label = study),
                           colour = "#C8102E", size = 3.5, seed = 1) +
  scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#C8102E"), guide = "none") +
  expand_limits(x = 0, y = 0) +
  labs(x = "Precision (1 / SE)", y = "Standardised effect (log RR / SE)")


## -----------------------------------------------------------------------------
#| label: fig-rob-traffic
#| fig-cap: "Traffic-light plot of RoB 2 judgements for five example trials."
#| fig-width: 6
#| fig-height: 4
library(robvis)
rob_traffic_light(data_rob2[1:5, ], tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: fig-rob-summary
#| fig-cap: "Summary of RoB 2 judgements across the example trials."
#| fig-width: 8
#| fig-height: 3
rob_summary(data_rob2, tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: obit-data
library(survival)
obits <- read.csv("data/cmaj_obituaries.csv", stringsAsFactors = FALSE) |>
  filter(!is.na(age))
by_school <- obits |>
  filter(!is.na(school)) |>
  group_by(school) |>
  summarise(n = n(), mean_age = mean(age), sem = sd(age) / sqrt(n)) |>
  filter(n >= 15) |>
  mutate(school = ifelse(school == "graduated medical school", "School not named", school),
         lo = mean_age - qt(0.975, n - 1) * sem,        # mean +/- t(0.975) x SEM
         hi = mean_age + qt(0.975, n - 1) * sem,
         label = forcats::fct_reorder(paste0(school, " (", n, ")"), mean_age))


## -----------------------------------------------------------------------------
#| label: fig-obit-forest
#| fig-cap: "Mean age at death, with 95% confidence interval, of physicians whose obituaries appeared in CMAJ from 2023, by medical school (schools with at least 15 deaths; number of deaths in brackets)."
#| fig-width: 8.5
#| fig-height: 6.5
ggplot(by_school, aes(mean_age, label)) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.7) +
  geom_point(size = 2.5, colour = "#041E42") +
  scale_x_continuous(limits = c(40, 100), breaks = seq(40, 100, 10)) +
  labs(x = "Mean age at death (years)", y = NULL)


## -----------------------------------------------------------------------------
#| label: obit-sim
set.seed(2026)
g0 <- -10.8; g1 <- 0.095          # hazard of death at age a: exp(g0 + g1 * a), same for all
r_age_death <- function(a0) {     # age at death, given alive at age a0 (inverse CDF)
  log(exp(g1 * a0) - g1 * log(runif(length(a0))) / exp(g0)) / g1
}
groups <- tibble::tribble(
  ~group,                                    ~first, ~last, ~per_year,
  "Old school (graduates since 1900)",         1900,  2020,        60,
  "New school (first graduates 1972)",         1972,  2020,        60,
  "UK graduates who emigrated 1948–1975",      1948,  1975,        25,
  "Overseas graduates arriving 1980–2015",     1980,  2015,        25)
docs <- groups |>
  rowwise() |>
  reframe(group, grad_year = rep(first:last, each = per_year)) |>
  mutate(grad_age   = rnorm(n(), 25, 1.5),
         death_age  = r_age_death(grad_age),
         death_year = grad_year - grad_age + death_age,
         group      = factor(group, levels = groups$group))

window <- filter(docs, death_year >= 2023, death_year < 2026)   # the "obituary" sample
sim_tab <- window |>
  group_by(group) |>
  summarise(n = n(), mean = mean(death_age),
            lo = mean - qt(0.975, n - 1) * sd(death_age) / sqrt(n),
            hi = mean + qt(0.975, n - 1) * sd(death_age) / sqrt(n))
le25 <- mean(r_age_death(rep(25, 1e5)))   # true life expectancy at 25: the same for all


## -----------------------------------------------------------------------------
#| label: fig-obit-sim
#| fig-cap: "Simulated mean age at death, deaths in 2023 to 2025, when every group has identical mortality. Dashed green line: the true life expectancy at age 25, the same for every group."
#| fig-width: 8.5
#| fig-height: 3.2
ggplot(sim_tab, aes(mean, forcats::fct_reorder(paste0(group, " (", n, ")"), mean))) +
  geom_vline(xintercept = le25, colour = "#2E7D32", linetype = "dashed", linewidth = 1) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 1) +
  geom_point(size = 3, colour = "#041E42") +
  coord_cartesian(xlim = c(55, 95)) +
  labs(x = "Mean age at death (simulated)", y = NULL)


## -----------------------------------------------------------------------------
#| label: fig-obit-km
#| fig-cap: "Survival of the four simulated groups, followed from graduation with age as the time scale. Where the groups overlap in age, their curves coincide."
#| fig-width: 8.5
#| fig-height: 3.5
end_age <- pmin(docs$death_age, 2025.99 - (docs$grad_year - docs$grad_age))
cohort  <- docs |>
  mutate(exit = end_age, died = as.integer(death_age <= end_age)) |>
  filter(exit > grad_age)                        # alive after graduation, before 2026
fit_km <- survfit(Surv(grad_age, exit, died) ~ group, data = cohort)
km <- tibble(age = fit_km$time, surv = fit_km$surv, n_risk = fit_km$n.risk,
             group = rep(levels(cohort$group), fit_km$strata)) |>
  filter(n_risk >= 20, age >= 40)

ggplot(km, aes(age, surv, colour = group)) +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = c("#041E42", "#C8102E", "#E69F00", "#2E7D32")) +
  labs(x = "Age (years)", y = "Proportion still alive", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")


## -----------------------------------------------------------------------------
#| label: fig-obit-real
#| fig-cap: "Age at death against year of graduation, CMAJ obituaries. Grey line: a single regression line for all schools."
#| fig-width: 8.5
#| fig-height: 4.5
obits_gy <- obits |>
  filter(!is.na(grad_year)) |>
  mutate(school_group = case_when(
    school %in% c("McMaster University", "University of Calgary") ~ "New Canadian schools (McMaster, Calgary)",
    country %in% c("England", "Scotland", "Ireland", "Northern Ireland", "Wales") ~ "UK and Irish schools",
    country == "Not named" ~ "School not named",
    TRUE ~ "Other schools"))
fit_gy    <- lm(age ~ grad_year, data = obits_gy)
resid_grp <- obits_gy |>
  mutate(res = resid(fit_gy)) |>
  group_by(school_group) |>
  summarise(n = n(), mean_residual = mean(res))

ggplot(obits_gy, aes(grad_year, age, colour = school_group)) +
  geom_point(alpha = 0.6, size = 1.6) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "grey30", linewidth = 0.8) +
  scale_colour_manual(values = c("#041E42", "#C8102E", "#E69F00", "#2E7D32")) +
  labs(x = "Year of graduation", y = "Age at death", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")


## -----------------------------------------------------------------------------
#| label: tbl-scurvy-raw
#| tbl-cap: "Lind's scurvy trial: the raw data."
scurvy <- medicaldata::scurvy

# Colour each symptom cell by severity: green (none) to red (severe)
severity_col <- c("0" = "#C8E6C9", "1" = "#FFF59D", "2" = "#FFCC80", "3" = "#EF9A9A")
fit_col      <- c("0" = "#EF9A9A", "1" = "#C8E6C9")
colour_cell  <- function(x, pal) {
  kableExtra::cell_spec(x, background = pal[substr(as.character(x), 1, 1)])
}

scurvy |>
  select(-dosing_regimen_for_scurvy) |>
  mutate(across(ends_with("_d6") & !starts_with("fit"), ~ colour_cell(.x, severity_col)),
         fit_for_duty_d6 = colour_cell(fit_for_duty_d6, fit_col)) |>
  kable(escape = FALSE)


## -----------------------------------------------------------------------------
#| label: tbl-scurvy-summary
#| tbl-cap: "Lind's scurvy trial, summarised: mean symptom score at day 6 (four symptoms, each 0 to 3) and number fit for duty, by treatment."
grade <- function(x) as.integer(substr(as.character(x), 1, 1))
scurvy |>
  mutate(score = grade(gum_rot_d6) + grade(skin_sores_d6) +
                 grade(weakness_of_the_knees_d6) + grade(lassitude_d6),
         fit = grade(fit_for_duty_d6)) |>
  group_by(Treatment = treatment) |>
  summarise(Patients = n(),
            `Mean symptom score (0-12)` = mean(score),
            `Fit for duty` = sum(fit)) |>
  arrange(`Mean symptom score (0-12)`) |>
  kable(digits = 1)

