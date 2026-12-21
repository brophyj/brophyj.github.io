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
#| code-fold: true
#| code-summary: "Code that creates the estimates (open after answering the questions)"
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
  outcome_f = factor(outcome, levels = rev(outcomes)))   # rev() so ADHD is the top row
# print(df)   # the eight estimates and 95% CIs drawn in @fig-test (not printed, to keep the test fair)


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
# escalc() (metafor) adds yi (log risk ratio) and vi (its variance) to the data
bcg <- escalc(measure = "RR",
              ai = tpos, bi = tneg, ci = cpos, di = cneg,
              data = dat.bcg,
              slab = paste(author, year))
# rma() (metafor) fits the random-effects meta-analysis.
# Fitting from the raw counts (rather than yi and vi) keeps the arm-level
# data in the model object, which metafor's labbe() needs (@sec-viz-labbe)
res_bcg <- rma(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
               data = dat.bcg, slab = paste(author, year), method = "REML")
# print(bcg)       # the 13 trials with yi and vi added, used in every BCG plot below
# print(res_bcg)   # full model summary; the pooled RR is quoted after @fig-bcg-ggplot, I^2 in @sec-viz-galbraith


## -----------------------------------------------------------------------------
#| label: fig-bcg-ggplot
#| fig-cap: "Forest plot of the BCG trials drawn with ggplot2. Trials in red have a confidence interval that excludes no effect. The dotted line through the diamond is the 95% prediction interval."
#| fig-width: 8
#| fig-height: 5.5
# predict() on an rma model (metafor) returns, on the log scale, the pooled estimate
# (pred), its 95% CI (ci.lb, ci.ub) and the 95% prediction interval (pi.lb, pi.ub)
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
# metabin() (meta) computes the risk ratios and fits the meta-analysis in one call
m_bcg <- metabin(event.e = tpos, n.e = tpos + tneg,       # vaccine arm: cases, total
                 event.c = cpos, n.c = cpos + cneg,       # control arm: cases, total
                 studlab = paste(author, year), data = dat.bcg,
                 sm = "RR", method.tau = "REML",          # risk ratio, REML as in rma()
                 common = FALSE, random = TRUE,           # random-effects model only
                 prediction = TRUE)                       # add the prediction interval
# print(m_bcg)   # full model summary; the same numbers appear in the plot
forest(m_bcg)


## -----------------------------------------------------------------------------
#| label: fig-reveal
#| fig-cap: "All 400 simulated log hazard ratios. Every true effect is zero, and the red points are the eight shown in the forest plot."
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
blom_max <- qnorm((n - 0.375) / (n + 0.25))                 # expected largest of 400
blom     <- qnorm((seq_len(n) - 0.375) / (n + 0.25))        # every order statistic
kable(data.frame(n = n, blom_max = blom_max), digits = 2,
      col.names = c("Number of null z values (n)", "Expected largest value (Blom)"),
      caption = "Blom's expected maximum of 400 standard normal values.")


## -----------------------------------------------------------------------------
#| label: tbl-blom
#| tbl-cap: "Expected order statistics of 400 standard normal values from the naive plotting position, Blom's formula and simulation."
k_show  <- c(1, 2, 10, 200, 391, 399, 400)
# replicate() repeats an expression and collects the results: here a 7 x 5000 matrix
sorted  <- replicate(5000, sort(rnorm(n))[k_show])
kable(data.frame(k = k_show,
                 naive = qnorm(k_show / n),
                 blom  = qnorm((k_show - 0.375) / (n + 0.25)),
                 simulated = rowMeans(sorted)),
      digits = 2,
      col.names = c("Rank k", "Naive Φ⁻¹(k/n)", "Blom", "Simulated mean"))


## -----------------------------------------------------------------------------
#| label: monte-carlo
maxima <- replicate(5000, max(rnorm(n)))
mc <- c(mean = mean(maxima), quantile(maxima, c(0.025, 0.975)))
kable(t(mc), digits = 2,
      col.names = c("Mean of the maxima", "2.5th percentile", "97.5th percentile"),
      caption = "Largest of 400 standard normal values, summarised over 5000 simulations.")


## -----------------------------------------------------------------------------
#| label: fig-maxima
#| fig-cap: "Distribution of the largest of 400 standard normal values, in 5000 simulations. The red dashed line is Blom's approximation and the dotted lines mark the empirical 95% range."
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
#| fig-cap: "Normal Q–Q plot of the sorted simulated values against the Blom-expected order statistics."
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
                p = 2 * pnorm(abs(z), lower.tail = FALSE)) |>   # two-sided P value
  mutate(Bonferroni = p.adjust(p, "bonferroni"),
         Holm       = p.adjust(p, "holm"),
         BH         = p.adjust(p, "BH"))

n_sig <- pvals |>
  summarise(Uncorrected = sum(p < 0.05),
            Bonferroni  = sum(Bonferroni < 0.05),
            Holm        = sum(Holm < 0.05),
            `Benjamini-Hochberg` = sum(BH < 0.05))
# pivot_longer() (tidyr) turns the one-row summary into one row per method
kable(pivot_longer(n_sig, everything(), names_to = "Method",
                   values_to = "Significant (of 400)"),
      caption = "Number of the 400 null comparisons declared significant at 0.05, by correction method.")


## -----------------------------------------------------------------------------
#| label: tbl-adjust-toy
#| tbl-cap: "Five P values adjusted by hand and by p.adjust(). Values below 0.05 are declared significant."
p_toy <- c(0.001, 0.008, 0.012, 0.035, 0.30)      # already sorted, m = 5
m_toy <- length(p_toy); i <- seq_len(m_toy)
holm_hand <- pmin(1, cummax((m_toy - i + 1) * p_toy))        # cummax(): running maximum
bh_hand   <- pmin(1, rev(cummin(rev(m_toy * p_toy / i))))    # cummin() from the top down
kable(data.frame(i, p_toy,
                 bonf = p.adjust(p_toy, "bonferroni"),
                 holm_hand, holm = p.adjust(p_toy, "holm"),
                 bh_hand,   bh   = p.adjust(p_toy, "BH")),
      digits = 3,
      col.names = c("Rank i", "P", "Bonferroni (5p)", "Holm by hand", "Holm, p.adjust",
                    "BH by hand", "BH, p.adjust"))


## -----------------------------------------------------------------------------
#| label: fig-corrections
#| fig-cap: "Adjusted P values against rank for the 400 null comparisons. With so many tests, Bonferroni and Holm adjusted values reach 1 for almost every rank and their lines coincide. The dashed line marks 0.05."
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
#| tbl-cap: "380 null and 20 real effects (expected z = 3.5) in 1000 simulations, with the average numbers of true and false positives at α = 0.05."
power_sim <- replicate(1000, {
  real <- rep(c(TRUE, FALSE), c(20, 380))
  z    <- rnorm(400, mean = ifelse(real, 3.5, 0))
  p    <- 2 * pnorm(abs(z), lower.tail = FALSE)
  sapply(c(Uncorrected = "none", Bonferroni = "bonferroni", Holm = "holm",
           `Benjamini-Hochberg` = "BH"), function(method) {
    sig <- p.adjust(p, method) < 0.05
    c(true_pos = sum(sig & real), false_pos = sum(sig & !real))
  })
})                                            # a 2 x 4 x 1000 array
power_tab <- apply(power_sim, c(2, 1), mean)  # average over simulations: 4 methods x 2 counts
data.frame(Method = rownames(power_tab), power_tab) |>
  kable(digits = 1, row.names = FALSE,
        col.names = c("Method", "True positives (of 20)", "False positives (of 380)"))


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
# print(res_f); print(res_all)   # the two pooled estimates, quoted after @fig-funnel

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
#| fig-cap: "Funnel plot of the simulated studies. Filled circles are published studies and open circles the 'ghost' studies that were done but never published. The dotted funnel marks pseudo-95% limits around the pooled estimate of the published studies, and the vertical lines mark the true effect and the two pooled estimates."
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
# regtest() (metafor): Egger's regression test, here as an ordinary weighted regression
egger <- regtest(res_f, model = "lm")
# print(egger)   # metafor's print-out; the same numbers are in the first row of the table

# The classical form: z statistic against precision
egger_df  <- mutate(df_funnel, z = yi / sei, precision = 1 / sei)
egger_fit <- lm(z ~ precision, data = egger_df)

rbind(coef(summary(egger$fit))["Xsei", ],                 # metafor, weighted form
      coef(summary(egger_fit))["(Intercept)", ]) |>       # classical form
  as.data.frame() |>
  mutate(Form = c("metafor regtest(), coefficient of SE",
                  "Classical lm(z ~ precision), intercept"), .before = 1) |>
  kable(digits = 3, row.names = FALSE,
        col.names = c("Form of Egger's test", "Estimate", "Standard error", "t", "P"),
        caption = sprintf("Egger's test on the %d published studies, in its two equivalent forms.", res_f$k))


## -----------------------------------------------------------------------------
#| label: fig-egger
#| fig-cap: "Egger's test drawn as a regression. Each point is a published study. Without small-study effects the fitted line would pass through the origin, where the dotted lines cross, so its intercept is the measure of asymmetry."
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
# ranktest() (metafor): Begg's rank correlation test
begg <- ranktest(res_f)
# print(begg)   # metafor's print-out; tau and P are in the first row of the table

# The quantities being correlated
fe <- rma(yi, sei = sei, data = df_funnel, method = "EE")   # fixed-effect ("equal effects") model
begg_df <- mutate(df_funnel,
                  vi = sei^2,
                  deviate = (yi - coef(fe)) / sqrt(vi - fe$se^2))   # standardised deviation

kable(data.frame(
  Source = c("metafor ranktest()", "By hand, cor(deviate, vi, method = \"kendall\")"),
  tau    = c(begg$tau, cor(begg_df$deviate, begg_df$vi, method = "kendall")),
  P      = c(sprintf("%.3f", begg$pval), "(not computed)")),
  digits = 3, row.names = FALSE, col.names = c("Source", "Kendall's τ", "P"),
  caption = sprintf("Begg's test on the %d published studies, from metafor and by hand.", res_f$k))


## -----------------------------------------------------------------------------
#| label: fig-begg
#| fig-cap: "Begg's test, showing the standardised deviation of each published study from the fixed-effect estimate against its variance. The test asks whether the ranks of the two are correlated."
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
#| fig-cap: "Contour-enhanced funnel plot, centred on no effect. White marks results that are not statistically significant (P > 0.10), and the shading marks 0.10 > P > 0.05, 0.05 > P > 0.01 and P < 0.01. Open circles are the unpublished studies."
#| fig-width: 7
#| fig-height: 5
z_cut <- qnorm(c(0.95, 0.975, 0.995))            # two-sided P = 0.10, 0.05, 0.01

# band(): takes two z values (z1 < z2), a side (-1 = left, +1 = right) and a label,
# and returns the corners of the polygon between the lines x = z1*SE and x = z2*SE
# over the SE grid, i.e. the region where a study's two-sided P lies between the
# two cut-offs. Needed because ggplot2 draws shaded regions as polygons.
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
small_pub_p <- with(filter(df_all, status == "Published", sei > 0.25),
                    2 * pnorm(-abs(yi / sei)))
kable(data.frame(
  Group = c("Unpublished (lost)", "Published, SE above 0.25"),
  n     = c(length(lost_p), length(small_pub_p)),
  shaded = c(sum(lost_p < 0.10), sum(small_pub_p < 0.10)),
  minp  = c(min(lost_p), min(small_pub_p))),
  digits = 3,
  col.names = c("Studies", "Number", "Number in shaded region (P < 0.10)", "Smallest P"),
  caption = "Statistical significance of the lost studies and of the published small studies.")


## -----------------------------------------------------------------------------
#| label: trimfill
# trimfill() (metafor): returns the model refitted with the imputed studies added;
# tf$k0 is the estimated number of missing studies, tf$fill flags the imputed ones
tf <- trimfill(res_f)
# print(tf)   # adjusted model; k0 and the adjusted pooled estimate are quoted below
tf_df <- tibble(yi = as.numeric(tf$yi), sei = sqrt(tf$vi),
                status = ifelse(tf$fill, "Imputed by trim and fill", "Published")) |>
  bind_rows(filter(df_all, status != "Published"))


## -----------------------------------------------------------------------------
#| label: fig-trimfill
#| fig-cap: "Trim and fill. Open triangles are the studies imputed by the method and open circles are the studies that were really lost. Imputed studies are assumptions, not data."
#| fig-width: 7
#| fig-height: 5
ggplot(tf_df, aes(yi, sei, shape = status)) +
  geom_vline(xintercept = c(-0.25, coef(tf)), linetype = c("dashed", "solid"),
             colour = c("grey20", "#E69F00"), linewidth = 0.8) +
  geom_point(size = 2.5, colour = "#041E42", stroke = 1) +
  scale_shape_manual(values = c(Published = 16, `Imputed by trim and fill` = 2,
                                `Unpublished (lost)` = 1), name = NULL) +
  scale_y_reverse() +
  annotate("text", x = c(-0.25, coef(tf)), y = c(0.02, 0.06), hjust = c(1.05, -0.05),
           label = c(sprintf("true %.2f", -0.25), sprintf("trim and fill %.2f", coef(tf))),
           colour = c("grey20", "#E69F00"), size = 3.5) +
  labs(x = "log(risk ratio)", y = "Standard error",
       caption = "The dashed line is the true effect and the orange line the trim-and-fill estimate (log scale).")


## -----------------------------------------------------------------------------
#| label: fig-labbe
#| fig-cap: "L'Abbé plot of the BCG trials, on logarithmic axes. Point size increases with trial size and colour shows absolute latitude. The dashed line marks no effect and the solid line the pooled random-effects risk ratio."
#| fig-width: 6.5
#| fig-height: 6
#| out-width: "70%"
# labbe(res_bcg, transf = exp)   # metafor's one-line version (base graphics)
labbe_df <- dat.bcg |>
  mutate(risk_c = cpos / (cpos + cneg),            # risk in the control arm
         risk_t = tpos / (tpos + tneg),            # risk in the vaccine arm
         n_total = tpos + tneg + cpos + cneg)
ggplot(labbe_df, aes(risk_c, risk_t)) +
  # on log10 axes, y = RR * x becomes log10(y) = log10(x) + log10(RR): slope 1
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40") +
  geom_abline(intercept = log10(exp(coef(res_bcg))), slope = 1, colour = "#041E42") +
  geom_point(aes(size = n_total, colour = ablat), alpha = 0.8) +
  scale_size(range = c(2.5, 9), guide = "none") +
  scale_colour_viridis_c(name = "Absolute\nlatitude", direction = -1) +
  scale_x_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3)) +
  scale_y_log10(breaks = c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3)) +
  coord_equal(xlim = c(0.001, 0.3), ylim = c(0.001, 0.3)) +
  labs(x = "Risk in control arm (log scale)", y = "Risk in vaccine arm (log scale)")


## -----------------------------------------------------------------------------
#| label: labbe-latitude
rho_lat <- cor(labbe_df$risk_c, labbe_df$ablat, method = "spearman")
# print(rho_lat)   # Spearman correlation, quoted in the text below


## -----------------------------------------------------------------------------
#| label: tbl-radial-resid
#| tbl-cap: "Standardised residuals of the BCG trials from the common-effect model, largest first. Trials beyond ±1.96 lie outside the 95% bounds of the Galbraith plot."
res_bcg_ce <- rma(yi, vi, data = bcg, method = "EE")   # common-effect ("equal effects") model
# radial(res_bcg_ce)                                   # metafor's one-line version

# rstandard() (metafor) returns standardised residuals; $z holds the values
galb <- tibble(study     = attr(bcg$yi, "slab"),
               precision = 1 / sqrt(bcg$vi),
               z         = bcg$yi / sqrt(bcg$vi),
               resid     = rstandard(res_bcg_ce)$z) |>
  mutate(outside = abs(resid) > 1.96)
outside <- galb$study[galb$outside]

galb |>
  arrange(desc(abs(resid))) |>
  select(study, resid, outside) |>
  mutate(outside = ifelse(outside, "Yes", "No")) |>
  kable(digits = 2, col.names = c("Trial", "Standardised residual", "Beyond ±1.96?"))


## -----------------------------------------------------------------------------
#| label: fig-radial
#| fig-cap: "Galbraith (radial) plot of the BCG trials. The solid line is the common-effect estimate (its slope) and the dashed lines are the ±1.96 bounds. Trials in red, labelled, have standardised residuals beyond ±1.96."
#| fig-width: 7.5
#| fig-height: 5.5
ggplot(galb, aes(precision, z)) +
  geom_abline(intercept = 0, slope = coef(res_bcg_ce), colour = "#041E42") +
  geom_abline(intercept = c(-1.96, 1.96), slope = coef(res_bcg_ce),
              linetype = "dashed", colour = "grey40") +
  geom_point(aes(colour = outside), size = 2.8) +
  # geom_text_repel() (ggrepel): text labels that avoid each other and the points
  ggrepel::geom_text_repel(data = filter(galb, outside), aes(label = study),
                           colour = "#C8102E", size = 3.5, seed = 1) +
  scale_colour_manual(values = c(`FALSE` = "grey45", `TRUE` = "#C8102E"), guide = "none") +
  expand_limits(x = 0, y = 0) +
  labs(x = "Precision (1 / SE)", y = "Standardised effect (log RR / SE)")


## -----------------------------------------------------------------------------
#| label: tbl-sglt2-resid
#| tbl-cap: "Standardised residuals of the four SGLT2 inhibitor trials from the common-effect model."
sglt2 <- data.frame(
  study    = c("EMPEROR-Reduced 2020", "DAPA-HF 2019",
               "EMPEROR-Preserved 2021", "DELIVER 2022"),
  events_I = c(361, 386, 415, 512),  n_I = c(1863, 2373, 2997, 3131),
  events_C = c(462, 502, 511, 610),  n_C = c(1867, 2371, 2991, 3132))
sglt2_es <- escalc(measure = "RR", ai = events_I, n1i = n_I, ci = events_C, n2i = n_C,
                   data = sglt2, slab = study)
res_sglt2_ce <- rma(yi, vi, data = sglt2_es, method = "EE")
kable(data.frame(Trial = sglt2$study, resid = rstandard(res_sglt2_ce)$z),
      digits = 2, col.names = c("Trial", "Standardised residual"))


## -----------------------------------------------------------------------------
#| label: fig-rob-traffic
#| fig-cap: "Traffic-light plot of RoB 2 judgements for five example trials."
#| fig-width: 6
#| fig-height: 4
library(robvis)
# rob_traffic_light() (robvis): one row per study, one coloured circle per domain
rob_traffic_light(data_rob2[1:5, ], tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: fig-rob-summary
#| fig-cap: "Summary of RoB 2 judgements across the example trials."
#| fig-width: 8
#| fig-height: 3
# rob_summary() (robvis): stacked bars of the proportion of studies at each level of risk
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
         # fct_reorder() (forcats): order the schools by mean age for plotting
         label = forcats::fct_reorder(paste0(school, " (", n, ")"), mean_age))
# print(by_school)   # one row per school: n, mean age at death and 95% CI, as plotted below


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
#| label: tbl-obit-gradyear
#| tbl-cap: "Year of graduation of the physicians in the CMAJ obituaries, by school group."
obits_gy <- obits |>
  filter(!is.na(grad_year)) |>
  mutate(school_group = case_when(
    school %in% c("McMaster University", "University of Calgary") ~ "New Canadian schools (McMaster, Calgary)",
    country %in% c("England", "Scotland", "Ireland", "Northern Ireland", "Wales") ~ "UK and Irish schools",
    country == "Not named" ~ "School not named",
    TRUE ~ "Other schools"))
gy_tab <- obits_gy |>
  group_by(school_group) |>
  summarise(n = n(), median = median(grad_year),
            q1 = quantile(grad_year, 0.25), q3 = quantile(grad_year, 0.75))
kable(gy_tab, digits = 0,
      col.names = c("School group", "Deaths", "Median year of graduation",
                    "25th percentile", "75th percentile"))


## -----------------------------------------------------------------------------
#| label: obit-gompertz
g0 <- -10.8; g1 <- 0.095          # hazard of death at age a: exp(g0 + g1 * a), same for all

# r_age_death(): takes a vector of current ages a0 (people known to be alive at a0)
# and returns one simulated age at death for each, by inverting the Gompertz
# survival function. Needed to give every simulated physician the same mortality.
r_age_death <- function(a0) {
  log(exp(g1 * a0) - g1 * log(runif(length(a0))) / exp(g0)) / g1
}

set.seed(1)                        # toy example only; the simulation below sets its own seed
toy_age <- c(25, 50, 80)
kable(data.frame(age    = toy_age,
                 hazard = exp(g0 + g1 * toy_age),
                 draws  = sapply(toy_age, function(a)
                   paste(sprintf("%.0f", r_age_death(rep(a, 3))), collapse = ", "))),
      digits = 4,
      col.names = c("Alive at age", "Hazard (approx. annual risk of death)",
                    "Three simulated ages at death"),
      caption = "The Gompertz model on a small example.")


## -----------------------------------------------------------------------------
#| label: obit-sim
set.seed(2026)
# tribble() (tibble): type a small table row by row
groups <- tibble::tribble(
  ~group,                                    ~first, ~last, ~per_year,
  "Old school (graduates since 1900)",         1900,  2020,        60,
  "New school (first graduates 1972)",         1972,  2020,        60,
  "UK graduates who emigrated 1948–1975",      1948,  1975,        25,
  "Overseas graduates arriving 1980–2015",     1980,  2015,        25)
docs <- groups |>
  rowwise() |>
  # reframe() (dplyr): one output row per graduate (per_year rows for each year)
  reframe(group, grad_year = rep(first:last, each = per_year)) |>
  mutate(grad_age   = rnorm(n(), 25, 1.5),
         death_age  = r_age_death(grad_age),
         death_year = grad_year - grad_age + death_age,   # birth year + age at death
         group      = factor(group, levels = groups$group))

window <- filter(docs, death_year >= 2023, death_year < 2026)   # the "obituary" sample
sim_tab <- window |>
  group_by(group) |>
  summarise(n = n(), mean = mean(death_age),
            lo = mean - qt(0.975, n - 1) * sd(death_age) / sqrt(n),
            hi = mean + qt(0.975, n - 1) * sd(death_age) / sqrt(n))
le25 <- mean(r_age_death(rep(25, 1e5)))   # true life expectancy at 25: the same for all
# print(sim_tab)   # deaths in the window and mean age at death by group, as plotted below


## -----------------------------------------------------------------------------
#| label: fig-obit-sim
#| fig-cap: "Simulated mean age at death, deaths in 2023 to 2025, when every group has identical mortality. The dashed green line marks the true life expectancy at age 25, the same for every group."
#| fig-width: 8.5
#| fig-height: 3.2
ggplot(sim_tab, aes(mean, forcats::fct_reorder(paste0(group, " (", n, ")"), mean))) +
  geom_vline(xintercept = le25, colour = "#2E7D32", linetype = "dashed", linewidth = 1) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 1) +
  geom_point(size = 3, colour = "#041E42") +
  coord_cartesian(xlim = c(55, 95)) +
  labs(x = "Mean age at death (simulated)", y = NULL)


## -----------------------------------------------------------------------------
#| label: tbl-km-toy
#| tbl-cap: "Three hypothetical graduates in the form a survival analysis needs."
kable(data.frame(
  Graduate = c("A", "B", "C"),
  entry = c(25, 26, 24), exit = c(80, 52, 91), died = c(1, 0, 1),
  Meaning = c("Graduated at 25, died at 80",
              "Graduated at 26, alive at 52 at the end of 2025 (censored)",
              "Graduated at 24, died at 91")),
  col.names = c("Graduate", "Entry age", "Exit age", "Died (1 = yes)", "Meaning"))


## -----------------------------------------------------------------------------
#| label: fig-obit-km
#| fig-cap: "Survival of the four simulated groups, followed from graduation with age as the time scale. Where the groups overlap in age, their curves coincide."
#| fig-width: 8.5
#| fig-height: 3.5
end_age <- pmin(docs$death_age, 2025.99 - (docs$grad_year - docs$grad_age))
cohort  <- docs |>
  mutate(exit = end_age, died = as.integer(death_age <= end_age)) |>
  filter(exit > grad_age)                        # alive after graduation, before 2026
# Surv(entry, exit, event) and survfit() (survival): Kaplan-Meier curves with delayed entry
fit_km <- survfit(Surv(grad_age, exit, died) ~ group, data = cohort)
km <- tibble(age = fit_km$time, surv = fit_km$surv, n_risk = fit_km$n.risk,
             group = rep(levels(cohort$group), fit_km$strata)) |>
  filter(n_risk >= 20, age >= 40)                # drop ages with fewer than 20 at risk

ggplot(km, aes(age, surv, colour = group)) +
  geom_step(linewidth = 1) +
  scale_colour_manual(values = c("#041E42", "#C8102E", "#E69F00", "#2E7D32")) +
  labs(x = "Age (years)", y = "Proportion still alive", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")


## -----------------------------------------------------------------------------
#| label: fig-obit-real
#| fig-cap: "Age at death against year of graduation, CMAJ obituaries. The grey line is a single regression line for all schools."
#| fig-width: 8.5
#| fig-height: 4.5
fit_gy    <- lm(age ~ grad_year, data = obits_gy)
resid_grp <- obits_gy |>
  mutate(res = resid(fit_gy)) |>          # distance of each death from the common line
  group_by(school_group) |>
  summarise(n = n(), mean_residual = mean(res))

ggplot(obits_gy, aes(grad_year, age, colour = school_group)) +
  geom_point(data = filter(obits_gy, school_group == "Other schools"),
             alpha = 0.5, size = 1.4) +                         # background layer
  geom_point(data = filter(obits_gy, school_group != "Other schools"),
             alpha = 0.8, size = 1.8) +                         # named groups on top
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, colour = "grey30", linewidth = 0.8) +
  scale_colour_manual(values = c("New Canadian schools (McMaster, Calgary)" = "#C8102E",
                                 "Other schools" = "grey80",
                                 "School not named" = "#E69F00",
                                 "UK and Irish schools" = "#041E42")) +
  labs(x = "Year of graduation", y = "Age at death", colour = NULL) +
  theme(legend.position = "bottom", legend.direction = "vertical")


## -----------------------------------------------------------------------------
#| label: tbl-obit-resid
#| tbl-cap: "Average residual from the single regression of age at death on year of graduation, by school group."
kable(resid_grp, digits = 1,
      col.names = c("School group", "Deaths", "Mean residual (years)"))


## -----------------------------------------------------------------------------
#| label: tbl-scurvy-raw
#| tbl-cap: "Lind's scurvy trial, the raw data."
scurvy <- medicaldata::scurvy

# Colour each symptom cell by severity: green (none) to red (severe)
severity_col <- c("0" = "#C8E6C9", "1" = "#FFF59D", "2" = "#FFCC80", "3" = "#EF9A9A")
fit_col      <- c("0" = "#EF9A9A", "1" = "#C8E6C9")
# colour_cell(): takes a column of coded values (e.g. "2_moderate") and a palette
# named by the leading digit, and returns the values wrapped in HTML with that
# background colour. Needed because kable() cannot colour cells by itself.
colour_cell  <- function(x, pal) {
  # cell_spec() (kableExtra): formats a cell's text, here with a background colour
  kableExtra::cell_spec(x, background = pal[substr(as.character(x), 1, 1)])
}

scurvy |>
  select(-dosing_regimen_for_scurvy) |>
  mutate(across(ends_with("_d6") & !starts_with("fit"), ~ colour_cell(.x, severity_col)),
         fit_for_duty_d6 = colour_cell(fit_for_duty_d6, fit_col)) |>
  kable(escape = FALSE)            # escape = FALSE lets the HTML colours through


## -----------------------------------------------------------------------------
#| label: tbl-scurvy-summary
#| tbl-cap: "Lind's scurvy trial, summarised as the mean symptom score at day 6 (four symptoms, each 0 to 3) and the number fit for duty, by treatment."
# grade(): takes a coded value such as "2_moderate" and returns its leading digit
# as an integer (2), so that the four symptom grades can be added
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

