# R code for chapter: 15-publication-bias.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch15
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


## -----------------------------------------------------------------------------
#| label: fig-pub-mechanism
#| fig-cap: "Two hundred simulated studies of a small true effect (log OR 0.15, dashed green line). Significant studies are published with probability 0.95 and others with probability 0.30. The left panel shows all studies, with the unpublished ones in red. The right panel shows the published studies alone, whose mean (red line) overstates the truth."
#| fig-width: 10
#| fig-height: 4
#| out-width: "100%"
set.seed(1)
n_st <- 200; true_effect <- 0.15
study_se <- runif(n_st, 0.05, 0.40)
observed <- rnorm(n_st, true_effect, study_se)
p_value  <- 2 * pnorm(-abs(observed / study_se))               # two-sided P value
published <- rbinom(n_st, 1, ifelse(p_value < 0.05, 0.95, 0.30)) == 1
df_pub <- tibble::tibble(observed, study_se, status = ifelse(published, "Published", "Unpublished"))
p1 <- ggplot(df_pub, aes(observed, 1 / study_se, colour = status)) +
  geom_point(alpha = 0.7) +
  geom_vline(xintercept = true_effect, colour = "#2E7D32", linetype = "dashed") +
  scale_colour_manual(values = c(Published = "#041E42", Unpublished = "#B22222"), name = NULL) +
  labs(x = "Observed log OR", y = "Precision (1/SE)", title = "All 200 studies") +
  theme(legend.position = "bottom")
p2 <- ggplot(filter(df_pub, status == "Published"), aes(observed, 1 / study_se)) +
  geom_point(colour = "#041E42", alpha = 0.7) +
  geom_vline(xintercept = true_effect, colour = "#2E7D32", linetype = "dashed") +
  geom_vline(xintercept = mean(observed[published]), colour = "#B22222") +
  labs(x = "Observed log OR", y = NULL, title = "Published studies only")
patchwork::wrap_plots(p1, p2)                 # patchwork: arrange ggplots side by side
# mean(observed[published])                   # mean of the published studies, quoted below


## -----------------------------------------------------------------------------
#| label: fig-funnel-theory
#| fig-cap: "Simulated funnel plots of 30 studies with a true effect of 0.3. The left panel shows all studies and the right panel the same studies with small negative studies (SE > 0.25) suppressed. Red line, inverse-variance pooled estimate. Dashed lines, pseudo 95% confidence limits around it. Dotted line, no effect."
#| fig-width: 10
#| fig-height: 4
#| out-width: "100%"
set.seed(42)
se_f <- runif(30, 0.05, 0.50)
y_f  <- rnorm(30, 0.3, se_f)
fun_df <- bind_rows(tibble::tibble(y = y_f, se = se_f, data = "No bias"),
                    tibble::tibble(y = y_f, se = se_f, data = "Small negative studies missing") |>
                      filter(!(y < 0 & se > 0.25)))
pools <- fun_df |> summarise(.by = data, pool = weighted.mean(y, 1 / se^2))   # inverse-variance mean
cones <- pools |> crossing(se = seq(0, 0.5, length.out = 50)) |>             # tidyr: all combinations
  mutate(lo = pool - 1.96 * se, hi = pool + 1.96 * se)
ggplot(fun_df, aes(y, se)) +
  geom_line(data = cones, aes(lo, se), linetype = "dashed", colour = "grey60") +
  geom_line(data = cones, aes(hi, se), linetype = "dashed", colour = "grey60") +
  geom_point(colour = "#041E42", size = 2) +
  geom_vline(data = pools, aes(xintercept = pool), colour = "#B22222") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  facet_wrap(~ data) +
  scale_y_reverse() +
  labs(x = "Effect size", y = "Standard error")
# pools                                       # the two pooled estimates, quoted below


## -----------------------------------------------------------------------------
#| label: bcg-asym
bcg   <- escalc("RR", ai = tpos, n1i = tpos + tneg, ci = cpos, n2i = cpos + cneg, data = dat.bcg)
m_bcg <- rma(yi, vi, data = bcg, method = "REML")
# regtest() (metafor): regression test for funnel asymmetry, with a chosen predictor
# ranktest() (metafor): Begg's rank correlation test
# model = "lm" gives the classic tests, a weighted least-squares regression with a free
#   multiplier on the variances, as in Egger's original paper. The default, model = "rma",
#   would instead fit a random-effects meta-regression with the chosen predictor.
eg <- regtest(m_bcg, model = "lm", predictor = "sei")      # Egger: effect on SE
bg <- ranktest(m_bcg)                                      # Begg
pt <- regtest(m_bcg, model = "lm", predictor = "ninv")     # Peters: effect on 1/n
pt_wrong <- regtest(m_bcg, model = "lm", predictor = "ni") # a common error: effect on n
n_tot <- with(dat.bcg, tpos + tneg + cpos + cneg)           # total participants per trial
big   <- which.max(n_tot)                                   # row of the largest trial
# dat.bcg[big, c("author", "year")]; n_tot[big]; bcg$yi[big]   # the lever trial, quoted below
tibble::tibble(
  Test = c("Egger", "Begg", "Peters", "Peters with n instead of 1/n (wrong)"),
  `What is tested` = c("Weighted regression of log RR on its SE",
                       "Rank correlation of standardised log RR with its variance",
                       "Weighted regression of log RR on 1/total sample size",
                       "Weighted regression of log RR on total sample size"),
  `P value` = sprintf("%.3f", c(eg$pval, bg$pval, pt$pval, pt_wrong$pval))) |>
  kable(align = "llc", caption = "Funnel asymmetry tests for the 13 BCG vaccine trials (log risk ratio, weighted least-squares regression tests and rank correlation).")


## -----------------------------------------------------------------------------
#| label: fig-trimfill-pb
#| fig-cap: "Trim-and-fill applied to the 13 BCG trials. Filled circles are the observed trials and open circles the trials imputed by trim-and-fill. The solid line is the original random-effects estimate and the dashed line the estimate after filling, with dotted pseudo 95% confidence limits around it."
#| fig-width: 7
#| fig-height: 4.5
tf <- trimfill(m_bcg)                 # metafor: estimate and impute missing studies, then refit
tf_df <- tibble::tibble(yi = as.numeric(tf$yi), sei = sqrt(tf$vi),
                        status = ifelse(tf$fill, "Imputed by trim-and-fill", "Observed trial"))
tf_cone <- tibble::tibble(sei = seq(0, max(tf_df$sei) * 1.05, length.out = 50),
                          lo = tf$b[1] - 1.96 * sei, hi = tf$b[1] + 1.96 * sei)
ggplot(tf_df, aes(yi, sei)) +
  geom_line(data = tf_cone, aes(lo, sei), linetype = "dotted", colour = "grey50") +
  geom_line(data = tf_cone, aes(hi, sei), linetype = "dotted", colour = "grey50") +
  geom_vline(xintercept = m_bcg$b[1], colour = "#041E42") +
  geom_vline(xintercept = tf$b[1], colour = "#B22222", linetype = "dashed") +
  geom_point(aes(shape = status), size = 2.5, colour = "#041E42", stroke = 1) +
  scale_shape_manual(values = c(`Observed trial` = 16, `Imputed by trim-and-fill` = 1), name = NULL) +
  scale_y_reverse() +
  labs(x = "Log risk ratio (BCG vs control)", y = "Standard error") +
  theme(legend.position = "bottom")
# tf                                    # full trim-and-fill output, numbers quoted below


## -----------------------------------------------------------------------------
#| label: pet-peese
set.seed(42)
se_i <- runif(25, 0.08, 0.45)
yi   <- rnorm(25, 0.20, se_i)                      # true effect 0.20
pub  <- !(yi < 0.05 & se_i > 0.25)                 # small, disappointing trials stay in the drawer
d_pp <- tibble::tibble(yi = yi[pub], sei = se_i[pub], vi = sei^2)
m_naive <- rma(yi, vi, data = d_pp)
m_pet   <- rma(yi, vi, mods = ~ sei, data = d_pp)  # PET: effect on SE
m_peese <- rma(yi, vi, mods = ~ vi, data = d_pp)   # PEESE: effect on SE^2
p_pet   <- coef(summary(m_pet))["intrcpt", "pval"]
pp_tab <- rbind(coef(summary(m_naive))["intrcpt", ],
                coef(summary(m_pet))[c("intrcpt", "sei"), ],
                coef(summary(m_peese))["intrcpt", ])
tibble::tibble(Model = c("Naive random effects", "PET", "PET", "PEESE"),
               Coefficient = c("Pooled effect", "Intercept (effect at SE = 0)",
                               "Slope on SE (small-study effect)", "Intercept (effect at SE = 0)"),
               `Estimate (95% CI)` = sprintf("%.2f (%.2f to %.2f)", pp_tab[, "estimate"],
                                             pp_tab[, "ci.lb"], pp_tab[, "ci.ub"]),
               `P value` = format.pval(pp_tab[, "pval"], digits = 2, eps = 0.001)) |>   # base R: "<0.001" for tiny P
  kable(align = "llcc",
        caption = paste("Naive, PET and PEESE estimates for the", nrow(d_pp),
                        "published simulated trials (true effect 0.20)."))


## -----------------------------------------------------------------------------
#| label: fig-pet-peese
#| fig-cap: "PET (red, straight line in SE) and PEESE (orange, curve in SE²) fitted to the published trials and extrapolated to SE = 0. Green dashed line, the true effect (0.20). Grey dotted line, the naive pooled estimate."
#| fig-width: 7.5
#| fig-height: 4.2
b_pet <- coef(m_pet); b_peese <- coef(m_peese)
# geom_function() (ggplot2): draws a function of x over the range given by xlim
ggplot(d_pp, aes(sei, yi)) +
  geom_function(fun = \(x) b_pet[1] + b_pet[2] * x, xlim = c(0, 0.45), colour = "#B22222", linewidth = 1) +
  geom_function(fun = \(x) b_peese[1] + b_peese[2] * x^2, xlim = c(0, 0.45), colour = "#E69F00", linewidth = 1) +
  geom_hline(yintercept = 0.20, colour = "#2E7D32", linetype = "dashed") +
  geom_hline(yintercept = m_naive$b[1], colour = "grey50", linetype = "dotted") +
  geom_point(colour = "#041E42", size = 2.3) +
  annotate("point", x = 0, y = c(b_pet[1], b_peese[1]), size = 3.5, colour = c("#B22222", "#E69F00")) +
  labs(x = "Standard error (larger = smaller study)", y = "Observed effect")


## -----------------------------------------------------------------------------
#| label: lit-sim
# make_lit(): simulate a literature of k_all two-arm trials and its publication filter.
#   Takes the true mean SMD (delta), the number of trials run and a random seed.
#   Returns a data frame of the PUBLISHED trials (yi, sei, vi, z, two-sided p, true theta),
#   with the full set of trials, published or not, attached as attribute "all".
#   Needed so that every method below can be tested against a known truth.
make_lit <- function(delta, k_all = 150, seed = 629) {
  set.seed(seed)
  n     <- round(runif(k_all, 15, 120))                    # patients per arm
  sei   <- sqrt(2 / n)       # approximate SE of an SMD with n per arm (see text)
  theta <- delta + rnorm(k_all, 0, 0.05)                   # each trial's true effect
  yi    <- rnorm(k_all, theta, sei)
  p     <- 2 * pnorm(-abs(yi / sei))
  sig   <- p < 0.05 & yi > 0
  keep  <- sample(which(!sig), round(0.15 * sum(!sig)))    # 15% of the rest are published
  # z and theta are not used below. They are kept so readers can check the simulation
  #   (e.g. mean(theta)) and for the exercises.
  all   <- data.frame(yi, sei, vi = sei^2, z = yi / sei, p, theta,
                      published = sig | seq_len(k_all) %in% keep)
  structure(all[all$published, ], all = all)               # structure(): add the attribute
}
lit  <- make_lit(0.30)
lit0 <- make_lit(0)
naive  <- rma(yi, vi, data = lit)
naive0 <- rma(yi, vi, data = lit0)
# lit_summary(): takes a simulated literature d (with attribute "all"), its fitted rma model m and the
#   true SMD, and returns a one-row tibble of trials run, significant trials, published trials and
#   the naive SMD (95% CI). Needed to describe both literatures in one table.
lit_summary <- function(d, m, truth) {
  a <- attr(d, "all")
  tibble::tibble(`True SMD` = truth, `Trials run` = nrow(a),
                 `Significant, favouring treatment` = sum(a$p < 0.05 & a$yi > 0),
                 `Published` = nrow(d),
                 `Naive pooled SMD (95% CI)` = sprintf("%.2f (%.2f to %.2f)", m$b[1], m$ci.lb, m$ci.ub))
}
bind_rows(lit_summary(lit, naive, 0.30), lit_summary(lit0, naive0, 0)) |>
  kable(align = "ccccc", caption = "The two simulated literatures and their naive random-effects estimates.")
# print(naive); print(naive0)            # full random-effects output for each literature


## -----------------------------------------------------------------------------
#| label: selmodel-toy
share_run <- c(Significant = 0.40, `Not significant` = 0.60)   # share of all studies run
w_toy     <- c(Significant = 1,    `Not significant` = 0.15)   # publication weight
denom     <- sum(share_run * w_toy)                            # Pr(a study is published)
tibble::tibble(`Kind of study` = names(share_run),
               `Share of studies run` = share_run,
               `Publication weight w` = w_toy,
               `Share of published studies` = sprintf("%.2f", share_run * w_toy / denom),
               `Likelihood multiplier w / denominator` = sprintf("%.2f", w_toy / denom)) |>
  kable(align = "lcccc",
        caption = paste0("Toy two-band selection model. The denominator, the probability that a study is published, is ",
                         sprintf("%.2f", denom), "."))


## -----------------------------------------------------------------------------
#| label: selmodel
m_ml <- rma(yi, vi, data = lit, method = "ML")
p_one <- pnorm(lit$yi / lit$sei, lower.tail = FALSE)            # one-sided P values
band_counts <- table(cut(p_one, c(0, 0.025, 0.05, 0.10, 0.50, 1)))
tibble::tibble(`One-sided P value band` = c("0 to 0.025", "0.025 to 0.05", "0.05 to 0.10",
                                            "0.10 to 0.50", "0.50 to 1"),
               `Published trials` = as.integer(band_counts)) |>
  kable(align = "lc", caption = "Published trials (true SMD 0.30) in each one-sided P value band.")
# selmodel() (metafor): fit a selection model on top of an ML random-effects model
sel  <- selmodel(m_ml, type = "stepfun", steps = c(0.025, 0.05, 0.10, 0.50))
sel3 <- selmodel(m_ml, type = "stepfun", steps = 0.025)           # one cut-point: "3PSM"
tibble::tibble(Model = c("Naive (ML)", "Step function, four cut-points", "Step function, one cut-point (3PSM)"),
               `Pooled SMD (95% CI)` = sprintf("%.2f (%.2f to %.2f)",
                                               c(m_ml$b[1], sel$b[1], sel3$b[1]),
                                               c(m_ml$ci.lb, sel$ci.lb, sel3$ci.lb),
                                               c(m_ml$ci.ub, sel$ci.ub, sel3$ci.ub)),
               `Relative publication weights, one per band` = c("", paste(sprintf("%.2f", sel$delta), collapse = ", "),
                                                  sprintf("%.2f (P ≤ 0.025), %.2f (P > 0.025)", sel3$delta[1], sel3$delta[2])),
               `Likelihood ratio test for selection, P` = c("", format.pval(sel$LRTp, digits = 2, eps = 0.001),
                                          format.pval(sel3$LRTp, digits = 2, eps = 0.001))) |>
  kable(align = "lccc", caption = "Naive and selection-model estimates for the published trials (true SMD 0.30). Weights are relative to the band 0 to 0.025, which is fixed at 1. The four-cut-point model uses the five bands of the first table, and the 3PSM uses two bands.")
# print(sel3)                             # full output of the three-parameter selection model


## -----------------------------------------------------------------------------
#| label: fig-pcurves
#| fig-cap: "Distribution of significant P values in 0.01 bins. With no effect the curve is flat. With a real effect and 80% power it is right-skewed. With no effect and optional stopping (start with 20 per arm, add 10 up to five times until P < 0.05) it is left-skewed. The dashed line marks 20% per bin, the flat curve."
#| fig-width: 10
#| fig-height: 3.5
#| out-width: "100%"
set.seed(42)
p_null <- 2 * pnorm(-abs(rnorm(20000)))
p_true <- 2 * pnorm(-abs(rnorm(20000, 2.8, 1)))
p_hack <- replicate(4000, {
  x <- rnorm(70); y <- rnorm(70)
  for (n in seq(20, 70, by = 10)) {
    p <- t.test(x[1:n], y[1:n], var.equal = TRUE)$p.value
    if (p < 0.05) break
  }
  p
})
tibble::tibble(p = c(p_null, p_true, p_hack),
               scenario = rep(c("No effect", "Real effect, 80% power", "No effect + p-hacking"),
                              c(20000, 20000, 4000))) |>
  filter(p < 0.05) |>
  mutate(bin = cut(p, seq(0, 0.05, 0.01), labels = c(".01", ".02", ".03", ".04", ".05")),
         scenario = factor(scenario, c("No effect", "Real effect, 80% power", "No effect + p-hacking"))) |>
  count(scenario, bin) |>
  mutate(.by = scenario, pct = 100 * n / sum(n)) |>
  ggplot(aes(bin, pct, group = scenario)) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1, colour = "#041E42") + geom_point(colour = "#041E42") +
  facet_wrap(~ scenario) +
  labs(x = "P value bin, upper limit (significant results only)", y = "% of significant results")


## -----------------------------------------------------------------------------
#| label: pcurve-fn
# pcurve_tests(): simplified p-curve analysis of one literature.
#   Takes a data frame with columns yi, sei and p (two-sided P value).
#   Returns a named vector with the number of significant positive results, the share
#   with P < 0.025, and the P values of the right-skew test and the 33%-power flatness test.
#   Needed to show how p-curve works without a specialised package.
pcurve_tests <- function(d) {
  s   <- subset(d, p < 0.05 & yi > 0)
  z   <- s$yi / s$sei
  pp0 <- s$p / 0.05                                         # uniform under no effect
  ncp <- qnorm(0.975) - qnorm(2 / 3)                        # mean of z giving 33% power, about 1.53
  # pp33: Pr(Z >= z | mean ncp), plus the tiny chance of an equally extreme negative z,
  #   divided by the power (1/3) to condition on being significant. Uniform under 33% power.
  pp33 <- (pnorm(z, ncp, lower.tail = FALSE) + pnorm(-z, ncp)) / (1 / 3)
  Z_rs <- sum(qnorm(pp0)) / sqrt(nrow(s))                   # Stouffer's combination, lower tail
  Z_fl <- sum(qnorm(pmin(pp33, 1 - 1e-12))) / sqrt(nrow(s))
  c(k_significant = nrow(s), `share P < 0.025` = mean(s$p < 0.025),
    `right-skew test P` = pnorm(Z_rs), `flatness (33% power) test P` = pnorm(Z_fl, lower.tail = FALSE))
}
pc <- rbind(pcurve_tests(lit), pcurve_tests(lit0))
tibble::tibble(Literature = c("True SMD 0.30", "True SMD 0"),
               `Significant positive results` = as.integer(pc[, 1]),
               `Share with P < 0.025` = sprintf("%.2f", pc[, 2]),
               `Right-skew test, P` = format.pval(pc[, 3], digits = 2, eps = 0.001),
               `Flatter than 33% power, P` = format.pval(pc[, 4], digits = 2, eps = 0.001)) |>
  kable(align = "lcccc", caption = "Simplified p-curve tests for the published trials of the two simulated literatures.")


## -----------------------------------------------------------------------------
#| label: pcurve-benchmark
# share_below(): takes the mean of z (mu_z) and returns the share of significant
#   positive results (z > 1.96) that also have two-sided P < 0.025 (z > 2.24).
#   Needed to give a benchmark for the "Share with P < 0.025" column above.
share_below <- function(mu_z) pnorm(qnorm(1 - 0.025 / 2), mu_z, lower.tail = FALSE) /
                              pnorm(qnorm(0.975), mu_z, lower.tail = FALSE)
mu_z <- c(0, qnorm(0.975) - qnorm(2 / 3), qnorm(0.975) + qnorm(0.80))   # no effect, 33%, 80% power
bench <- sapply(mu_z, share_below)
tibble::tibble(Scenario = c("No effect", "33% power", "80% power"),
               `Mean of z` = sprintf("%.2f", mu_z),
               `Expected share of significant results with P < 0.025` = sprintf("%.0f%%", 100 * bench)) |>
  kable(align = "lcc", caption = "Benchmarks for the share of significant P values below 0.025.")


## -----------------------------------------------------------------------------
#| label: puniform-fn
# puniform_simple(): simplified p-uniform estimate from the significant positive studies.
#   Takes a data frame with columns yi, sei and p (two-sided P value).
#   Returns the estimated effect and an approximate 95% CI (lower, upper).
#   Needed to show the logic of p-uniform without the puniform package.
puniform_simple <- function(d) {
  s <- subset(d, p < 0.05 & yi > 0)
  crit <- qnorm(0.975) * s$sei                             # smallest significant effect
  cond_p <- \(delta) pnorm((s$yi - delta) / s$sei, lower.tail = FALSE) /
                     pnorm((crit - delta) / s$sei, lower.tail = FALSE)
  k <- nrow(s); half_w <- qnorm(0.975) * sqrt(k / 12)      # normal approximation to Irwin-Hall
  f <- \(delta, target) sum(cond_p(delta)) - target
  # uniroot() (base R): finds the delta at which f() crosses zero
  c(estimate = uniroot(f, c(-2, 2), target = k / 2)$root,
    lower = uniroot(f, c(-2, 2), target = k / 2 - half_w)$root,
    upper = uniroot(f, c(-2, 2), target = k / 2 + half_w)$root)
}
pu <- rbind(puniform_simple(lit), puniform_simple(lit0))
tibble::tibble(Literature = c("True SMD 0.30", "True SMD 0"),
               `Significant studies used` = as.integer(pc[, 1]),
               `p-uniform estimate (approximate 95% CI)` =
                 sprintf("%.2f (%.2f to %.2f)", pu[, 1], pu[, 2], pu[, 3])) |>
  kable(align = "lcc", caption = "Simplified p-uniform estimates for the two simulated literatures.")


## -----------------------------------------------------------------------------
#| label: puniform-pkg
#| eval: !expr requireNamespace("puniform", quietly = TRUE)
library(puniform)
# puniform(): p-uniform estimate from the significant studies ("P" = the method used above)
puniform(yi = lit$yi, vi = lit$vi, side = "right", method = "P")
# puni_star(): p-uniform*, which also uses non-significant studies and estimates tau^2
puni_star(yi = lit$yi, vi = lit$vi, side = "right")


## -----------------------------------------------------------------------------
#| label: fig-eta
#| fig-cap: "Corrected pooled SMD as the assumed selection ratio η increases (fixed-effect version, with non-affirmative studies up-weighted by η). Green dashed line, the truth (0.30). Red dotted line, the selection ratio used in the simulation (6.7). Grey dotted line, the limit as η grows without bound."
#| fig-width: 7.5
#| fig-height: 4
# eta_fit(): fixed-effect estimate corrected for an assumed selection ratio.
#   Takes a data frame (yi, vi, p) and a selection ratio eta.
#   Returns eta, the corrected estimate and its 95% CI (lo, hi).
#   Needed to trace how the conclusion changes as the assumed selection grows.
eta_fit <- function(d, eta) {
  aff <- d$p < 0.05 & d$yi > 0
  w   <- ifelse(aff, 1, eta) / d$vi
  est <- sum(w * d$yi) / sum(w)
  # the weights are no longer 1/v, so use the general variance of a weighted mean,
  #   sum(w^2 v) / (sum w)^2, rather than 1 / sum(w)
  se  <- sqrt(sum(w^2 * d$vi)) / sum(w)
  c(eta = eta, est = est, lo = est - 1.96 * se, hi = est + 1.96 * se)
}
etas <- c(1, 1.5, 2, 3, 4, 6.7, 10, 20, 50, 200)
sens <- map_dfr(etas, \(e) eta_fit(lit, e))       # purrr: apply to each eta, bind rows
nonaff <- !(lit$p < 0.05 & lit$yi > 0)
worst  <- weighted.mean(lit$yi[nonaff], 1 / lit$vi[nonaff])   # limit as eta grows without bound
ggplot(sens, aes(eta, est)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#041E42", alpha = 0.15) +
  geom_line(colour = "#041E42", linewidth = 1) + geom_point(colour = "#041E42") +
  geom_hline(yintercept = 0.30, linetype = "dashed", colour = "#2E7D32") +
  geom_hline(yintercept = worst, linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = 1 / 0.15, linetype = "dotted", colour = "#B22222") +
  scale_x_log10(breaks = c(1, 2, 4, 10, 50, 200)) +
  labs(x = "Selection ratio η (log scale)", y = "Corrected pooled SMD (95% CI)")
# sens                                    # corrected estimate and 95% CI for each eta, quoted below


## -----------------------------------------------------------------------------
#| label: robma
#| eval: !expr requireNamespace("RoBMA", quietly = TRUE)
library(RoBMA)                     # requires JAGS
# RoBMA(): fits and averages the effect x heterogeneity x bias models by MCMC
# algorithm = "ss" uses spike-and-slab sampling, faster than fitting each model separately
fit1 <- RoBMA(d = lit$yi, se = lit$sei, algorithm = "ss", seed = 1)
summary(fit1)


## -----------------------------------------------------------------------------
#| label: fig-all-methods
#| fig-cap: "Several methods applied to the same published literature (true SMD 0.30, green dashed line). Points are estimates and bars 95% intervals (credible interval for RoBMA). The RoBMA values are copied from the published output because the package is not run here."
#| fig-width: 8
#| fig-height: 4
pet_l   <- rma(yi, vi, mods = ~ sei, data = lit)
peese_l <- rma(yi, vi, mods = ~ vi,  data = lit)
pp_l    <- if (coef(summary(pet_l))["intrcpt", "pval"] < 0.10) peese_l else pet_l
sel_l   <- selmodel(rma(yi, vi, data = lit, method = "ML"), type = "stepfun", steps = 0.025)
tf_l    <- trimfill(naive)
pu_l    <- puniform_simple(lit)
eta_l   <- eta_fit(lit, 1 / 0.15)
all_methods <- tibble::tribble(
  ~method,                               ~est,          ~lo,              ~hi,
  "Naive random effects",                naive$b[1],    naive$ci.lb,      naive$ci.ub,
  "Trim-and-fill",                       tf_l$b[1],     tf_l$ci.lb,       tf_l$ci.ub,
  "PET-PEESE (two-step)",                pp_l$b[1],     pp_l$ci.lb[1],    pp_l$ci.ub[1],
  "Selection model (3PSM)",              sel_l$b[1],    sel_l$ci.lb[1],   sel_l$ci.ub[1],
  "p-uniform (simple)",                  pu_l[1],       pu_l[2],          pu_l[3],
  "Selection ratio η = 6.7 (fixed effect)", eta_l["est"], eta_l["lo"],   eta_l["hi"],
  "RoBMA (published output, not run here)", 0.301,     0.222,            0.364)   # from the robma chunk
all_methods |>
  mutate(method = factor(method, levels = rev(method))) |>
  ggplot(aes(est, method)) +
  geom_vline(xintercept = 0.30, colour = "#2E7D32", linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#041E42") +
  labs(x = "Estimated SMD (95% interval)", y = NULL)
# all_methods                             # estimate and 95% interval for each method, quoted below

