# R code for chapter: 20-diagnostic-accuracy.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch20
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
  library(mada)      # bivariate model for diagnostic accuracy: reitsma()
})


## -----------------------------------------------------------------------------
#| label: fig-threshold
#| fig-cap: "Simulated troponin concentrations in 1000 patients with MI and 1000 without (left), and the ROC curve traced by moving the threshold (right). The vertical lines on the left are the thresholds 5 ng/L (dashed), 14 ng/L (solid) and 40 ng/L (dotted), and they are the green, orange and red points on the right. Three MI patients with values above 120 ng/L fall outside the left panel."
#| fig-width: 10
#| fig-height: 4
#| out-width: "100%"
set.seed(42)
trop_d  <- rlnorm(1000, 3.0, 0.6)          # MI: log-normal, median exp(3.0) = 20 ng/L
trop_nd <- rlnorm(1000, 1.8, 0.5)          # no MI: median exp(1.8) = 6 ng/L
# map_dbl() (purrr) applies a function to each threshold and returns a numeric vector
ops <- tibble::tibble(t = c(5, 14, 40)) |>
  mutate(sens = map_dbl(t, \(x) mean(trop_d >= x)), fpr = map_dbl(t, \(x) mean(trop_nd >= x)),
         lab = sprintf("%g ng/L\nsens %.2f, spec %.2f", t, sens, 1 - fpr))
roc <- tibble::tibble(t = sort(unique(c(0, trop_d, trop_nd, Inf)))) |>   # every possible threshold
  mutate(sens = map_dbl(t, \(x) mean(trop_d >= x)), fpr = map_dbl(t, \(x) mean(trop_nd >= x)))
p1 <- tibble::tibble(trop = c(trop_d, trop_nd), group = rep(c("MI", "No MI"), each = 1000)) |>
  ggplot(aes(trop, fill = group)) +
  geom_histogram(bins = 60, alpha = 0.6, position = "identity") +
  geom_vline(xintercept = ops$t, linetype = c(2, 1, 3)) +
  scale_x_continuous(limits = c(0, 120)) +
  scale_fill_manual(values = c(MI = "#B22222", `No MI` = "#041E42"), name = NULL) +
  labs(x = "Troponin (ng/L)", y = "Patients") + theme(legend.position = "top")
p2 <- ggplot(roc, aes(fpr, sens)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_path(colour = "#041E42", linewidth = 1) +
  geom_point(data = ops, colour = c("#2E7D32", "#E69F00", "#B22222"), size = 3) +
  geom_text(data = ops, aes(label = lab), hjust = -0.1, vjust = 1, size = 3, lineheight = 0.9) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "1 − specificity (false-positive rate)", y = "Sensitivity")
patchwork::wrap_plots(p1, p2)       # patchwork: places the two ggplots side by side


## -----------------------------------------------------------------------------
#| label: tbl-dta-measures-toy
#| tbl-cap: "The measures of diagnostic accuracy for one hypothetical 2×2 table (150 MI among 1000 patients), and the predictive values the same test would have if only 5% had an MI."
tp <- 135; fn <- 15; fp <- 170; tn <- 680
sens <- tp / (tp + fn); spec <- tn / (tn + fp)
# same test (same sens and spec) in 1000 patients with 5% prevalence
tp5 <- 1000 * 0.05 * sens; fn5 <- 1000 * 0.05 - tp5
tn5 <- 1000 * 0.95 * spec; fp5 <- 1000 * 0.95 - tn5
tibble::tibble(
  Measure = c("Sensitivity", "Specificity", "LR+", "LR−", "DOR",
              "PPV, prevalence 15%", "NPV, prevalence 15%", "PPV, prevalence 5%", "NPV, prevalence 5%"),
  Calculation = c("135 / 150", "680 / 850", "0.90 / 0.20", "0.10 / 0.80", "(135 × 680) / (170 × 15)",
                  "135 / 305", "680 / 695", sprintf("%.1f / %.1f", tp5, tp5 + fp5), sprintf("%.1f / %.1f", tn5, tn5 + fn5)),
  Value = c(sens, spec, sens / (1 - spec), (1 - sens) / spec, (tp * tn) / (fp * fn),
            tp / (tp + fp), tn / (tn + fn), tp5 / (tp5 + fp5), tn5 / (tn5 + fn5))) |>
  kable(digits = 3, align = "llc")


## -----------------------------------------------------------------------------
#| label: tbl-posttest
#| tbl-cap: "Post-test probabilities for a test with sensitivity 0.98 and specificity 0.75, at three pre-test probabilities."
# post(): takes a pre-test probability p and a likelihood ratio lr, and returns the
# post-test probability. Bayes' theorem in odds form, used throughout the chapter.
post <- \(p, lr) { o <- p / (1 - p) * lr; o / (1 + o) }
lr_pos <- 0.98 / 0.25; lr_neg <- 0.02 / 0.75      # LR+ = sens / (1 - spec), LR- = (1 - sens) / spec
tibble::tibble(`Pre-test probability` = c(0.05, 0.15, 0.40)) |>
  mutate(`After a positive test` = post(`Pre-test probability`, lr_pos),
         `After a negative test` = post(`Pre-test probability`, lr_neg),
         across(everything(), \(x) sprintf("%.1f%%", 100 * x))) |>
  kable(align = "ccc")


## -----------------------------------------------------------------------------
#| label: tbl-verification
#| tbl-cap: "One hypothetical study of 1000 patients (150 with MI, true sensitivity 0.90 and specificity 0.80) under three verification schemes. Only 25% of test-negatives receive the full reference standard in the last two."
tp <- 135; fn <- 15; fp <- 170; tn <- 680; v <- 0.25
tibble::tibble(Verification = c("Full", "Partial (unverified patients excluded)",
                                "Differential (unverified negatives assumed MI-free)"),
               TP = tp, FN = c(fn, v * fn, v * fn), FP = fp, TN = c(tn, v * tn, tn + (1 - v) * fn)) |>
  mutate(Sensitivity = TP / (TP + FN), Specificity = TN / (TN + FP),
         across(c(Sensitivity, Specificity), \(x) sprintf("%.2f", x))) |>
  kable(digits = 2, align = "lcccccc")


## -----------------------------------------------------------------------------
#| label: dta-sim
set.seed(2026)
k <- 14
cut  <- sample(c(3, 5, 7, 9), k, replace = TRUE)               # threshold (ng/L) of each study
n    <- round(runif(k, 400, 2500)); prev <- runif(k, 0.08, 0.20)
# MASS::mvrnorm() draws from a multivariate normal: one row per study, (logit sens, logit FPR) departures.
# The matrix holds variances 0.30 and 0.12 and covariance 0.05.
u    <- MASS::mvrnorm(k, c(0, 0), matrix(c(0.30, 0.05, 0.05, 0.12), 2))
slope_sens <- -0.30; slope_fpr <- -0.18                         # change in logit per 1 ng/L (not the variances above)
lsens <- qlogis(0.97) + slope_sens * (cut - 5) + u[, 1]         # true logit sensitivity of each study
lfpr  <- qlogis(0.21) + slope_fpr * (cut - 5) + u[, 2]          # true logit FPR of each study
dis <- rbinom(k, n, prev)                                       # patients with MI
TP <- rbinom(k, dis, plogis(lsens)); FN <- dis - TP             # binomial sampling within study
FP <- rbinom(k, n - dis, plogis(lfpr)); TN <- n - dis - FP
dta <- data.frame(study = paste0("S", 1:k), cut, TP, FN, FP, TN)
dta |>
  mutate(Sensitivity = TP / (TP + FN), Specificity = TN / (TN + FP)) |>
  kable(digits = 3, col.names = c("Study", "Threshold (ng/L)", "TP", "FN", "FP", "TN", "Sensitivity", "Specificity"),
        caption = "The 14 simulated hs-cTn studies. Each row is one 2×2 table.")


## -----------------------------------------------------------------------------
#| label: dta-fit
fit <- reitsma(dta)                                    # bivariate model, REML
sm  <- summary(fit)$coefficients
tibble::tibble(Parameter = c("Sensitivity", "Specificity", "SD logit sensitivity", "SD logit FPR", "Correlation ρ"),
               `Estimate (95% CI)` = c(sprintf("%.3f (%.3f to %.3f)", sm[3, 1], sm[3, 5], sm[3, 6]),
                            sprintf("%.3f (%.3f to %.3f)", 1 - sm[4, 1], 1 - sm[4, 6], 1 - sm[4, 5]),
                            sprintf("%.2f", sqrt(fit$Psi[1, 1])), sprintf("%.2f", sqrt(fit$Psi[2, 2])),
                            sprintf("%.2f", cov2cor(fit$Psi)[1, 2]))) |>
  kable(align = "lc", caption = "Bivariate random-effects model for the 14 simulated studies. Sensitivity and specificity are summary estimates with 95% CIs.")


## -----------------------------------------------------------------------------
#| label: fig-sroc
#| fig-cap: "The bivariate model for 14 simulated hs-cTn studies. Study estimates are points coloured by threshold, the summary point is the red diamond, the 95% confidence region is shaded, the 95% prediction region is dashed and the summary ROC curve is the red line."
#| fig-width: 7
#| fig-height: 5.5
mu  <- coef(fit)[1, ]; V <- vcov(fit); Psi <- fit$Psi    # logit means, their covariance, between-study covariance
# sw(): takes a 2x2 matrix ordered (sens, FPR) and returns it reordered (FPR, sens), the x-y order of the plot
sw  <- \(m) m[2:1, 2:1]
conf <- as.data.frame(plogis(ellipse::ellipse(sw(V), centre = mu[2:1], level = 0.95)))
pred <- as.data.frame(plogis(ellipse::ellipse(sw(Psi + V), centre = mu[2:1], level = 0.95)))
names(conf) <- names(pred) <- c("fpr", "sens")
srocc <- as.data.frame(sroc(fit, fpr = seq(0.01, 0.6, length.out = 300))); names(srocc) <- c("fpr", "sens")
ggplot() +
  geom_polygon(data = pred, aes(fpr, sens), fill = NA, colour = "#041E42", linetype = 2) +
  geom_polygon(data = conf, aes(fpr, sens), fill = "#041E42", alpha = 0.25) +
  geom_line(data = srocc, aes(fpr, sens), colour = "#B22222", linewidth = 1.1) +
  geom_point(data = dta, aes(FP / (FP + TN), TP / (TP + FN), colour = factor(cut)), size = 2.5) +
  annotate("point", x = plogis(mu[2]), y = plogis(mu[1]), shape = 18, size = 5, colour = "#B22222") +
  scale_colour_manual(values = c("#0072B2", "#009E73", "#E69F00", "#CC79A7"), name = "Threshold (ng/L)") +
  coord_cartesian(xlim = c(0, 0.6), ylim = c(0.5, 1)) +
  labs(x = "1 − specificity (false-positive rate)", y = "Sensitivity")


## -----------------------------------------------------------------------------
#| label: hsroc
sA <- sqrt(Psi[1, 1]); sB <- sqrt(Psi[2, 2]); sAB <- -Psi[1, 2]   # A = sensitivity, B = specificity
muA <- mu[[1]]; muB <- -mu[[2]]; ratio <- sB / sA                 # ratio of SDs (not the correlation rho)
hs <- c(beta = log(ratio), Lambda = sqrt(ratio) * muA + sqrt(1 / ratio) * muB,
        Theta = (sqrt(ratio) * muA - sqrt(1 / ratio) * muB) / 2,
        sd_accuracy = sqrt(2 * (sA * sB + sAB)), sd_threshold = sqrt((sA * sB - sAB) / 2))
# round(hs, 2)   # the same five numbers as a named vector
tibble::tibble(Parameter = c("β, shape of the curve", "Λ, mean accuracy (a log DOR)",
                             "Θ, mean threshold (logit scale)", "SD of accuracy between studies", "SD of threshold between studies"),
               Estimate = round(hs, 2)) |>
  kable(align = "lc", caption = "HSROC parameters computed from the bivariate fit. All are on the logit scale, and no standard errors are available.")
dor_summary <- exp(muA + muB)                                   # DOR at the summary point
gap <- srocc$sens - (1 - srocc$fpr)                             # sens minus spec along the SROC curve
fpr_eq <- approx(gap, srocc$fpr, xout = 0)$y                    # FPR where sens = spec
dor_eq <- exp(qlogis(1 - fpr_eq) - qlogis(fpr_eq))              # DOR at that point
# c(dor_summary, fpr_eq, dor_eq)   # quoted below


## -----------------------------------------------------------------------------
#| label: dta-clinical
s_sum <- plogis(mu[[1]]); f_sum <- plogis(mu[[2]])    # summary sensitivity and FPR
lrn <- (1 - s_sum) / (1 - f_sum)                      # LR- at the summary point
# lrn               # LR-, quoted below
# post(0.15, lrn)   # post-test probability after a negative test at 15% pre-test, quoted below


## -----------------------------------------------------------------------------
#| label: dta-metareg
fit_cut <- reitsma(dta, formula = cbind(tsens, tfpr) ~ cut)
b <- coef(fit_cut)          # rows: intercept, slope per ng/L. Columns: logit sens, logit FPR
tibble::tibble(`Threshold (ng/L)` = c(3, 5, 7, 9)) |>
  mutate(Sensitivity = plogis(b[1, 1] + b[2, 1] * `Threshold (ng/L)`),
         Specificity = 1 - plogis(b[1, 2] + b[2, 2] * `Threshold (ng/L)`)) |>
  kable(digits = 3, align = "ccc",
        caption = "Sensitivity and specificity predicted by the bivariate meta-regression at each threshold.")


## -----------------------------------------------------------------------------
#| label: tbl-ruleout-3
#| tbl-cap: "Accuracy at 3 ng/L from the bivariate meta-regression, with 95% CIs, and the miss rate (post-test probability after a negative test) at a 15% pre-test probability."
Vc <- vcov(fit_cut)          # 4 x 4 covariance of the coefficients, order tsens.(Intercept), tsens.cut, tfpr.(Intercept), tfpr.cut
# lin_ci(): takes a covariate vector x = c(1, threshold) and an outcome ("tsens" or "tfpr"), and returns
# the predicted logit, x %*% b, with its 95% CI. Needed because the GRADE imprecision rule uses the CI limit.
lin_ci <- function(x, outcome) {
  j   <- if (outcome == "tsens") 1 else 2                              # column of b
  sel <- if (!is.null(rownames(Vc))) startsWith(rownames(Vc), outcome) # rows of Vc for this outcome
         else seq_len(4) %in% c(2 * j - 1, 2 * j)                      # same rows by position if unnamed
  est <- sum(x * b[, j]); se <- sqrt(drop(t(x) %*% Vc[sel, sel] %*% x))
  c(est = est, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)
}
ls3 <- plogis(lin_ci(c(1, 3), "tsens"))          # sensitivity at 3 ng/L: estimate, lower, upper
sp3 <- 1 - plogis(lin_ci(c(1, 3), "tfpr"))[c(1, 3, 2)]   # specificity = 1 - FPR, so the limits swap
miss_pt  <- post(0.15, (1 - ls3[1]) / sp3[1])    # miss rate at the point estimates
miss_low <- post(0.15, (1 - ls3[2]) / sp3[2])    # miss rate at the lower limits (worst case)
tibble::tibble(Quantity = c("Sensitivity", "Specificity", "Miss rate, point estimates",
                            "Miss rate, lower 95% limits of sensitivity and specificity"),
               `Estimate (95% CI)` = c(sprintf("%.3f (%.3f to %.3f)", ls3[1], ls3[2], ls3[3]),
                                       sprintf("%.3f (%.3f to %.3f)", sp3[1], sp3[2], sp3[3]),
                                       sprintf("%.2f%%", 100 * miss_pt), sprintf("%.2f%%", 100 * miss_low))) |>
  kable(align = "lc")


## -----------------------------------------------------------------------------
#| label: tbl-dta-truth
#| tbl-cap: "True simulation values against the estimates. Sensitivity and FPR at 5 ng/L are for a typical study. The slopes are changes in logit per 1 ng/L. The SDs and correlation are between-study, after allowing for the threshold (truth and meta-regression) or not (model without the threshold)."
f2 <- \(x) sprintf("%.2f", x)                              # two decimals
ci2 <- \(x) sprintf("%.2f to %.2f", x[["lo"]], x[["hi"]])   # 95% CI from lin_ci() output
tibble::tibble(
  Quantity = c("Sensitivity at 5 ng/L", "FPR at 5 ng/L", "Slope, logit sensitivity", "Slope, logit FPR",
               "SD logit sensitivity", "SD logit FPR", "Correlation ρ"),
  Truth = c(f2(0.97), f2(0.21), f2(-0.30), f2(-0.18), f2(sqrt(0.30)), f2(sqrt(0.12)), f2(0.05 / sqrt(0.30 * 0.12))),
  `Meta-regression` = c(f2(plogis(b[1, 1] + 5 * b[2, 1])), f2(plogis(b[1, 2] + 5 * b[2, 2])), f2(b[2, 1]), f2(b[2, 2]),
                        f2(sqrt(fit_cut$Psi[1, 1])), f2(sqrt(fit_cut$Psi[2, 2])), f2(cov2cor(fit_cut$Psi)[1, 2])),
  `Meta-regression 95% CI` = c(ci2(plogis(lin_ci(c(1, 5), "tsens"))), ci2(plogis(lin_ci(c(1, 5), "tfpr"))),
                               ci2(lin_ci(c(0, 1), "tsens")), ci2(lin_ci(c(0, 1), "tfpr")), "", "", ""),
  `Model without threshold` = c("", "", "", "", f2(sqrt(fit$Psi[1, 1])), f2(sqrt(fit$Psi[2, 2])), f2(cov2cor(fit$Psi)[1, 2]))) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: fig-cstat
#| fig-cap: "Nine hypothetical external validations of one risk model. C-statistics are pooled on the logit scale (REML, Hartung-Knapp), and the bottom line is the 95% prediction interval. Colour shows the setting. Point size shows the weight in the random-effects model."
#| fig-width: 8.5
#| fig-height: 4.8
val <- tibble::tribble(~study, ~auc, ~se, ~setting,
  "Cohort A", 0.77, 0.02, "Hospital", "Cohort B", 0.70, 0.03, "Community", "Cohort C", 0.80, 0.02, "Hospital",
  "Cohort D", 0.70, 0.03, "Primary care", "Cohort E", 0.67, 0.03, "Community", "Cohort F", 0.75, 0.02, "Hospital",
  "Cohort G", 0.73, 0.03, "Community", "Cohort H", 0.68, 0.02, "Primary care", "Cohort I", 0.79, 0.02, "Hospital") |>
  mutate(yi = qlogis(auc), sei = se / (auc * (1 - auc)))      # logit C and delta-method SE
res <- rma(yi, sei = sei, data = val, method = "REML", test = "knha", slab = study)
pr  <- predict(res, transf = plogis)
# print(res)        # full model output, pooled logit C, tau^2 and heterogeneity tests
ci_tau <- confint(res)$random["tau", ]   # tau with its 95% CI (estimate, ci.lb, ci.ub), quoted below
set_col <- c(Hospital = "#041E42", Community = "#2E7D32", `Primary care` = "#B22222")
k_c <- nrow(val)
fp_dat <- val |>
  mutate(y = rev(seq_len(k_c)) + 2, w = weights(res),
         lo = plogis(yi - qnorm(0.975) * sei), hi = plogis(yi + qnorm(0.975) * sei))
diamond <- tibble::tibble(x = c(pr$ci.lb, pr$pred, pr$ci.ub, pr$pred), y = c(1.5, 1.8, 1.5, 1.2))
ggplot(fp_dat) +
  geom_linerange(aes(xmin = lo, xmax = hi, y = y, colour = setting)) +
  geom_point(aes(auc, y, colour = setting, size = w), shape = 15) +
  geom_polygon(data = diamond, aes(x, y), fill = "grey30") +
  geom_linerange(aes(xmin = pr$pi.lb, xmax = pr$pi.ub, y = 0.5), linewidth = 1, colour = "grey30") +
  scale_colour_manual(values = set_col, name = "Setting") +
  scale_size_area(max_size = 4, guide = "none") +
  scale_y_continuous(breaks = c(fp_dat$y, 1.5, 0.5),
                     labels = c(fp_dat$study, "Pooled C, 95% CI (REML, HKSJ)", "95% prediction interval")) +
  scale_x_continuous(limits = c(0.55, 0.9), breaks = seq(0.6, 0.9, 0.05)) +
  labs(x = "C-statistic (95% CI)", y = NULL)


## -----------------------------------------------------------------------------
#| label: cstat-bayes
#| eval: false
# library(brms)
# fit_b <- brm(yi | se(sei) ~ 1 + (1 | study), data = val, seed = 629,
#              prior = c(prior(normal(0, 2), class = Intercept), prior(student_t(3, 0, 0.5), class = sd)))
# d <- as_draws_df(fit_b)                                   # one row per posterior draw
# c_new <- plogis(d$b_Intercept + rnorm(nrow(d), 0, d$sd_study__Intercept))   # C in a new setting
# quantile(c_new, c(0.025, 0.975)); mean(c_new > 0.70)    # 95% prediction interval and P(C > 0.70)


## -----------------------------------------------------------------------------
#| label: tbl-cstat-grid
#| tbl-cap: "Pooled C-statistic, τ and the C-statistic in a new setting, frequentist (REML, HKSJ) and Bayesian (grid approximation, same priors as the brms code). Bayesian values are posterior medians with 95% credible intervals (CrI)."
set.seed(629)
# grid of mu (logit C from 0 to 2, C from 0.50 to 0.88) and tau. The posterior is negligible outside it.
g  <- expand.grid(mu = seq(0, 2, length.out = 400), tau = seq(0, 1.5, length.out = 400))
lp <- dnorm(g$mu, 0, 2, log = TRUE) + log(2 * dt(g$tau / 0.5, df = 3) / 0.5)   # log prior, N(0, 2^2) and half-t(3, scale 0.5).
# A t with scale s has density dt(x / s) / s, and the 2 folds it onto tau >= 0 (chapter 12 used s = 1).
for (i in seq_len(nrow(val)))                                                    # + log likelihood of each validation
  lp <- lp + dnorm(val$yi[i], g$mu, sqrt(val$sei[i]^2 + g$tau^2), log = TRUE)
s  <- g[sample(nrow(g), 40000, replace = TRUE, prob = exp(lp - max(lp))), ]      # posterior draws of (mu, tau)
c_new <- plogis(rnorm(nrow(s), s$mu, s$tau))                                     # C in a new setting
q3 <- \(x) sprintf("%.2f (%.2f to %.2f)", median(x), quantile(x, 0.025), quantile(x, 0.975))
tibble::tibble(
  Quantity = c("Pooled C", "τ (logit scale)", "C in a new setting", "P(C > 0.70 in a new setting)"),
  `Frequentist, estimate (95% CI or PI)` = c(sprintf("%.2f (%.2f to %.2f)", pr$pred, pr$ci.lb, pr$ci.ub),
                                             sprintf("%.2f (%.2f to %.2f)", res$tau2^0.5, ci_tau[2], ci_tau[3]),
                                             sprintf("%.2f (%.2f to %.2f)", pr$pred, pr$pi.lb, pr$pi.ub), "not available"),
  `Bayesian, median (95% CrI)` = c(q3(plogis(s$mu)), q3(s$tau), q3(c_new), sprintf("%.2f", mean(c_new > 0.70)))) |>
  kable(align = "lcc")

