# R code for chapter: 06-certainty-reporting.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch06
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
  library(metafor)
  library(robvis)
})


## -----------------------------------------------------------------------------
#| label: fig-emperor-rob
#| fig-cap: "RoB 2 assessment of the primary outcome of EMPEROR-Reduced."
#| fig-width: 5.5
#| fig-height: 2.3
#| out-width: "65%"
# robvis::rob_traffic_light() takes one row per study, with columns Study, D1-D5
# and Overall holding "Low", "Some concerns" or "High", and draws the traffic-light plot
rob_traffic_light(data.frame(Study = "EMPEROR-Reduced", D1 = "Low", D2 = "Low",
                             D3 = "Low", D4 = "Low", D5 = "Low", Overall = "Low"),
                  tool = "ROB2")


## -----------------------------------------------------------------------------
#| label: tbl-sglt2-two
#| tbl-cap: "Events and patients in four SGLT2 inhibitor trials."
sglt2 <- data.frame(
  study  = c("DAPA-HF", "EMPEROR-Reduced", "EMPEROR-Preserved", "DELIVER"),
  n_I    = c(2373, 1863, 2997, 3131),
  n_C    = c(2371, 1867, 2991, 3132),
  comp_I = c(386, 361, 415, 512),     # CV death or HF hospitalisation
  comp_C = c(502, 462, 511, 610),
  acm_I  = c(276, 249, 422, 497),     # death from any cause
  acm_C  = c(329, 266, 427, 526))
kable(sglt2, col.names = c("Trial", "N SGLT2i", "N placebo", "Composite SGLT2i",
                           "Composite placebo", "Deaths SGLT2i", "Deaths placebo"))


## -----------------------------------------------------------------------------
#| label: fit-both
comp <- escalc(measure = "RR", ai = comp_I, n1i = n_I, ci = comp_C, n2i = n_C,
               data = sglt2, slab = study)
acm  <- escalc(measure = "RR", ai = acm_I, n1i = n_I, ci = acm_C, n2i = n_C,
               data = sglt2, slab = study)
res_comp <- rma(yi, vi, data = comp, method = "REML")
res_acm  <- rma(yi, vi, data = acm,  method = "REML")
# print(comp)       # log RR (yi) and variance (vi) for each trial, shown as RRs in the next table
# print(res_comp)   # full model summary for the composite, key numbers in tbl-het-sglt2


## -----------------------------------------------------------------------------
#| label: tbl-sglt2-rr
#| tbl-cap: "Risk ratio (SGLT2 inhibitor vs placebo) with 95% CI in each trial, and each trial's weight in the random-effects model, for the two outcomes."
# rr_ci() takes log risk ratios and their variances (from escalc) and returns
# "RR (lower to upper)" strings with a 95% CI, so the trials can be read on the RR scale
rr_ci <- function(yi, vi) {
  sprintf("%.2f (%.2f to %.2f)", exp(yi), exp(yi - 1.96 * sqrt(vi)), exp(yi + 1.96 * sqrt(vi)))
}
trial_rr <- data.frame(
  Trial  = sglt2$study,
  comp   = rr_ci(comp$yi, comp$vi),
  comp_w = weights(res_comp),          # metafor::weights() gives each study's weight in %
  acm    = rr_ci(acm$yi, acm$vi),
  acm_w  = weights(res_acm))
kable(trial_rr, digits = c(0, 0, 1, 0, 1), row.names = FALSE,
      col.names = c("Trial", "Composite, RR (95% CI)", "Composite, weight (%)",
                    "Death, RR (95% CI)", "Death, weight (%)"))


## -----------------------------------------------------------------------------
#| label: fig-fe-re
#| fig-cap: "The same five studies summarised by a fixed-effect model (left) and a random-effects model (right). Squares are the study estimates and diamonds the pooled estimates, each with its 95% CI."
#| fig-width: 9
#| out-width: "100%"
#| fig-height: 3.5
# Five hypothetical studies: effect estimates (yi) and their variances (vi)
toy <- data.frame(study = paste("Study", LETTERS[1:5]),
                  yi = c(0.10, 0.85, 0.30, 1.05, 0.55),
                  vi = c(0.015, 0.020, 0.018, 0.022, 0.016))
fe_toy <- rma(yi, vi, data = toy, method = "FE",   slab = study)
# fe_toy$QE and fe_toy$QEp give Cochran's Q and its P value (quoted in the text)
re_toy <- rma(yi, vi, data = toy, method = "REML", slab = study)

# pooled_row() takes a fitted rma model and a panel name, and returns one plotting row
# (estimate and 95% CI) so the pooled result can be stacked under the studies
pooled_row <- function(fit, model) {
  data.frame(label = "Pooled estimate", est = fit$b[1], lo = fit$ci.lb, hi = fit$ci.ub,
             type = "Pooled", model = model)
}
# study_rows() takes a panel name and returns the five toy studies as plotting rows
# (estimate and 95% CI from yi +/- 1.96 sqrt(vi)), the same in both panels
study_rows <- function(model) {
  data.frame(label = toy$study, est = toy$yi,
             lo = toy$yi - 1.96 * sqrt(toy$vi), hi = toy$yi + 1.96 * sqrt(toy$vi),
             type = "Study", model = model)
}
toy_plot <- rbind(study_rows("Fixed-effect model"),   pooled_row(fe_toy, "Fixed-effect model"),
                  study_rows("Random-effects model"), pooled_row(re_toy, "Random-effects model"))
toy_plot$label <- factor(toy_plot$label, levels = rev(c(toy$study, "Pooled estimate")))

ggplot(toy_plot, aes(x = est, y = label, xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(width = 0.2, orientation = "y") +
  geom_point(aes(shape = type), size = 3.5) +
  scale_shape_manual(values = c(Study = 15, Pooled = 18), guide = "none") +
  facet_wrap(~ model) +
  labs(x = "Mean difference with 95% CI", y = NULL)


## -----------------------------------------------------------------------------
#| label: tbl-toy-weights
#| tbl-cap: "Weights of the five hypothetical studies of @fig-fe-re under the fixed-effect model, 1/v, and the random-effects model, 1/(v + τ²)."
toy_w <- data.frame(study = toy$study, yi = toy$yi, se = sqrt(toy$vi),
                    raw_fe = 1 / toy$vi, raw_re = 1 / (toy$vi + re_toy$tau2),
                    w_fe = weights(fe_toy), w_re = weights(re_toy))
toy_w <- rbind(toy_w, data.frame(study = "Sum", yi = NA, se = NA,
                                 raw_fe = sum(toy_w$raw_fe), raw_re = sum(toy_w$raw_re),
                                 w_fe = 100, w_re = 100))
options(knitr.kable.NA = "")   # print the empty cells of the Sum row as blanks
kable(toy_w, digits = c(0, 2, 3, 1, 1, 1, 1), row.names = FALSE,
      col.names = c("Study", "Effect estimate", "Standard error",
                    "Raw weight, fixed effect", "Raw weight, random effects",
                    "Weight, fixed effect (%)", "Weight, random effects (%)"))


## -----------------------------------------------------------------------------
#| label: tbl-het-hand
#| tbl-cap: "Heterogeneity statistics for the five hypothetical studies of @fig-fe-re, computed by hand from the formulas and by `metafor`. The prediction interval uses the REML fit and the normal percentile 1.96."
w     <- 1 / toy$vi                          # fixed-effect weights
theta <- sum(w * toy$yi) / sum(w)            # fixed-effect pooled estimate
Q     <- sum(w * (toy$yi - theta)^2)         # Cochran's Q
df    <- nrow(toy) - 1                       # k - 1
I2    <- max(0, (Q - df) / Q) * 100          # I squared, in %
C     <- sum(w) - sum(w^2) / sum(w)
tau2_dl <- max(0, (Q - df) / C)              # DerSimonian-Laird tau^2
dl_toy  <- rma(yi, vi, data = toy, method = "DL")    # metafor's DerSimonian-Laird fit
# Prediction interval from the REML fit: mu +/- 1.96 * sqrt(tau^2 + SE(mu)^2)
pi_hand <- re_toy$b[1] + c(-1, 1) * 1.96 * sqrt(re_toy$tau2 + re_toy$se^2)
pi_pkg  <- predict(re_toy)                   # metafor's prediction interval (normal)
het_toy <- data.frame(
  Statistic = c("Fixed-effect pooled estimate", "Cochran's Q", "I² (%)",
                "τ², DerSimonian and Laird", "95% PI, lower limit", "95% PI, upper limit"),
  By_hand   = c(theta, Q, I2, tau2_dl, pi_hand),
  metafor   = c(fe_toy$b[1], fe_toy$QE, dl_toy$I2, dl_toy$tau2, pi_pkg$pi.lb, pi_pkg$pi.ub))
kable(het_toy, digits = 3, col.names = c("Statistic", "By hand", "metafor"))
# Same interval with the t percentile on k - 2 = 3 df (quoted in the text)
pi_t_toy <- re_toy$b[1] + c(-1, 1) * qt(0.975, df = nrow(toy) - 2) *
  sqrt(re_toy$tau2 + re_toy$se^2)


## -----------------------------------------------------------------------------
#| label: tbl-het-sglt2
#| tbl-cap: "Heterogeneity in the four SGLT2 inhibitor trials of @tbl-sglt2-two (DAPA-HF, EMPEROR-Reduced, EMPEROR-Preserved and DELIVER), by outcome. Random-effects model (REML). Q has 3 degrees of freedom. PI, prediction interval with the *t* distribution on 2 degrees of freedom."
# Pooled risk ratio and its 95% CI, back-transformed from log RR
pi_comp <- predict(res_comp, transf = exp)
pi_acm  <- predict(res_acm,  transf = exp)
# pi_t() takes a fitted rma model and returns the 95% prediction interval on the RR scale,
# mu +/- t(k-2) * sqrt(tau^2 + SE^2), the formula above. metafor's default uses 1.96 instead.
pi_t <- function(fit) {
  exp(fit$b[1] + c(-1, 1) * qt(0.975, fit$k - 2) * sqrt(fit$tau2 + fit$se^2))
}
pi_t_comp <- pi_t(res_comp)
pi_t_acm  <- pi_t(res_acm)
# fmt_ub() prints an upper limit to 3 decimals when 2 decimals would round it to 1.00,
# so the reader can see on which side of 1 it falls
fmt_ub <- function(x) ifelse(round(x, 2) == 1, sprintf("%.3f", x), sprintf("%.2f", x))
het <- data.frame(
  Outcome = c("CV death or HF hospitalisation", "Death from any cause"),
  RR      = c(pi_comp$pred, pi_acm$pred),
  CI      = sprintf("%.2f to %s", c(pi_comp$ci.lb, pi_acm$ci.lb), fmt_ub(c(pi_comp$ci.ub, pi_acm$ci.ub))),
  PI      = sprintf("%.2f to %.2f", c(pi_t_comp[1], pi_t_acm[1]), c(pi_t_comp[2], pi_t_acm[2])),
  Q       = c(res_comp$QE, res_acm$QE),
  Q_p     = c(res_comp$QEp, res_acm$QEp),
  I2      = c(res_comp$I2, res_acm$I2),
  tau2    = c(res_comp$tau2, res_acm$tau2))       # between-trial variance (log RR scale)
# metafor::confint() on an rma fit gives a 95% CI for tau^2 by the Q-profile method
tau2_ci_comp <- confint(res_comp)$random["tau^2", ]
# print(pi_comp)        # metafor's normal-based PI, which equals the CI here (tau^2 = 0)
# print(tau2_ci_comp)   # estimate and 95% CI for tau^2, quoted in the callout below
kable(het, digits = c(0, 2, 0, 0, 2, 2, 0, 4),
      col.names = c("Outcome", "Pooled RR", "95% CI", "95% PI", "Q", "P (Q)", "I² (%)", "τ²"))


## -----------------------------------------------------------------------------
#| label: fig-sglt2-pi
#| fig-cap: "Cardiovascular death or hospitalisation for heart failure, random-effects model. The dotted line through the diamond is the 95% prediction interval with the *t* distribution on 2 degrees of freedom."
#| fig-width: 8.5
#| fig-height: 3.6
forest(res_comp, atransf = exp, header = "Trial",
       at = log(c(0.6, 0.8, 1, 1.25)), xlab = "Risk ratio (log scale)")
# Add the t-based prediction interval (pi_t_comp, log scale) as a dotted line on the summary row
segments(log(pi_t_comp[1]), -1, log(pi_t_comp[2]), -1, lty = "dotted", lwd = 2)


## -----------------------------------------------------------------------------
#| label: bcg-het
bcg <- rma(measure = "RR", ai = tpos, bi = tneg, ci = cpos, di = cneg,
           data = dat.bcg, method = "REML")
pi_bcg   <- predict(bcg, transf = exp)
pi_t_bcg <- pi_t(bcg)    # t-based prediction interval on the RR scale
# print(bcg)      # full model summary, I^2 quoted below
# print(pi_bcg)   # pooled RR and 95% CI quoted below (its normal-based PI is the one in chapter 4)
# print(pi_t_bcg) # t-based 95% PI, quoted below


## -----------------------------------------------------------------------------
#| label: ois-toy
# ois_binary() takes the control-group risk p_C, the risk ratio to be detected, alpha
# and power, and returns the number of participants per arm from the formula above,
# rounded up. We need it to judge whether a meta-analysis holds enough information.
ois_binary <- function(p_C, RR, alpha = 0.05, power = 0.80) {
  p_I <- p_C * RR
  z   <- qnorm(1 - alpha / 2) + qnorm(power)    # z_{1-alpha/2} + z_{1-beta}
  ceiling(z^2 * (p_C * (1 - p_C) + p_I * (1 - p_I)) / (p_C - p_I)^2)   # per arm
}
# Small example by hand: p_C = 0.20, RR = 0.80, so p_I = 0.16
z_sum   <- qnorm(0.975) + qnorm(0.80)
n_hand  <- z_sum^2 * (0.20 * 0.80 + 0.16 * 0.84) / (0.20 - 0.16)^2
ois_toy <- data.frame(Step = c("z(0.975) + z(0.80)", "Numerator", "Denominator (p_C - p_I)²",
                               "n per arm, by hand", "n per arm, ois_binary()"),
                      Value = c(z_sum, z_sum^2 * (0.20 * 0.80 + 0.16 * 0.84), (0.20 - 0.16)^2,
                                n_hand, ois_binary(0.20, 0.80)))
kable(ois_toy, digits = 4, col.names = c("Step", "Value"),
      caption = "Optimal information size for a control risk of 0.20 and a risk ratio of 0.80, by hand and with ois_binary().")


## -----------------------------------------------------------------------------
#| label: tbl-ois
#| tbl-cap: "Optimal information size (OIS) for the two outcomes of the four SGLT2 inhibitor trials of @tbl-sglt2-two. Control risk is the pooled placebo-group risk, the pooled RR is the effect to be detected (α = 0.05, power 80%), OIS is the total for both arms, and N is the total number of patients randomised in the four trials."
p_C_comp <- sum(sglt2$comp_C) / sum(sglt2$n_C)    # pooled control-group risk
p_C_acm  <- sum(sglt2$acm_C)  / sum(sglt2$n_C)
n_total  <- sum(sglt2$n_I + sglt2$n_C)

ois <- data.frame(
  Outcome  = c("CV death or HF hospitalisation", "Death from any cause"),
  p_C      = c(p_C_comp, p_C_acm),
  RR       = c(pi_comp$pred, pi_acm$pred),
  OIS      = 2 * c(ois_binary(p_C_comp, pi_comp$pred), ois_binary(p_C_acm, pi_acm$pred)),
  N        = n_total)
kable(ois, digits = c(0, 3, 2, 0, 0),
      col.names = c("Outcome", "Control risk", "Pooled RR", "OIS (total)", "N in review"),
      format.args = list(big.mark = ","))


## -----------------------------------------------------------------------------
#| label: tbl-grade-profile
#| tbl-cap: "GRADE evidence profile for SGLT2 inhibitors compared with placebo in heart failure. Each cell gives the judgement for one domain and, in brackets, the number of levels rated down. The evidence starts at high certainty because all four studies are randomised trials."
profile <- data.frame(
  Outcome      = c("CV death or HF hospitalisation", "Death from any cause"),
  rob          = c(0, 0),     # Domain 1, risk of bias (@sec-certainty-rob)
  inconsist    = c(0, 0),     # Domain 2, inconsistency (@sec-certainty-inconsistency)
  indirect     = c(0, 0),     # Domain 3, indirectness (@sec-certainty-indirectness)
  imprecision  = c(0, 1),     # Domain 4, imprecision (@sec-certainty-imprecision)
  pubbias      = c(0, 0))     # Domain 5, publication bias (@sec-certainty-pubbias)
levels_down <- rowSums(profile[, -1])
cert_level <- 4 - levels_down                 # 4 = high, 3 = moderate, 2 = low, 1 = very low
grade_label <- c("⊕◯◯◯ Very low", "⊕⊕◯◯ Low", "⊕⊕⊕◯ Moderate", "⊕⊕⊕⊕ High")[cert_level]
# show() turns a number of levels rated down into the wording used in GRADE tables
show <- function(x) ifelse(x == 0, "Not serious (0)", sprintf("Serious (−%d)", x))
profile_tab <- data.frame(profile$Outcome,
                          lapply(profile[, -1], show), grade_label)
profile_tab$pubbias <- ifelse(profile$pubbias == 0, "Undetected (0)", profile_tab$pubbias)
kable(profile_tab, row.names = FALSE,
      col.names = c("Outcome", "Risk of bias", "Inconsistency", "Indirectness",
                    "Imprecision", "Publication bias", "Certainty"))


## -----------------------------------------------------------------------------
#| label: tbl-sof
#| tbl-cap: "Summary of findings for SGLT2 inhibitors compared with placebo in heart failure. Risks and differences are cumulative over the trials' follow-up, not annual. Follow-up differed between the trials, so the absolute effects are approximate."
# per1000() takes a control-group risk and a risk ratio, and returns the risk difference
# per 1000 patients, p_C x (RR - 1) x 1000, rounded. It converts relative effects to absolute ones.
per1000 <- function(p_C, rr) round(1000 * p_C * (rr - 1))
sof <- data.frame(
  Outcome = c("CV death or HF hospitalisation", "Death from any cause"),
  Studies = sprintf("4 RCTs, %s patients", format(n_total, big.mark = ",")),
  Relative = sprintf("RR %.2f (%.2f to %s)",
                     c(pi_comp$pred, pi_acm$pred), c(pi_comp$ci.lb, pi_acm$ci.lb),
                     fmt_ub(c(pi_comp$ci.ub, pi_acm$ci.ub))),
  Control = sprintf("%.0f per 1000", 1000 * c(p_C_comp, p_C_acm)),
  Absolute = sprintf("%d per 1000 (%d to %d)",
                     c(per1000(p_C_comp, pi_comp$pred), per1000(p_C_acm, pi_acm$pred)),
                     c(per1000(p_C_comp, pi_comp$ci.lb), per1000(p_C_acm, pi_acm$ci.lb)),
                     c(per1000(p_C_comp, pi_comp$ci.ub), per1000(p_C_acm, pi_acm$ci.ub))),
  Certainty = grade_label,
  Reason = c("", "Rated down once for imprecision, as the CI includes effects smaller than a 10% relative reduction and the patients number about half the OIS"))
kable(sof, col.names = c("Outcome", "Studies and participants", "Relative effect (95% CI)",
                         "Risk with placebo", "Difference with SGLT2i", "Certainty", "Comments"))


## -----------------------------------------------------------------------------
#| label: fig-sof-two
#| fig-cap: "The two answers in a summary-of-findings table, for the SGLT2 inhibitor outcomes. Left, how large is the effect? The absolute difference in events per 1000 patients with an SGLT2 inhibitor, with its 95% confidence interval (negative values are fewer events). Right, how sure are we? The GRADE certainty of the evidence, shown as the number of filled circles out of four."
#| fig-width: 9
#| fig-height: 2.6
#| fig-alt: "Left panel. For CV death or HF hospitalisation, a reduction of about 40 per 1000. For death from any cause, a reduction of about 10 per 1000 whose interval reaches zero. Right panel. Four of four circles filled (high certainty) for the composite and three of four (moderate) for death."
library(patchwork)   # combines ggplot2 plots, here side by side with p1 + p2
outcomes <- c("CV death or HF hospitalisation", "Death from any cause")
sof_plot <- data.frame(
  outcome = factor(outcomes, levels = rev(outcomes)),
  est = c(per1000(p_C_comp, pi_comp$pred),  per1000(p_C_acm, pi_acm$pred)),
  lo  = c(per1000(p_C_comp, pi_comp$ci.lb), per1000(p_C_acm, pi_acm$ci.lb)),
  hi  = c(per1000(p_C_comp, pi_comp$ci.ub), per1000(p_C_acm, pi_acm$ci.ub)))
# Certainty: number of GRADE levels (4 = high, 3 = moderate, 2 = low, 1 = very low)
# expand.grid() makes one row for every outcome and circle position 1 to 4
cert <- expand.grid(outcome = factor(outcomes, levels = rev(outcomes)), pos = 1:4) |>
  mutate(level  = ifelse(outcome == "CV death or HF hospitalisation", cert_level[1], cert_level[2]),
         filled = pos <= level)
cert_lab <- data.frame(outcome = factor(outcomes, levels = rev(outcomes)),
                       label = c("High", "Moderate"))
p_size <- ggplot(sof_plot, aes(est, outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#041E42") +
  labs(title = "How large is the effect?",
       x = "Difference in events per 1000 patients", y = NULL)
p_sure <- ggplot(cert, aes(pos, outcome)) +
  geom_point(aes(fill = filled), shape = 21, size = 7, colour = "#041E42") +
  geom_text(data = cert_lab, aes(x = 5, label = label), hjust = 0, size = 4.2) +
  scale_fill_manual(values = c(`TRUE` = "#041E42", `FALSE` = "white"), guide = "none") +
  scale_x_continuous(limits = c(0.5, 6.8)) +
  labs(title = "How sure are we?", x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank())
p_size + p_sure + plot_layout(widths = c(3, 2))

