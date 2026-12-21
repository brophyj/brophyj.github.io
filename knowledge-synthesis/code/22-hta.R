# R code for chapter: 22-hta.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch22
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
  library(mgcv)      # generalised additive models, for EVPPI
})
navy <- "#041E42"; red <- "#B22222"; green <- "#2E7D32"; orange <- "#E69F00"


## -----------------------------------------------------------------------------
#| label: fig-mcgregor
#| fig-cap: "Extra cost per coronary bypass operation by annual volume, reproducing the cost model of McGregor and Pelletier (1978, 1976 Canadian dollars, physicians' fees excluded)."
#| fig-width: 7
#| fig-height: 3.6
ops <- 5:1000                                               # operations per year
cost_per_op <- 18993 * ceiling(ops / 400) / ops + 733       # fixed cost shared + variable cost
ggplot(tibble::tibble(ops, cost_per_op), aes(ops, cost_per_op)) +
  geom_line(linewidth = 1, colour = navy) +
  geom_vline(xintercept = c(50, 200), linetype = 2, colour = red) +
  annotate("text", x = c(55, 205), y = c(3800, 3000), hjust = 0, size = 3.3, colour = red,
           label = c("~50, steep rise below", "~200, suggested\nfor good outcomes")) +
  labs(x = "Operations per year", y = "Extra cost per operation ($)")


## -----------------------------------------------------------------------------
#| label: tbl-absolute
#| tbl-cap: "The same relative risk, 0.75, at four baseline risks (ARR = baseline risk × 0.25, NNT = 1/ARR, rounded, for one year of treatment)."
tibble::tibble(`Baseline risk per year` = c(0.08, 0.15, 0.25, 0.35)) |>
  mutate(`Absolute risk reduction` = `Baseline risk per year` * 0.25,   # 1 - RR = 0.25
         NNT = round(1 / `Absolute risk reduction`),
         across(1:2, \(x) sprintf("%.2f%%", 100 * x))) |>              # show risks as percentages
  kable(align = "ccc")


## -----------------------------------------------------------------------------
#| label: bucher
trials <- tibble::tribble(
  ~trial,            ~treat,          ~hr,  ~lo,  ~hi,
  "EMPHASIS-HF",     "Eplerenone",    0.63, 0.54, 0.74,
  "PARADIGM-HF",     "Sac/val",       0.80, 0.73, 0.87,
  "DAPA-HF",         "Dapagliflozin", 0.74, 0.65, 0.85,
  "EMPEROR-Reduced", "Empagliflozin", 0.75, 0.65, 0.86) |>
  mutate(loghr = log(hr), se = (log(hi) - log(lo)) / (2 * qnorm(0.975)))   # SE from the 95% CI
trials |>
  transmute(Trial = trial, Drug = treat, `HR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi),
            `log HR` = round(loghr, 3), `SE of log HR` = round(se, 3)) |>
  kable(align = "llccc", caption = "Input to the indirect comparison, each drug against its own trial's control.")

# 1. By hand: dapagliflozin (row 3) minus sacubitril/valsartan (row 2) on the log scale
d_hand  <- trials$loghr[3] - trials$loghr[2]
se_hand <- sqrt(trials$se[3]^2 + trials$se[2]^2)

# 2. With metafor: rma() fits a meta-analysis or meta-regression; ~ 0 + treat gives one
#    coefficient per drug and no intercept
nma <- rma(yi = loghr, sei = se, mods = ~ 0 + treat, data = trials, method = "EE")
# The coefficients are in alphabetical order of drug, which fixes the contrast vector below
tibble::tibble(Position = 1:4, Coefficient = names(coef(nma)), `log HR` = round(unname(coef(nma)), 3)) |>
  kable(align = "clc", caption = "Coefficients of the meta-regression, in the order metafor stores them.")
# predict() applies the contrast (+1 x Dapagliflozin, -1 x Sac/val) and back-transforms with exp
bd <- predict(nma, newmods = c(1, 0, 0, -1), transf = exp)      # dapagliflozin vs sac/val
tibble::tibble(Method = c("By hand (Bucher formula)", "metafor contrast"),
               `HR, dapagliflozin vs sac/val` = c(exp(d_hand), bd$pred),
               `95% CI lower` = c(exp(d_hand - 1.96 * se_hand), bd$ci.lb),
               `95% CI upper` = c(exp(d_hand + 1.96 * se_hand), bd$ci.ub)) |>
  kable(digits = 2, align = "lccc", caption = "Indirect comparison of dapagliflozin with sacubitril/valsartan.")


## -----------------------------------------------------------------------------
#| label: fig-combination
#| fig-cap: "Each drug against its own trial's control (navy), and the combination of sacubitril/valsartan, a mineralocorticoid antagonist and an SGLT2 inhibitor estimated by multiplying hazard ratios (red). Outcome is cardiovascular death or HF hospitalisation (for DAPA-HF in the navy row, its primary outcome, which also counted urgent HF visits)."
#| fig-width: 8
#| fig-height: 3.4
combo_l  <- log(0.80) + log(0.63) + log(0.75)                    # sum of log HRs = log of product
combo_se <- sqrt(trials$se[2]^2 + trials$se[1]^2 + ((log(0.85) - log(0.65)) / 3.92)^2)  # variances add
bind_rows(mutate(trials, type = "Each drug vs its own control"),
          tibble::tibble(treat = "ARNI + MRA + SGLT2i vs ACEi", hr = exp(combo_l),
                         lo = exp(combo_l - 1.96 * combo_se), hi = exp(combo_l + 1.96 * combo_se),
                         type = "Combination")) |>
  # fct_inorder() and fct_rev() (forcats package) keep the rows in the order entered, top to bottom
  mutate(treat = forcats::fct_rev(forcats::fct_inorder(treat))) |>
  ggplot(aes(hr, treat, colour = type)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  scale_x_log10(breaks = c(0.3, 0.5, 0.7, 1)) +
  scale_colour_manual(values = c(Combination = red, `Each drug vs its own control` = navy), name = NULL) +
  labs(x = "Hazard ratio (log scale)", y = NULL) + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: markov-rates
# p2r(): annual probability -> constant annual rate. r2p(): rate -> probability.
# Needed because a hazard ratio multiplies a rate, not a probability.
p2r <- function(p) -log(1 - p); r2p <- function(r) 1 - exp(-r)

tibble::tibble(Step = c("Annual probability", "Annual rate, p2r(0.10)", "Rate x HR 0.70",
                        "Back to probability, r2p()", "Shortcut, 0.10 x 0.70"),
               Value = c(0.10, p2r(0.10), p2r(0.10) * 0.70, r2p(p2r(0.10) * 0.70), 0.10 * 0.70)) |>
  kable(digits = 4, align = "lc", caption = "Applying a hazard ratio of 0.70 to an annual hospitalisation probability of 0.10.")

# Transition matrices for the two arms, built exactly as inside hf_model() below
trans <- function(hr_hosp, hr_cvd, p_hosp = .10, p_cvd = .06, p_cvd_post = .15, p_oth = .03) {
  ph <- r2p(p2r(p_hosp) * hr_hosp); pc <- r2p(p2r(p_cvd) * hr_cvd); pcp <- r2p(p2r(p_cvd_post) * hr_cvd)
  tibble::tibble(From = c("Stable", "Post-hosp", "Dead"),
                 `To Stable` = c(1 - ph - pc - p_oth, 0, 0),
                 `To Post-hosp` = c(ph, 1 - pcp - p_oth, 0),
                 `To Dead` = c(pc + p_oth, pcp + p_oth, 1))
}
bind_rows(mutate(trans(1, 1), Arm = "Standard care"),
          mutate(trans(.70, .82), Arm = "Dapagliflozin")) |>
  relocate(Arm) |>
  kable(digits = 3, align = "llccc", caption = "Annual transition probabilities in the two arms.")


## -----------------------------------------------------------------------------
#| label: markov
# hf_model(): three-state Markov cohort model of HFrEF.
#   Takes hazard ratios for HF hospitalisation and CV death, baseline annual probabilities,
#   utilities, annual costs per state, the annual drug cost, cycles and discount rate.
#   Returns c(cost, qaly), discounted totals per patient. Used for the base case and the PSA.
hf_model <- function(hr_hosp = 1, hr_cvd = 1, p_hosp = .10, p_cvd = .06, p_cvd_post = .15,
                     p_oth = .03, u_stable = .78, u_post = .65, dis_hosp = .10,
                     c_stable = 1500, c_post = 2500, c_hosp = 4000, c_drug = 0,
                     cycles = 30, disc = .035) {
  ph  <- r2p(p2r(p_hosp) * hr_hosp)              # HRs act on rates
  pc  <- r2p(p2r(p_cvd) * hr_cvd)
  pcp <- r2p(p2r(p_cvd_post) * hr_cvd)
  P <- matrix(c(1 - ph - pc - p_oth, ph,              pc + p_oth,     # from Stable
                0,                   1 - pcp - p_oth, pcp + p_oth,    # from Post-hosp
                0,                   0,               1), 3, byrow = TRUE)
  s <- c(1, 0, 0); cost <- qaly <- 0             # everyone starts Stable
  for (t in 1:cycles) {
    hosp  <- s[1] * ph                           # hospitalised this cycle
    s_new <- as.vector(s %*% P)                  # proportions in each state next cycle
    d     <- 1 / (1 + disc)^(t - 1)              # discounting
    alive <- (s[1:2] + s_new[1:2]) / 2           # half-cycle correction
    qaly  <- qaly + d * (sum(alive * c(u_stable, u_post)) - hosp * dis_hosp)
    cost  <- cost + d * (sum(alive * (c(c_stable, c_post) + c_drug)) + hosp * c_hosp)
    s <- s_new
  }
  c(cost = cost, qaly = qaly)
}
sc <- hf_model(); tx <- hf_model(hr_hosp = .70, hr_cvd = .82, c_drug = 477)
tibble::tibble(Arm = c("Standard care", "Dapagliflozin", "Difference (dapagliflozin minus standard care)"),
               `Discounted cost per patient (£)` = round(c(sc[["cost"]], tx[["cost"]], tx[["cost"]] - sc[["cost"]])),
               `Discounted QALYs per patient` = round(c(sc[["qaly"]], tx[["qaly"]], tx[["qaly"]] - sc[["qaly"]]), 3)) |>
  kable(align = "lcc", format.args = list(big.mark = ","),
        caption = "Deterministic results of the Markov model over 30 years.")
icer_det <- unname((tx - sc)[1] / (tx - sc)[2])  # ICER = incremental cost / incremental QALYs


## -----------------------------------------------------------------------------
#| label: markov-one-cycle
P_sc <- as.matrix(trans(1, 1)[, -1])           # standard-care transition matrix (drop the From column)
P_tx <- as.matrix(trans(.70, .82)[, -1])       # dapagliflozin
s0 <- c(1, 0, 0)                               # everyone Stable at the start
s1 <- as.vector(s0 %*% P_sc)                   # after one cycle
s2 <- as.vector(s1 %*% P_sc)                   # after two cycles
tibble::tibble(`After cycle` = 0:2, Stable = c(s0[1], s1[1], s2[1]),
               `Post-hosp` = c(s0[2], s1[2], s2[2]), Dead = c(s0[3], s1[3], s2[3])) |>
  kable(digits = 3, align = "cccc", caption = "Proportion of the standard-care cohort in each state over the first two cycles.")


## -----------------------------------------------------------------------------
#| label: fig-markov-trace
#| fig-cap: "Markov trace, the proportion of the cohort in each state over 30 years, for standard care and dapagliflozin (undiscounted)."
#| fig-width: 8
#| fig-height: 3.6
# trace_states(): takes a 3 x 3 transition matrix, returns a data frame of the proportion
#   in Stable, Post-hosp and Dead after 0, 1, ..., cycles. Shows what hf_model() does inside its loop.
trace_states <- function(P, cycles = 30) {
  s <- c(1, 0, 0); out <- matrix(NA, cycles + 1, 3); out[1, ] <- s
  for (t in 1:cycles) { s <- as.vector(s %*% P); out[t + 1, ] <- s }
  tibble::tibble(year = 0:cycles, Stable = out[, 1], `Post-hosp` = out[, 2], Dead = out[, 3])
}
tr <- bind_rows(mutate(trace_states(P_sc), arm = "Standard care"),
                mutate(trace_states(P_tx), arm = "Dapagliflozin"))
alive10 <- tr |> filter(year == 10) |> mutate(alive = 1 - Dead)   # quoted below
tr |> pivot_longer(c(Stable, `Post-hosp`, Dead), names_to = "state") |>
  mutate(state = factor(state, c("Stable", "Post-hosp", "Dead"))) |>
  ggplot(aes(year, value, colour = state, linetype = arm)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c(Stable = navy, `Post-hosp` = orange, Dead = "grey40"), name = NULL) +
  labs(x = "Years", y = "Proportion of cohort", linetype = NULL) + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: psa-inputs
set.seed(2026); n_psa <- 5000
# beta_ms(): n beta draws with mean m and SD s (method of moments). Used for utilities.
beta_ms  <- function(n, m, s) { a <- m * (m * (1 - m) / s^2 - 1); rbeta(n, a, a * (1 - m) / m) }
# gamma_ms(): n gamma draws with mean m and SD s (shape = (m/s)^2, rate = m/s^2). Used for costs.
gamma_ms <- function(n, m, s) rgamma(n, shape = (m / s)^2, rate = m / s^2)
pars <- tibble::tibble(
  lhr_hosp = rnorm(n_psa, log(.70), (log(.83) - log(.59)) / 3.92),   # DAPA-HF, HF hospitalisation
  lhr_cvd  = rnorm(n_psa, log(.82), (log(.98) - log(.69)) / 3.92),   # DAPA-HF, CV death
  p_hosp = rbeta(n_psa, 50, 450), p_cvd = rbeta(n_psa, 30, 470), p_cvd_post = rbeta(n_psa, 30, 170),
  u_stable = beta_ms(n_psa, .78, .03), u_post = beta_ms(n_psa, .65, .05),
  c_hosp = gamma_ms(n_psa, 4000, 800), c_post = gamma_ms(n_psa, 2500, 500),
  c_stable = gamma_ms(n_psa, 1500, 300))
pars |>
  mutate(across(c(lhr_hosp, lhr_cvd), exp)) |>                     # show HRs, not log HRs
  pivot_longer(everything(), names_to = "Input") |>                 # pivot_longer() (tidyr): one row per draw and input
  summarise(.by = Input, Mean = mean(value), SD = sd(value),
            `2.5th percentile` = quantile(value, .025), `97.5th percentile` = quantile(value, .975)) |>
  mutate(Input = recode(Input, lhr_hosp = "HR, HF hospitalisation", lhr_cvd = "HR, CV death",
                        p_hosp = "P(hospitalisation), stable", p_cvd = "P(CV death), stable",
                        p_cvd_post = "P(CV death), post-hosp", u_stable = "Utility, stable",
                        u_post = "Utility, post-hosp", c_hosp = "Cost of a hospitalisation (£)",
                        c_post = "Annual cost, post-hosp (£)", c_stable = "Annual cost, stable (£)"),
         Distribution = c("Log-normal", "Log-normal", rep("Beta", 5), rep("Gamma", 3)),
         is_cost = Mean > 10,                                           # costs to whole pounds, others to 3 decimals
         across(Mean:`97.5th percentile`, \(x) ifelse(is_cost, format(round(x), big.mark = ","), sprintf("%.3f", x)))) |>
  select(Input, Distribution, everything(), -is_cost) |>
  kable(align = "llcccc",
        caption = "The sampled PSA inputs (5000 draws). The two hazard ratios are shown on the HR scale.")


## -----------------------------------------------------------------------------
#| label: psa
psa <- pmap_dfr(pars, function(lhr_hosp, lhr_cvd, ...) {
  a <- hf_model(...)                                                  # standard care
  b <- hf_model(hr_hosp = exp(lhr_hosp), hr_cvd = exp(lhr_cvd), c_drug = 477, ...)   # dapagliflozin
  tibble::tibble(dC = b[["cost"]] - a[["cost"]], dQ = b[["qaly"]] - a[["qaly"]])
})
icer_psa <- mean(psa$dC) / mean(psa$dQ)        # probabilistic ICER: ratio of the means
tibble::tibble(Quantity = c("Incremental cost (£)", "Incremental QALYs"),
               Mean = c(mean(psa$dC), mean(psa$dQ)),
               `2.5th percentile` = c(quantile(psa$dC, .025), quantile(psa$dQ, .025)),
               `97.5th percentile` = c(quantile(psa$dC, .975), quantile(psa$dQ, .975))) |>
  kable(digits = 2, align = "lccc", format.args = list(big.mark = ","),
        caption = "Incremental cost and QALYs of dapagliflozin over 5000 PSA draws (the percentiles give a 95% uncertainty interval).")


## -----------------------------------------------------------------------------
#| label: fig-ceac
#| fig-cap: "Left, 5000 PSA draws on the cost-effectiveness plane, with the £20,000/QALY line (red) and the mean (diamond). Points below the line are cost-effective at £20,000. Right, the cost-effectiveness acceptability curve, the probability that dapagliflozin is cost-effective at each threshold."
#| fig-width: 10
#| fig-height: 4
wtp  <- seq(0, 40000, 500)
# map_dbl() (purrr) applies the function to each threshold and returns a numeric vector
ceac <- tibble::tibble(wtp, p = map_dbl(wtp, \(w) mean(w * psa$dQ - psa$dC > 0)))  # P(NMB > 0)
p20 <- ceac$p[ceac$wtp == 20000]; p5 <- ceac$p[ceac$wtp == 5000]
g1 <- ggplot(psa, aes(dQ, dC)) +
  geom_point(alpha = .15, size = .6, colour = navy) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_vline(xintercept = 0, colour = "grey50") +
  geom_abline(slope = 20000, intercept = 0, colour = red) +
  annotate("point", x = mean(psa$dQ), y = mean(psa$dC), colour = red, size = 3, shape = 18) +
  labs(x = "Incremental QALYs", y = "Incremental cost (£)")
g2 <- ggplot(ceac, aes(wtp / 1000, p)) +
  geom_line(linewidth = 1.2, colour = navy) +
  geom_vline(xintercept = c(5, 20), linetype = c(3, 2), colour = red) +
  annotate("text", x = c(5, 20) + 0.8, y = c(p5, p20) - 0.06, hjust = 0, size = 3.3,
           label = sprintf("%.0f%% at £%s", 100 * c(p5, p20), c("5,000", "20,000"))) +
  labs(x = "Willingness to pay (£000 per QALY)", y = "P(cost-effective)") + ylim(0, 1)
patchwork::wrap_plots(g1, g2)        # wrap_plots() (patchwork) places the two plots side by side


## -----------------------------------------------------------------------------
#| label: magnesium
mag <- tibble::tribble(~study, ~year, ~Ee, ~Ne, ~Ec, ~Nc,
  "Morton",1984,1,40,2,36,       "Rasmussen",1986,9,135,23,135, "Smith",1986,2,200,7,200,
  "Abraham",1987,1,48,1,46,      "Feldstedt",1988,10,150,8,148, "Shechter",1989,1,59,9,56,
  "Ceremuzynski",1989,1,25,3,23, "Bertschat",1989,0,22,1,21,    "Singh",1990,6,76,11,75,
  "Pereira",1990,1,27,7,27,      "Shechter",1991,2,89,12,80,    "Golf",1991,5,23,13,33,
  "Thogersen",1991,4,130,8,122,  "LIMIT-2",1992,90,1159,118,1157, "Shechter",1995,4,107,17,108) |>
  mutate(study = paste(study, year))
# escalc() adds yi (log OR) and vi (its variance); Bertschat's zero cell gets the default 0.5 correction
mag_es <- escalc(measure = "OR", ai = Ee, n1i = Ne, ci = Ec, n2i = Nc, data = mag) |>
  mutate(sei = sqrt(vi))
re_mag <- rma(yi, vi, data = mag_es, method = "DL")              # all 15 trials
lim <- mag$study == "LIMIT-2 1992"
re_small <- rma(yi, vi, data = mag_es[!lim, ], method = "DL")    # the 14 small trials
or_limit <- exp(mag_es$yi[lim] + c(0, -1.96, 1.96) * mag_es$sei[lim])   # LIMIT-2 alone
pi_mag <- predict(re_mag, transf = exp)                          # pooled OR, CI and prediction interval
tibble::tibble(
  Analysis = c("All 15 trials", "14 small trials", "LIMIT-2 alone"),
  Patients = c(sum(mag$Ne + mag$Nc), sum(mag$Ne[!lim] + mag$Nc[!lim]), sum(mag$Ne[lim] + mag$Nc[lim])),
  Deaths = c(sum(mag$Ee + mag$Ec), sum(mag$Ee[!lim] + mag$Ec[!lim]), sum(mag$Ee[lim] + mag$Ec[lim])),
  `OR (95% CI)` = c(sprintf("%.2f (%.2f to %.2f)", pi_mag$pred, pi_mag$ci.lb, pi_mag$ci.ub),
                    sprintf("%.2f (%.2f to %.2f)", exp(coef(re_small)), exp(re_small$ci.lb), exp(re_small$ci.ub)),
                    sprintf("%.2f (%.2f to %.2f)", or_limit[1], or_limit[2], or_limit[3])),
  `95% prediction interval` = c(sprintf("%.2f to %.2f", pi_mag$pi.lb, pi_mag$pi.ub), "", ""),
  `I² (%)` = c(sprintf("%.0f", re_mag$I2), "", "")) |>
  kable(align = "lcccccc", format.args = list(big.mark = ","),
        caption = "Intravenous magnesium and death after myocardial infarction, before ISIS-4 (odds ratios, DerSimonian-Laird random effects).")


## -----------------------------------------------------------------------------
#| label: magnesium-brms
#| eval: false
# library(brms)
# fit_mag <- brm(yi | se(sei) ~ 1 + (1 | study), data = mag_es,
#                prior = c(prior(normal(0, 1), class = Intercept), prior(normal(0, 0.5), class = sd)),
#                control = list(adapt_delta = 0.95), seed = 629)
# dr <- as_draws_df(fit_mag)[, c("b_Intercept", "sd_study__Intercept")]   # mu and tau, 4000 draws
# # saved as data/ch22/magnesium_draws.csv, with the second column renamed sd_study


## -----------------------------------------------------------------------------
#| label: fig-magnesium
#| fig-cap: "Magnesium after myocardial infarction. Posterior for the mean effect and posterior predictive distribution for a new trial (random-effects model of the 15 trials), and the result of ISIS-4 (red band, 95% CI)."
#| fig-width: 7.5
#| fig-height: 3.8
dr <- read.csv("data/ch22/magnesium_draws.csv")          # 4000 posterior draws from fit_mag
set.seed(629)
theta_new <- rnorm(nrow(dr), dr$b_Intercept, dr$sd_study)  # predictive: a new trial
isis <- escalc(measure = "OR", ai = 2216, n1i = 29011, ci = 2103, n2i = 29039)
isis_or <- exp(isis$yi + c(0, -1, 1) * 1.96 * sqrt(isis$vi))  # ISIS-4 OR and 95% CI
tibble::tibble(`Mean effect (posterior)` = exp(dr$b_Intercept), `New trial (predictive)` = exp(theta_new)) |>
  pivot_longer(everything()) |>
  ggplot(aes(value, fill = name)) +
  geom_density(alpha = .5, colour = NA) +
  annotate("rect", xmin = isis_or[2], xmax = isis_or[3], ymin = 0, ymax = Inf, fill = red, alpha = .35) +
  annotate("text", x = isis_or[1], y = 3.5, label = "ISIS-4", colour = red, hjust = -0.2) +
  geom_vline(xintercept = 1, linetype = 2) +
  scale_x_log10(limits = c(0.1, 2.5), breaks = c(0.1, 0.25, 0.5, 1, 2)) +
  scale_fill_manual(values = c(navy, orange), name = NULL) +
  labs(x = "Odds ratio for death (log scale)", y = "Density") + theme(legend.position = "top")
# print(c(median(exp(dr$b_Intercept)), median(exp(theta_new))))   # posterior and predictive medians, quoted below


## -----------------------------------------------------------------------------
#| label: evpi-toy
inb_toy <- c(300, -100, 500, -200)       # INB of the new drug (£) in four equally likely worlds
tibble::tibble(World = 1:4, INB = inb_toy,
               `Best choice if world known` = ifelse(inb_toy > 0, "New drug", "Standard care"),
               `Net benefit gained by best choice, max(INB, 0)` = pmax(inb_toy, 0)) |>
  kable(align = "cccc", caption = "Toy example of EVPI with four worlds.")


## -----------------------------------------------------------------------------
#| label: evpi
# evpi_at(): per-patient EVPI (£) at willingness to pay lam, from the PSA draws in psa.
#   Takes a threshold, returns a single number. Needed for the EVPI curve and the research decision.
evpi_at <- function(lam) {
  inb <- lam * psa$dQ - psa$dC                      # incremental NB of dapagliflozin
  mean(pmax(inb, 0)) - max(mean(inb), 0)            # perfect information - decide now
}
evpi_curve <- tibble::tibble(wtp = seq(0, 30000, 250)) |> mutate(evpi = map_dbl(wtp, evpi_at))
pop <- 75000 * sum(1 / 1.035^(0:9))   # illustrative: 75,000 new patients/yr for 10 years, discounted
ev6 <- evpi_at(6000); ev20 <- evpi_at(20000)
tibble::tibble(`Willingness to pay (£/QALY)` = c("6,000", "20,000"),
               `EVPI per patient (£)` = round(c(ev6, ev20)),
               `Population EVPI (£ million)` = round(c(ev6, ev20) * pop / 1e6, 1)) |>
  kable(align = "ccc", caption = sprintf("EVPI per patient and for a discounted population of %s patients.",
                                         format(round(pop), big.mark = ",")))


## -----------------------------------------------------------------------------
#| label: fig-evpi
#| fig-cap: "Per-patient EVPI for the dapagliflozin model at each willingness to pay. EVPI peaks near the ICER (dashed), where the two options are closest."
#| fig-width: 7
#| fig-height: 3.6
ggplot(evpi_curve, aes(wtp / 1000, evpi)) +
  geom_line(linewidth = 1.2, colour = navy) +
  geom_vline(xintercept = icer_psa / 1000, linetype = 2, colour = red) +
  annotate("point", x = c(6, 20), y = c(ev6, ev20), size = 3, colour = red) +
  annotate("text", x = c(6, 20) + 0.5, y = c(ev6, ev20) + 12, hjust = 0, size = 3.4,
           label = sprintf("£%.0f at £%s", c(ev6, ev20), c("6,000", "20,000"))) +
  labs(x = "Willingness to pay (£000 per QALY)", y = "EVPI per patient (£)")


## -----------------------------------------------------------------------------
#| label: fig-evppi-gam
#| fig-cap: "Incremental net benefit at £6,000 per QALY in each PSA draw against its hazard ratio for HF hospitalisation, with the GAM fit (red). The curve is the expected INB given the HR, and the scatter around it is the uncertainty in all the other parameters."
#| fig-width: 7
#| fig-height: 3.8
dat6 <- bind_cols(pars, inb = 6000 * psa$dQ - psa$dC)
fit_h <- gam(inb ~ s(lhr_hosp), data = dat6)          # gam() (mgcv): smooth regression of INB on one parameter
ggplot(mutate(dat6, fit = fitted(fit_h)), aes(exp(lhr_hosp), inb)) +
  geom_point(alpha = .15, size = .6, colour = navy) +
  geom_line(aes(y = fit), colour = red, linewidth = 1.1) +
  geom_hline(yintercept = 0, linetype = 2) +
  labs(x = "Hazard ratio for HF hospitalisation", y = "Incremental net benefit (£)")


## -----------------------------------------------------------------------------
#| label: tbl-evppi
#| tbl-cap: "EVPPI by parameter group at £6,000 and £20,000 per QALY, estimated by GAM regression on the PSA draws."
# evppi(): per-patient EVPPI (£) at threshold lam for the parameters named in a one-sided
#   formula of s() terms. Regresses the PSA's INB on those parameters with a GAM (mgcv) and
#   applies the EVPI formula to the fitted values. Needed to see which research would be worth most.
evppi <- function(formula, lam = 6000) {
  dat <- bind_cols(pars, inb = lam * psa$dQ - psa$dC)
  g <- fitted(gam(update(formula, inb ~ .), data = dat))     # E[INB | phi]
  mean(pmax(g, 0)) - max(mean(g), 0)
}
groups <- list(`Treatment effects (HRs)` = ~ s(lhr_hosp) + s(lhr_cvd),
               `Baseline event risks`    = ~ s(p_hosp) + s(p_cvd) + s(p_cvd_post),
               `Utilities`               = ~ s(u_stable) + s(u_post),
               `Costs`                   = ~ s(c_hosp) + s(c_post) + s(c_stable))
ev <- tibble::tibble(Group = names(groups),
                     evppi6  = map_dbl(groups, evppi, lam = 6000),
                     evppi20 = map_dbl(groups, evppi, lam = 20000))
ev |> arrange(desc(evppi6)) |>
  mutate(`£ per patient at £6,000` = round(evppi6), `£ million at £6,000` = round(evppi6 * pop / 1e6, 1),
         `% of EVPI at £6,000` = round(100 * evppi6 / ev6),
         `£ per patient at £20,000` = round(evppi20, 1),
         `Research it points to` = c(`Treatment effects (HRs)` = "Trial or updated meta-analysis",
                                     Costs = "Costing study", Utilities = "Preference study",
                                     `Baseline event risks` = "Cohort study")[Group]) |>
  select(-evppi6, -evppi20) |> kable(align = "lccccl")


## -----------------------------------------------------------------------------
#| label: fig-xigris
#| fig-cap: "Cumulative meta-analysis of the three trials of drotrecogin alfa (28-day mortality, random effects after the first trial)."
#| fig-width: 7
#| fig-height: 2.8
xig <- tibble::tibble(study = c("PROWESS 2001", "ADDRESS 2005", "PROWESS-SHOCK 2012"),
                      ai = c(210, 247, 223), n1 = c(850, 1333, 846),
                      ci = c(259, 222, 202), n2 = c(840, 1307, 834))
cum <- map_dfr(1:3, function(k) {             # map_dfr() (purrr): run for k = 1, 2, 3 and stack rows
  r <- rma(measure = "RR", ai = ai, n1i = n1, ci = ci, n2i = n2, data = xig[1:k, ],
           method = if (k == 1) "EE" else "DL")
  tibble::tibble(label = paste0("+ ", xig$study[k]), est = exp(r$b[1]), lo = exp(r$ci.lb), hi = exp(r$ci.ub))
}) |> mutate(label = forcats::fct_rev(forcats::fct_inorder(label)))
# print(cum)   # pooled RR and 95% CI after each trial, the second row is quoted below
ggplot(cum, aes(est, label)) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = navy) +
  scale_x_log10(breaks = c(0.6, 0.8, 1, 1.25, 1.5)) +
  labs(x = "Relative risk of death (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: ipi-calibrate
# fit_cure(): takes a median survival (months) and 2-year survival, returns the cure
#   fraction pi and monthly hazard lam of a mixture-cure curve that matches both.
fit_cure <- function(med, s24) {
  f <- function(p) (p[1] + (1 - p[1]) * exp(-p[2] * med) - 0.5)^2 +   # miss at the median
                   (p[1] + (1 - p[1]) * exp(-p[2] * 24) - s24)^2       # miss at 24 months
  o <- optim(c(0.1, 0.1), f, method = "L-BFGS-B", lower = c(0, 0.001), upper = c(0.5, 1))$par
  list(pi = o[1], lam = o[2])
}
ctl <- fit_cure(6.4, 0.137); trt <- fit_cure(10.0, 0.216)
# S(): survival at months t for fitted curve p. Observed model to 24 months, then the
#   24-month survivors die at constant monthly hazard h_late. Used for both extrapolations.
S <- function(t, p, h_late) {
  s24 <- p$pi + (1 - p$pi) * exp(-p$lam * 24)
  ifelse(t <= 24, p$pi + (1 - p$pi) * exp(-p$lam * t), s24 * exp(-h_late * (t - 24)))
}
tibble::tibble(Arm = c("Control", "Ipilimumab"),
               `Cure fraction (pi)` = c(ctl$pi, trt$pi), `Monthly hazard (h)` = c(ctl$lam, trt$lam),
               `Target median (months)` = c(6.4, 10.0),
               `Fitted S at median` = c(S(6.4, ctl, 0), S(10.0, trt, 0)),
               `Target S(24)` = c(0.137, 0.216), `Fitted S(24)` = c(S(24, ctl, 0), S(24, trt, 0))) |>
  kable(digits = 3, align = "lcccccc", caption = "Mixture-cure curves calibrated to the published medians and 2-year survival.")


## -----------------------------------------------------------------------------
#| label: fig-ipi
#| fig-cap: "Illustrative survival curves calibrated to the published medians and 2-year survival of ipilimumab and control, extrapolated beyond 24 months under two assumptions about late mortality."
#| fig-width: 8
#| fig-height: 4
tt <- 0:120
curves <- bind_rows(
  tibble::tibble(t = tt, arm = "Ipilimumab", A = S(tt, trt, 0.005), B = S(tt, trt, 0.06)),
  tibble::tibble(t = tt, arm = "Control",    A = S(tt, ctl, 0.005), B = S(tt, ctl, 0.06)))
# gain(): mean survival gain in months up to month `upto`, for extrapolation column "A" or "B",
#   as the sum of monthly survival differences (area between the curves)
gain <- function(col, upto) sum(curves[[col]][curves$arm == "Ipilimumab" & curves$t <= upto] -
                                curves[[col]][curves$arm == "Control" & curves$t <= upto])
g24 <- gain("A", 24); gA <- gain("A", 120); gB <- gain("B", 120)
# print(c(g24, gA, gB))   # gains to 24 months and to 10 years under A and B, quoted below
curves |> pivot_longer(c(A, B), names_to = "extrap") |>
  mutate(extrap = recode(extrap, A = "2-year survivors cured (hazard 0.5%/month)",
                         B = "Disease continues (hazard 6%/month)")) |>
  ggplot(aes(t, value, colour = arm, linetype = extrap)) +
  geom_line(linewidth = 0.9) + geom_vline(xintercept = 24, colour = "grey50") +
  annotate("text", x = 26, y = 0.9, label = "end of\nobserved data", hjust = 0, size = 3) +
  scale_colour_manual(values = c(Control = "grey40", Ipilimumab = red), name = NULL) +
  labs(x = "Months", y = "Survival", linetype = NULL) +
  guides(linetype = guide_legend(nrow = 2)) + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: ipi-icer
cost_assumed <- 80000                          # ILLUSTRATIVE assumption, not a real price
tibble::tibble(Horizon = c("Observed, 24 months", "10 years, 2-year survivors cured (A)",
                           "10 years, disease continues (B)"),
               `Mean survival gain (months)` = c(g24, gA, gB)) |>
  mutate(`Life-years gained` = `Mean survival gain (months)` / 12,
         `Cost per life-year gained (£, assumed cost)` = round(cost_assumed / `Life-years gained`, -3)) |>
  kable(digits = 2, align = "lccc", format.args = list(big.mark = ","),
        caption = "Illustrative cost per life-year gained under an assumed incremental cost of £80,000 per patient (undiscounted).")

