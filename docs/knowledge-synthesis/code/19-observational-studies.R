# R code for chapter: 19-observational-studies.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch19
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
  library(rms)          # rcs(): restricted cubic splines
  library(dosresmeta)   # dose-response meta-analysis
})


## -----------------------------------------------------------------------------
#| label: fig-obs-pool
#| fig-cap: "Eight simulated studies of an exposure with no effect, all sharing the same healthy-user bias (about 22% apparent protection). Points and lines are risk ratios with 95% CIs, and the green line marks the truth. The pooled estimate is precise, consistent and wrong."
#| fig-width: 7
#| fig-height: 4
set.seed(42)
k  <- 8
z  <- rnorm(k)                               # one standard-normal draw per study (sampling error, in SE units)
se <- runif(k, 0.06, 0.18)                   # standard error of each study's log RR
lr <- log(1.0) - 0.25 + z * se               # truth log RR = 0, plus the shared bias of -0.25, plus each study's own sampling error
pooled <- rma(lr, sei = se, method = "REML") # rma() (metafor): random-effects meta-analysis, REML estimate of tau^2
# print(pooled)   # full model summary; the pooled RR, its 95% CI, Q and I^2 are quoted below
tibble::tibble(label = c(paste("Study", 1:k), "Pooled"), rr = exp(c(lr, pooled$b)),
               lo = exp(c(lr - 1.96 * se, pooled$ci.lb)), hi = exp(c(lr + 1.96 * se, pooled$ci.ub)),
               type = c(rep("Study", k), "Pooled")) |>
  mutate(label = factor(label, levels = rev(label))) |>
  ggplot(aes(rr, label, colour = type)) +
  geom_vline(xintercept = 1, colour = "#2E7D32", linewidth = 1) +
  geom_pointrange(aes(xmin = lo, xmax = hi, shape = type)) +
  scale_colour_manual(values = c(Study = "#041E42", Pooled = "#B22222"), guide = "none") +
  scale_shape_manual(values = c(Study = 16, Pooled = 18), guide = "none") +
  labs(x = "Risk ratio, 95% CI (truth = 1)", y = NULL)


## -----------------------------------------------------------------------------
#| label: fig-or-rr
#| fig-cap: "The odds ratio corresponding to a constant risk ratio of 0.70, as baseline risk increases."
#| fig-width: 6
#| fig-height: 3.5
# or_from_rr() takes a baseline risk p0 (and a risk ratio, default 0.70) and returns the odds ratio
# that the same pair of risks implies. It is used for the curve below and for the numbers in the text.
or_from_rr <- \(p0, rr = 0.70) { p1 <- rr * p0; (p1 / (1 - p1)) / (p0 / (1 - p0)) }
tibble::tibble(p0 = seq(0.01, 0.5, 0.005)) |>
  mutate(or = or_from_rr(p0)) |>
  ggplot(aes(p0, or)) +
  geom_hline(yintercept = 0.70, linetype = "dashed", colour = "#041E42") +
  geom_line(colour = "#B22222", linewidth = 1.1) +
  annotate("text", x = 0.5, y = 0.72, hjust = 1, label = "risk ratio = 0.70", colour = "#041E42") +
  annotate("text", x = 0.5, y = 0.52, hjust = 1, label = "odds ratio", colour = "#B22222") +
  scale_x_continuous(labels = scales::percent) +   # scales::percent() formats 0.1 as "10%"
  labs(x = "Baseline risk", y = "Effect (ratio)")


## -----------------------------------------------------------------------------
#| label: tbl-or-pool
#| tbl-cap: "Three studies with the same risk ratio (0.70) at different baseline risks, each reporting an odds ratio, and the random-effects pooled odds ratio."
toy <- tibble::tibble(p0 = c(0.05, 0.25, 0.50)) |>
  mutate(or = or_from_rr(p0), se = 0.05)                         # each study's OR and an equal SE for its log OR
toy_fit <- rma(yi = log(or), sei = se, data = toy, method = "REML")  # pool the three log ORs
# print(toy_fit)   # full summary; the pooled OR, Q and I^2 are in the table and the text below
bind_rows(
  toy |> transmute(Row = sprintf("Study with baseline risk %.0f%%", 100 * p0), RR = "0.70",
                   `OR (95% CI)` = sprintf("%.2f", or)),
  tibble::tibble(Row = "Pooled (random effects)", RR = "0.70 in every study",
                 `OR (95% CI)` = sprintf("%.2f (%.2f to %.2f)", exp(toy_fit$b), exp(toy_fit$ci.lb), exp(toy_fit$ci.ub)))) |>
  kable(align = "lcc", col.names = c("", "True risk ratio", "Odds ratio (95% CI)"))


## -----------------------------------------------------------------------------
#| label: evalue
# evalue_rr() takes a risk ratio (or a vector of them) and returns the E-value.
# Protective ratios (< 1) are inverted first, because the formula is written for RR > 1.
evalue_rr <- \(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
ev <- evalue_rr(0.78); ev_ci <- evalue_rr(0.85)          # an illustrative pooled HR 0.78 (0.72 to 0.85)
tibble::tibble(Quantity = c("Point estimate", "95% CI limit closest to 1"),
               `Hazard ratio` = c(0.78, 0.85), `E-value` = c(ev, ev_ci)) |>
  kable(digits = 2, caption = "E-values for an observed hazard ratio of 0.78 (95% CI 0.72 to 0.85).")


## -----------------------------------------------------------------------------
#| label: fig-evalue
#| fig-cap: "Combinations of confounder-exposure and confounder-outcome associations strong enough to explain away an observed HR of 0.78 (on and above the curve). Red point, the E-value. Dashed box, an illustrative range (1.5 to 2 in both directions) for healthy-user bias."
#| fig-width: 6
#| fig-height: 5
rr_obs <- 1 / 0.78
# bias_B() takes the two confounder associations and returns the largest bias factor B they can produce
bias_B <- \(rr_EU, rr_UD) rr_EU * rr_UD / (rr_EU + rr_UD - 1)
tibble::tibble(rr_EU = seq(rr_obs + 0.01, 4, 0.005)) |>
  mutate(rr_UD = rr_obs * (rr_EU - 1) / (rr_EU - rr_obs)) |>   # solves bias_B(rr_EU, rr_UD) = rr_obs
  filter(rr_UD <= 4) |>
  ggplot(aes(rr_EU, rr_UD)) +
  geom_ribbon(aes(ymin = rr_UD, ymax = 4), fill = "#B22222", alpha = 0.12) +
  geom_line(colour = "#1565C0", linewidth = 1.2) +
  annotate("rect", xmin = 1.5, xmax = 2, ymin = 1.5, ymax = 2, fill = NA, colour = "grey30", linetype = "dashed") +
  annotate("point", x = ev, y = ev, colour = "#B22222", size = 3) +
  annotate("text", x = ev, y = ev, hjust = -0.15, label = sprintf("E-value = %.2f", ev), colour = "#B22222") +
  annotate("text", x = 3.2, y = 3.4, label = "could explain\nthe association", colour = "#B22222") +
  annotate("text", x = 1.5, y = 1.42, label = sprintf("HR at most %.2f", 0.78 * bias_B(1.5, 1.5)), size = 3, colour = "grey30") +
  coord_cartesian(xlim = c(1, 4), ylim = c(1, 4)) +
  labs(x = "Confounder-exposure association (RR)", y = "Confounder-outcome association (RR)")


## -----------------------------------------------------------------------------
#| label: statin-studies
studies <- tibble::tribble(
  ~study, ~hr,  ~se,  ~robins,
  "A", 0.76, 0.07, "Moderate", "B", 0.94, 0.06, "Serious",  "C", 0.73, 0.08, "Serious",
  "D", 0.84, 0.07, "Critical", "E", 0.97, 0.08, "Moderate", "F", 0.79, 0.06, "Serious",
  "G", 0.69, 0.09, "Critical", "H", 0.87, 0.05, "Moderate", "I", 0.75, 0.07, "Serious",
  "J", 0.90, 0.06, "Serious") |>
  mutate(robins = factor(robins, levels = c("Moderate", "Serious", "Critical")), label = paste("Study", study))
res     <- rma(yi = log(hr), sei = se, data = studies, slab = label, method = "REML")       # all ten
res_mod <- rma(yi = log(hr), sei = se, data = studies, subset = robins == "Moderate", method = "REML")
res_nc  <- rma(yi = log(hr), sei = se, data = studies, subset = robins != "Critical", method = "REML")
# print(res); print(res_nc); print(res_mod)   # model summaries; the pooled HRs are tabulated after the forest plot,
#                                              # and tau^2 and I^2 of res are quoted in the text below


## -----------------------------------------------------------------------------
#| label: fig-statins
#| fig-cap: "Ten simulated observational studies of statins and all-cause mortality, coloured by ROBINS-I rating. Square size is proportional to each study's weight in the all-studies random-effects model, and lines are 95% CIs. Navy diamonds with thick lines are the pooled HRs and their 95% CIs for all studies, for studies not at critical risk and for moderate-risk studies only."
#| fig-width: 8
#| fig-height: 5.5
rob_col <- c(Moderate = "#2E7D32", Serious = "#E07B00", Critical = "#B22222", Pooled = "#041E42")
# pooled_row() takes a fitted rma model and a label, and returns one forest-plot row on the HR scale
pooled_row <- \(fit, label) tibble::tibble(label = label, hr = exp(fit$b[1]), lo = exp(fit$ci.lb),
                                           hi = exp(fit$ci.ub), rob = "Pooled", k = fit$k)
fp_dat <- bind_rows(
  studies |> transmute(label = paste0(label, " (", robins, ")"), hr, lo = exp(log(hr) - 1.96 * se),
                       hi = exp(log(hr) + 1.96 * se), rob = as.character(robins), k = 1,
                       w = weights(res)),                    # weights() (metafor): % weight of each study
  pooled_row(res,     "All studies (k = 10)"),
  pooled_row(res_nc,  "Excluding critical risk (k = 8)"),
  pooled_row(res_mod, "Moderate risk of bias only (k = 3)")) |>
  mutate(type = ifelse(rob == "Pooled", "Pooled", "Study"),
         row  = rev(seq_len(n())) - ifelse(type == "Pooled", 1, 0),   # gap row between studies and pooled rows
         text = sprintf("%.2f [%.2f, %.2f]", hr, lo, hi))
st <- filter(fp_dat, type == "Study"); po <- filter(fp_dat, type == "Pooled")
ggplot(fp_dat, aes(hr, row, colour = rob)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(data = st, aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5) +
  geom_point(data = st, aes(size = w), shape = 15) +
  geom_errorbarh(data = po, aes(xmin = lo, xmax = hi), height = 0, linewidth = 1.3) +
  geom_point(data = po, shape = 18, size = 5) +
  geom_text(aes(x = 1.45, label = text), hjust = 0, size = 3.3, colour = "grey20") +
  annotate("text", x = 1.45, y = max(fp_dat$row) + 1, label = "HR [95% CI]", hjust = 0, size = 3.3, fontface = "bold") +
  scale_size_area(max_size = 5, guide = "none") +
  scale_colour_manual(values = rob_col, breaks = c("Moderate", "Serious", "Critical"), name = "ROBINS-I") +
  scale_y_continuous(breaks = fp_dat$row, labels = fp_dat$label, expand = expansion(add = 0.8)) +
  scale_x_log10(breaks = c(0.5, 0.7, 1, 1.4)) +
  coord_cartesian(xlim = c(0.5, 1.9), clip = "off") +
  labs(x = "Hazard ratio, all-cause mortality (log scale)", y = NULL) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())


## -----------------------------------------------------------------------------
#| label: statin-trend
studies$rob <- as.numeric(studies$robins)                       # 1 Moderate, 2 Serious, 3 Critical
mr <- rma(yi = log(hr), sei = se, mods = ~ rob, data = studies, method = "REML", test = "knha")
# print(mr)   # meta-regression summary; the ratio of HRs per category is in the last row of the table
sub_fits <- lapply(levels(studies$robins), \(r)          # one random-effects model per ROBINS-I category
  rma(yi = log(hr), sei = se, data = studies, subset = robins == r, method = "REML"))
sub_hr <- sapply(sub_fits, \(f) exp(coef(f)))            # pooled HR in each category, quoted below
bind_rows(pooled_row(res, "All studies"), pooled_row(res_nc, "Excluding critical risk"),
          # map2() (purrr): applies pooled_row() to each fit and its label in parallel
          map2(sub_fits, paste(levels(studies$robins), "risk only"), pooled_row) |> bind_rows(),
          tibble::tibble(label = "Ratio of HRs per ROBINS-I category (meta-regression)", hr = exp(mr$b[2]),
                         lo = exp(mr$ci.lb[2]), hi = exp(mr$ci.ub[2]), k = mr$k)) |>
  transmute(Analysis = label, Studies = k, `Estimate (95% CI)` = sprintf("%.2f (%.2f to %.2f)", hr, lo, hi)) |>
  kable(align = "lcc", caption = "Random-effects pooled hazard ratios for the simulated statin studies, by risk of bias, and the meta-regression on the ROBINS-I category. All rows are hazard ratios except the last, which is a ratio of hazard ratios per ROBINS-I category.")


## -----------------------------------------------------------------------------
#| label: tbl-statin-evalue
#| tbl-cap: "E-values for the three pooled estimates of the simulated statin studies. The illustrative healthy-user range of @fig-evalue is 1.5 to 2."
ev_tab <- tibble::tibble(
  Analysis = c("All studies", "Excluding critical risk", "Moderate risk of bias only"),
  fit      = list(res, res_nc, res_mod)) |>
  mutate(Studies  = map_dbl(fit, \(f) f$k),
         hr       = map_dbl(fit, \(f) exp(f$b[1])),          # pooled HR
         hr_ub    = map_dbl(fit, \(f) exp(f$ci.ub)),         # 95% CI limit closest to 1
         ev_point = evalue_rr(hr), ev_ci = evalue_rr(hr_ub))
ev_tab |>
  transmute(Analysis, Studies,
            `Pooled HR (95% CI)` = map_chr(fit, \(f) sprintf("%.2f (%.2f to %.2f)", exp(f$b[1]), exp(f$ci.lb), exp(f$ci.ub))),
            `E-value, point estimate` = sprintf("%.2f", ev_point),
            `E-value, CI limit closest to 1` = sprintf("%.2f", ev_ci)) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: tbl-statin-decision
#| tbl-cap: "The decision sequence of @tbl-obs-pool applied to the ten simulated statin studies."
fmt_hr <- \(f) sprintf("%.2f (95%% CI %.2f to %.2f)", exp(f$b[1]), exp(f$ci.lb), exp(f$ci.ub))  # HR (95% CI) text for a fit
n_by  <- table(studies$robins)                                    # number of studies in each ROBINS-I category
tibble::tibble(
  Question = c("1. Similar enough to combine?", "2. Any results at critical risk?",
               "3. All remaining at low or moderate risk?", "4. E-value large relative to plausible confounders?",
               "5. Agrees with the randomised evidence?"),
  `Answer for the statin studies` = c(
    "Yes, by construction, all-cause mortality in primary prevention",
    sprintf("Yes, %d studies", n_by[["Critical"]]),
    sprintf("No, %d of the remaining %d are at serious risk", n_by[["Serious"]], res_nc$k),
    sprintf("No, E-values %.2f (point) and %.2f (CI limit) after excluding critical risk, within or below the illustrative 1.5 to 2 range",
            ev_tab$ev_point[2], ev_tab$ev_ci[2]),
    sprintf("Partly, HR %s excluding critical risk and %s for moderate risk only, vs trials 0.89 (95%% CI 0.85 to 0.93)",
            fmt_hr(res_nc), fmt_hr(res_mod))),
  `What the table says to do` = c(
    "Continue",
    sprintf("Exclude them, giving HR %s", fmt_hr(res_nc)),
    sprintf("Pool with caution, with a sensitivity analysis of moderate risk only, HR %s", fmt_hr(res_mod)),
    "Say that confounding cannot be excluded",
    "Prefer the trials, and report and explain any discordance")) |>
  kable(align = "lll")


## -----------------------------------------------------------------------------
#| label: fig-cutoffs
#| fig-cap: "A hypothetical J-shaped dose-response curve (navy), and the 'exposed vs unexposed' risk ratio obtained when four studies define exposure with different cut-offs (coloured lines)."
#| fig-width: 8
#| fig-height: 3.8
f_true <- \(d) exp(-0.04 * d + 0.0012 * d^2)              # true RR at dose d (g/day) vs dose 0
thr <- c(10, 20, 30, 40)                                  # each study's cut-off for "exposed"
binary <- sapply(thr, \(t) mean(f_true(seq(t, 50, 5))))   # average true RR among the exposed
ggplot(tibble::tibble(d = seq(0, 50, 0.5)), aes(d, f_true(d))) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_line(colour = "#041E42", linewidth = 1.2) +
  geom_segment(data = tibble::tibble(thr, binary), aes(x = thr, xend = 50, y = binary, yend = binary,
                                                       colour = factor(thr)), linewidth = 1) +
  geom_text(data = tibble::tibble(thr, binary), aes(x = 51, y = binary, colour = factor(thr),
            label = sprintf("exposed if >= %d g/day, RR %.2f", thr, binary)), hjust = 0, size = 3.2) +
  scale_colour_manual(values = c("#B22222", "#E07B00", "#2E7D32", "#1565C0"), guide = "none") +
  scale_x_continuous(limits = c(0, 85), breaks = seq(0, 50, 10)) +
  labs(x = "Dose (g/day)", y = "Risk ratio vs dose 0")


## -----------------------------------------------------------------------------
#| label: tbl-rcs-basis
#| tbl-cap: "The two columns that rcs() creates from dose, with illustrative knots at 5, 20 and 50 g/day."
toy_dose <- c(0, 5, 10, 20, 30, 40, 50, 60, 75)
basis <- rcs(toy_dose, c(5, 20, 50))   # rcs() (rms): restricted cubic spline basis, one column per coefficient
# print(unclass(basis))   # the raw two-column matrix shown in the table
tibble::tibble(`Dose (g/day)` = toy_dose, `Column 1 (dose itself)` = as.numeric(basis[, 1]),
               `Column 2 (non-linear part)` = as.numeric(basis[, 2])) |>
  kable(digits = 2)


## -----------------------------------------------------------------------------
#| label: alcohol-data
data(alcohol_cvd)   # example data shipped with dosresmeta
alcohol_cvd |> filter(id <= 2) |> select(author, type, dose, cases, n, logrr, se) |>
  kable(digits = 2, col.names = c("Study", "Design", "Dose (g/day)", "Cases", "Total (n)", "log RR vs non-drinkers",
                                  "SE of log RR"),
        caption = "The first two analyses in alcohol_cvd, one row per drinking category.")
alcohol_cvd |> distinct(id, author, type) |>   # one row per analysis, to match id numbers to authors
  kable(col.names = c("id", "Study", "Design"), caption = "The six analyses in alcohol_cvd.")


## -----------------------------------------------------------------------------
#| label: tbl-gl-toy
#| tbl-cap: "Crude covariance matrix of the four log odds ratios of the Bianchi study (from its counts), and the corresponding correlations."
a <- c(126, 61, 69, 22, 19)              # cases, reference group first (dose 0, 9.06, 27, 45, 64.8 g/day)
b <- c(414, 261, 228, 44, 34) - a        # controls = total minus cases
shared <- 1 / a[1] + 1 / b[1]            # covariance term contributed by the shared reference group
V_crude <- matrix(shared, 4, 4) + diag(1 / a[-1] + 1 / b[-1])   # variances on the diagonal, shared term everywhere
dimnames(V_crude) <- list(c("9.06", "27", "45", "64.8"), c("9.06", "27", "45", "64.8"))
# print(round(diag(V_crude), 4))   # the variances alone, which is all a naive diagonal matrix would keep
cbind(round(V_crude, 4), round(cov2cor(V_crude), 2)) |>   # cov2cor() (base R): converts a covariance matrix to correlations
  kable(col.names = c(paste("Cov,", rownames(V_crude)), paste("Corr,", rownames(V_crude))))


## -----------------------------------------------------------------------------
#| label: tbl-alcohol-units
#| tbl-cap: "Spline-based RR at 20 g/day vs non-drinkers, with the wine and beer analyses of the same studies treated in three ways."
knots <- quantile(alcohol_cvd$dose, c(0.1, 0.5, 0.9))   # spline knots, also used by later chunks
# rr20() takes a data set in alcohol_cvd format, fits the pooled spline model and returns
# a one-row table with the number of studies and the RR at 20 g/day (vs 0) with its 95% CI.
# It lets us compare the three choices of analysis unit with identical code.
rr20 <- function(d) {
  # dosresmeta(): two-stage dose-response meta-analysis. id, type, cases, n and se let it rebuild the
  # Greenland-Longnecker covariances within each study. rcs() (rms) builds the restricted cubic spline terms.
  m <- dosresmeta(logrr ~ rcs(dose, knots), id = id, type = type, cases = cases, n = n, se = se,
                  data = d, method = "reml")
  # predict() for dosresmeta: xref = 0 makes dose 0 the reference, expo = TRUE returns RRs rather than log RRs
  p <- predict(m, newdata = data.frame(dose = c(0, 20)), xref = 0, expo = TRUE)[2, ]
  tibble::tibble(Studies = length(unique(d$id)), `RR at 20 g/day (95% CI)` = sprintf("%.2f (%.2f to %.2f)", p$pred, p$ci.lb, p$ci.ub))
}
# ids 3 and 5 are the wine analyses and 4 and 6 the beer analyses of Malarcher and Vliegenthart
bind_rows(`All six, as if independent` = rr20(alcohol_cvd),
          `One per study, wine` = rr20(subset(alcohol_cvd, !id %in% c(4, 6))),
          `One per study, beer` = rr20(subset(alcohol_cvd, !id %in% c(3, 5))), .id = "Data used") |>
  kable(align = "lcc")


## -----------------------------------------------------------------------------
#| label: alcohol-fits
# fit_dr() takes a model formula and returns the dosresmeta fit to all six alcohol analyses,
# so that the three shapes are fitted with identical settings
fit_dr <- \(f) dosresmeta(f, id = id, type = type, cases = cases, n = n, se = se, data = alcohol_cvd, method = "reml")
m_lin  <- fit_dr(logrr ~ dose)
m_quad <- fit_dr(logrr ~ dose + I(dose^2))
m_rcs  <- fit_dr(logrr ~ rcs(dose, knots))
grid   <- data.frame(dose = seq(0, 75, 0.5))
# curve_of() takes a fitted dosresmeta model and a label, and returns the pooled RR (vs 0 g/day)
# with its 95% CI at every dose in grid, ready for plotting
curve_of <- function(m, label) {
  p <- predict(m, newdata = grid, xref = 0, expo = TRUE)
  tibble::tibble(dose = grid$dose, est = p$pred, lo = p$ci.lb, hi = p$ci.ub, model = label)
}
# waldtest() (dosresmeta): Wald chi-square test that the coefficients listed in Terms are zero.
# Terms = 2 is the squared term (quadratic) or the second, non-linear spline term.
p_quad <- waldtest(Sigma = vcov(m_quad), b = coef(m_quad), Terms = 2)$chitest["P"]
p_rcs  <- waldtest(Sigma = vcov(m_rcs), b = coef(m_rcs), Terms = 2)$chitest["P"]
# m_lin$Slist[[1]]      # G-L covariance matrix of the first study's (Bianchi's) four adjusted log RRs, compare tbl-gl-toy
# m_lin$bi              # one slope per study (log RR per g/day), from the first stage
# summary(m_lin)        # pooled slope, its 95% CI and the between-study SD tau, from the second stage
# summary(m_rcs)        # pooled spline coefficients and heterogeneity; the curves are plotted below
# c(p_quad, p_rcs)      # P values for non-linearity, quoted after the figure


## -----------------------------------------------------------------------------
#| label: fig-gp-prior
#| fig-cap: "Ten random log RR curves from a Gaussian-process prior with amplitude s = 0.5, for two length-scales. Each curve is anchored at RR = 1 for dose 0. A short length-scale allows curves that bend often, and a long one allows only gentle curves."
#| fig-width: 8
#| fig-height: 3.4
# kfun() takes two dose vectors, an amplitude s and a length-scale l, and returns the
# squared-exponential covariance matrix of the curve values f at those doses
kfun <- \(a, b, s, l) s^2 * exp(-outer(a, b, "-")^2 / (2 * l^2))
# kt() takes the same arguments and returns the covariance of g(d) = f(d) - f(0), the curve anchored
# at RR = 1 for dose 0, using Cov{f(d) - f(0), f(d') - f(0)} = k(d, d') - k(d, 0) - k(0, d') + k(0, 0)
kt   <- \(a, b, s, l) kfun(a, b, s, l) - kfun(a, 0, s, l) %*% t(rep(1, length(b))) -
                      rep(1, length(a)) %*% kfun(0, b, s, l) + s^2   # covariance of f(d) - f(0)
# prior_draws() takes a length-scale l (and s, the doses and the number of curves) and returns
# random curves from the GP prior in long format, one row per curve and dose
prior_draws <- function(l, s = 0.5, dose = seq(0, 75, 1), n_curves = 10) {
  e <- eigen(kt(dose, dose, s, l), symmetric = TRUE)              # square root of the prior covariance
  L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)))
  draws <- L %*% matrix(rnorm(length(dose) * n_curves), ncol = n_curves)   # each column is one random curve
  tibble::tibble(curve = rep(seq_len(n_curves), each = length(dose)), dose = rep(dose, n_curves), g = as.numeric(draws),
                 l = sprintf("Length-scale %d g/day", l))
}
set.seed(19)
prior_curves <- bind_rows(prior_draws(10), prior_draws(40))
# print(head(prior_curves))   # dose, log RR g and curve number, plotted below
ggplot(prior_curves, aes(dose, exp(g), group = curve)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_line(colour = "#041E42", alpha = 0.6) +
  facet_wrap(~ l) + scale_y_log10() +
  labs(x = "Alcohol (g/day)", y = "Prior RR vs dose 0 (log scale)")


## -----------------------------------------------------------------------------
#| label: alcohol-gp
nr <- subset(alcohol_cvd, dose > 0); y <- nr$logrr; dd <- nr$dose   # non-reference rows: log RRs and doses
# Matrix::bdiag() stacks the study-specific covariance matrices into one block-diagonal matrix.
# The G-L matrices depend only on the data, not on the shape of the curve, so the Slist of any fit
# (here the linear one) can be used.
V  <- as.matrix(Matrix::bdiag(m_lin$Slist))                     # within-study (G-L) covariances
slope_cov <- outer(nr$id, nr$id, "==") * outer(dd, dd)          # random slope per study
hyp <- expand.grid(   # expand.grid(): every combination of s, l and tau
  s = seq(0.05, 1.5, length.out = 30), l = seq(5, 80, length.out = 30),
                   tau = c(0, 0.005, 0.01, 0.02, 0.03))         # grid of hyperparameter values
# For each grid point: log marginal likelihood of the log RRs (multivariate normal, constant dropped)
# plus the log prior. Priors are half-normal(0, 0.5) for s, inverse-gamma(3, 50) for l
# (the -2 log(l) term is the Jacobian of 1/l) and half-normal(0, 0.02) for tau.
logpost <- apply(hyp, 1, \(h) {
  S <- kt(dd, dd, h["s"], h["l"]) + V + h["tau"]^2 * slope_cov
  # determinant(S)$modulus is the log determinant of S
  -0.5 * (as.numeric(determinant(S)$modulus) + sum(y * solve(S, y))) +
    dnorm(h["s"], 0, 0.5, log = TRUE) + dgamma(1 / h["l"], 3, 50, log = TRUE) - 2 * log(h["l"]) +
    dnorm(h["tau"], 0, 0.02, log = TRUE)
})
set.seed(2026)
# Each draw: pick a grid point with probability proportional to its posterior weight, then draw one
# curve on the dose grid from the normal posterior of g given the data (mean Ks S^-1 y, covariance C)
gp_draws <- t(sapply(sample(nrow(hyp), 2000, replace = TRUE, prob = exp(logpost - max(logpost))), \(i) {
  h  <- unlist(hyp[i, ]); S <- kt(dd, dd, h["s"], h["l"]) + V + h["tau"]^2 * slope_cov
  Ks <- kt(grid$dose, dd, h["s"], h["l"])
  C  <- kt(grid$dose, grid$dose, h["s"], h["l"]) - Ks %*% solve(S, t(Ks))
  e  <- eigen((C + t(C)) / 2, symmetric = TRUE)                 # square root of C via its eigen-decomposition
  as.numeric(Ks %*% solve(S, y) + e$vectors %*% (sqrt(pmax(e$values, 0)) * rnorm(nrow(grid))))
}))
gp_q <- apply(exp(gp_draws), 2, quantile, c(0.5, 0.025, 0.975))  # posterior median and 95% CrI of the RR
gp_curve <- tibble::tibble(dose = grid$dose, est = gp_q[1, ], lo = gp_q[2, ], hi = gp_q[3, ], model = "Gaussian process")
# cbind(hyp, weight = exp(logpost - max(logpost)) / sum(exp(logpost - max(logpost))))[order(-logpost)[1:5], ]
#                             # the five grid points with the largest posterior weight, showing which s, l and tau the data chose
# head(gp_curve)              # GP median RR and 95% CrI by dose, plotted in fig-alcohol


## -----------------------------------------------------------------------------
#| label: fig-alcohol
#| fig-cap: "Alcohol and cardiovascular disease, four pooled dose-response curves. Lines are pooled RRs vs non-drinkers. Shaded bands are 95% CIs (linear, quadratic, spline) or the 95% credible interval (Gaussian process). Grey points are study-specific RRs."
#| fig-width: 10
#| fig-height: 3.6
#| out-width: "100%"
curves <- bind_rows(curve_of(m_lin, "Linear"), curve_of(m_quad, "Quadratic"),
                    curve_of(m_rcs, "Restricted cubic spline"), gp_curve) |>
  mutate(model = factor(model, levels = c("Linear", "Quadratic", "Restricted cubic spline", "Gaussian process")))
ggplot(curves, aes(dose)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_point(data = mutate(nr, rr = exp(logrr)), aes(dose, rr), colour = "grey60", size = 1.5, inherit.aes = FALSE) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#041E42", alpha = 0.15) +
  geom_line(aes(y = est), colour = "#041E42", linewidth = 1) +
  facet_wrap(~ model, nrow = 1) +
  scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4)) + coord_cartesian(ylim = c(0.25, 4)) +
  labs(x = "Alcohol (g/day)", y = "RR vs non-drinkers (log scale)")


## -----------------------------------------------------------------------------
#| label: alcohol-summary
nadir <- curves |> slice_min(est, n = 1, by = model, with_ties = FALSE)   # lowest point of each curve on the 0-75 g/day grid
at60  <- curves |> filter(dose == 60)
nadir |> select(model, dose, est) |>
  left_join(select(at60, model, est60 = est, lo60 = lo, hi60 = hi), by = "model") |>
  # a straight line has no minimum inside the range, so the linear row shows "not applicable"
  transmute(Model = model,
            `Dose with lowest RR (g/day)` = ifelse(model == "Linear", "not applicable", sprintf("%.1f", dose)),
            `Lowest RR` = ifelse(model == "Linear", "not applicable", sprintf("%.2f", est)),
            `RR at 60 g/day (95% CI, or 95% CrI for the GP)` = sprintf("%.2f (%.2f to %.2f)", est60, lo60, hi60)) |>
  kable(align = "lccc", caption = "Features of the four pooled alcohol curves in the figure. Intervals are 95% CIs, or the 95% credible interval for the Gaussian process.")


## -----------------------------------------------------------------------------
#| label: fig-coffee-slopes
#| fig-cap: "Coffee and all-cause mortality, study-specific linear slopes (RR per additional cup/day). Square size is proportional to each study's random-effects weight, and lines are 95% CIs. The red diamond and thick red line are the pooled slope and its 95% CI, and the dotted red line on the bottom row is its 95% prediction interval."
#| fig-width: 7.5
#| fig-height: 6.5
data(coffee_mort)   # example data shipped with dosresmeta
# cf_fit() takes a formula (and optionally a data subset) and returns the dosresmeta fit to the coffee data
cf_fit <- \(f, d = coffee_mort) dosresmeta(f, id = id, type = type, cases = cases, n = n, se = se, data = d, method = "reml")
cf_lin <- cf_fit(logrr ~ dose)
cf_slopes <- coffee_mort |> distinct(id, author, gender) |> arrange(id) |>
  mutate(bi = unname(cf_lin$bi[, 1]), vi = unlist(cf_lin$Si))      # bi: study slopes; Si holds their variances
cf_re <- rma(yi = bi, vi = vi, data = cf_slopes, method = "REML", slab = paste0(author, " (", gender, ")"))
cf_pr <- predict(cf_re, transf = exp)   # pooled RR per cup/day with 95% CI and 95% prediction interval
# print(cf_re)   # random-effects summary of the slopes; pooled RR and prediction interval quoted below
# exp(coef(cf_lin)); summary(cf_lin)   # dosresmeta's own pooled slope (as RR per cup/day) and its CI, to compare with cf_pr
cf_fp <- bind_rows(
  cf_slopes |> transmute(label = paste0(author, " (", gender, ")"), rr = exp(bi),
                         lo = exp(bi - 1.96 * sqrt(vi)), hi = exp(bi + 1.96 * sqrt(vi)), type = "Study",
                         w = weights(cf_re)),               # weights() (metafor): % weight of each study
  tibble::tibble(label = "Random-effects pooled slope", rr = cf_pr$pred, lo = cf_pr$ci.lb, hi = cf_pr$ci.ub,
                 type = "Pooled"),
  tibble::tibble(label = "95% prediction interval", rr = NA, lo = cf_pr$pi.lb, hi = cf_pr$pi.ub, type = "PI")) |>
  mutate(row = rev(seq_len(n())) - ifelse(type == "Study", 0, 1),     # gap row between studies and pooled rows
         text = ifelse(type == "PI", sprintf("[%.2f, %.2f]", lo, hi), sprintf("%.2f [%.2f, %.2f]", rr, lo, hi)))
cf_st <- filter(cf_fp, type == "Study"); cf_po <- filter(cf_fp, type == "Pooled"); cf_pi <- filter(cf_fp, type == "PI")
ggplot(cf_fp, aes(rr, row)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(data = cf_pi, aes(xmin = lo, xmax = hi), height = 0.4, colour = "#B22222",
                 linewidth = 0.6, linetype = "dotted") +                       # 95% prediction interval, own row
  geom_errorbarh(data = cf_st, aes(xmin = lo, xmax = hi), height = 0, colour = "#041E42", linewidth = 0.4) +
  geom_point(data = cf_st, aes(size = w), shape = 15, colour = "#041E42") +
  geom_errorbarh(data = cf_po, aes(xmin = lo, xmax = hi), height = 0, colour = "#B22222", linewidth = 1.6) +
  geom_point(data = cf_po, shape = 18, size = 4, colour = "#B22222") +
  geom_text(aes(x = 1.32, y = row, label = text), inherit.aes = FALSE, hjust = 0, size = 3, colour = "grey20") +
  annotate("text", x = 1.32, y = max(cf_fp$row) + 1, label = "RR [95% CI]", hjust = 0, size = 3, fontface = "bold") +
  scale_size_area(max_size = 4, guide = "none") +
  scale_y_continuous(breaks = cf_fp$row, labels = cf_fp$label, expand = expansion(add = c(0.8, 1.2))) +
  scale_x_log10(breaks = c(0.6, 0.8, 1, 1.2)) +
  coord_cartesian(xlim = c(0.6, 1.6), clip = "off") +
  labs(x = "RR per additional cup/day (log scale)", y = NULL) +
  theme(axis.text.y = element_text(size = 8), panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())


## -----------------------------------------------------------------------------
#| label: fig-coffee-curves
#| fig-cap: "Coffee and all-cause mortality, linear and restricted cubic spline dose-response curves (knots at the quartiles of dose). Shaded bands are 95% CIs."
#| fig-width: 8
#| fig-height: 3.6
cf_knots <- quantile(coffee_mort$dose, c(0.25, 0.5, 0.75))
cf_rcs   <- cf_fit(logrr ~ rcs(dose, cf_knots))
cf_kl    <- cf_fit(logrr ~ rcs(dose, cf_knots), subset(coffee_mort, id == 3))   # one study alone
# cf_wald() takes a spline fit and returns the Wald test that the non-linear spline term is zero
cf_wald  <- \(m) waldtest(Sigma = vcov(m), b = coef(m), Terms = 2)$chitest
cf_grid  <- data.frame(dose = seq(0, 8, 0.1))
# cf_curve() takes a fit and a label and returns the pooled RR (vs 0 cups/day) with 95% CI on cf_grid
cf_curve <- \(m, label) { p <- predict(m, newdata = cf_grid, xref = 0, expo = TRUE)
  tibble::tibble(dose = cf_grid$dose, est = p$pred, lo = p$ci.lb, hi = p$ci.ub, model = label) }
cfc <- bind_rows(cf_curve(cf_lin, "Linear"), cf_curve(cf_rcs, "Restricted cubic spline"))
ggplot(cfc, aes(dose)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#041E42", alpha = 0.15) +
  geom_line(aes(y = est), colour = "#041E42", linewidth = 1) +
  facet_wrap(~ model) + scale_y_log10(breaks = c(0.6, 0.7, 0.8, 0.9, 1, 1.1)) +
  coord_cartesian(ylim = c(0.6, 1.15)) + labs(x = "Coffee (cups/day)", y = "RR of death vs 0 cups/day (log scale)")
# cf_at() takes a model label and a dose and returns the RR with its 95% CI read off the plotted curve
cf_at <- \(m, d) with(filter(cfc, model == m, abs(dose - d) < 1e-8), sprintf("RR %.2f, 95%% CI %.2f to %.2f", est, lo, hi))
# cf_wald(cf_kl); cf_wald(cf_rcs)   # non-linearity tests for one study and for all 22, quoted below

