# R code for chapter: 05-statistical-inference.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-infer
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
#| label: packages-infer
#| message: false
library(dplyr)       # data manipulation
library(tidyr)       # expand_grid()
library(ggplot2)     # figures
library(patchwork)   # several plots side by side
library(knitr)       # kable() tables


## -----------------------------------------------------------------------------
#| label: tbl-infer-sids
#| tbl-cap: "Expected SIDS deaths in the UK under three probability models, assuming 700,000 births a year and one later child in every affected family."
births <- 700000
tibble(
  Model = c("Independent deaths, every family at the low risk",
            "Dependent deaths, every family at the low risk",
            "Dependent deaths, every family at the average risk"),
  p1 = c(1/8543, 1/8543, 1/1300),        # risk of a first SIDS death
  p2 = c(1/8543, 1/300, 1/300)) |>       # risk of a second death after a first
  mutate(first  = births * p1,           # expected first deaths per year
         second = first * p2,            # expected second deaths per year
         years  = 1 / second) |>         # average years between second deaths
  transmute(Model,
            `First deaths per year` = round(first),
            `Second deaths per year` = signif(second, 2),
            `Years between second deaths` = signif(years, 2)) |>
  kable(align = "lrrr", format.args = list(scientific = FALSE, drop0trailing = TRUE))


## -----------------------------------------------------------------------------
#| label: tbl-infer-interaction
#| tbl-cap: "Test for interaction comparing the 2011 and the 2013 estimates of the association between COX-2 inhibitors and atrial fibrillation."
# inter() compares two independent ratios (RR, OR or HR).
# Takes   rr, lci, uci, vectors of length 2 with the estimates and their 95% limits.
# Returns a one-row table with the ratio of the ratios, its 95% CI, z and the P value.
# Needed  because two separate P values cannot tell us whether two results differ.
inter <- function(rr, lci, uci) {
  se <- (log(uci) - log(lci)) / 3.92          # SE of each log ratio
  delta <- log(rr[1]) - log(rr[2])            # difference between the log ratios
  se_delta <- sqrt(se[1]^2 + se[2]^2)         # variance of a difference = sum of the variances
  ci <- exp(delta + c(-1, 1) * 1.96 * se_delta)
  z <- delta / se_delta
  p <- 2 * pnorm(-abs(z))                     # two-sided, whatever the sign of z
  tibble(ratio = exp(delta), lower = ci[1], upper = ci[2], z = z, p = p)
}

cox2 <- tibble(study = c("2011 study (Denmark)", "2013 study (Taiwan)"),
               rr = c(1.27, 1.20), lci = c(1.20, 0.97), uci = c(1.34, 1.48))
int <- inter(cox2$rr, cox2$lci, cox2$uci)

int |>
  transmute(`Ratio of the two ratios` = sprintf("%.2f", ratio),
            `95% CI` = sprintf("%.2f to %.2f", lower, upper),
            z = sprintf("%.2f", z),
            `*P* value (two-sided)` = sprintf("%.2f", p)) |>
  kable(align = "rrrr")


## -----------------------------------------------------------------------------
#| label: fig-infer-cox2
#| fig-cap: "COX-2 inhibitors and atrial fibrillation in two studies. Points are the estimates, lines the 95% confidence intervals, and the dashed line marks no association."
#| fig-alt: "Forest plot. The 2011 study shows 1.27 with a narrow interval and the 2013 study 1.20 with a wide interval that contains the whole 2011 interval."
#| fig-width: 7
#| fig-height: 2.4
ggplot(cox2, aes(rr, study)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = lci, xmax = uci), orientation = "y", width = 0.15, colour = "#0072B2", linewidth = 0.9) +
  geom_point(size = 3.5, colour = "#0072B2") +
  scale_x_log10(breaks = c(0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5), limits = c(0.9, 1.55)) +
  scale_y_discrete(limits = rev) +
  labs(x = "Rate ratio or odds ratio (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: tbl-infer-stich
#| tbl-cap: "STICH trial (2011). Two-sided *P* value and S value for a range of hypothesized hazard ratios (HR), calculated from the published HR of 0.86 and its 95% CI of 0.72 to 1.04."
# p_curve() gives the P value for any hypothesized ratio, from a published estimate.
# Takes   test, the hypothesized ratio(s), and the published hr with its 95% limits lci, uci.
# Returns the two-sided P value for each test value (normal approximation, log scale).
# Needed  because papers report the P value for one hypothesis only, usually HR = 1.
p_curve <- function(test, hr, lci, uci) {
  se <- (log(uci) - log(lci)) / (2 * 1.96)    # a 95% CI is 2 x 1.96 standard errors wide
  z <- (log(hr) - log(test)) / se
  2 * pnorm(-abs(z))
}
stich_p <- function(test) p_curve(test, hr = 0.86, lci = 0.72, uci = 1.04)
stich_s <- function(test) abs(log2(stich_p(test)))    # S = -log2(p), abs() avoids printing -0

tibble(test = c(0.67, 0.75, 0.86, 0.90, 1, 1.10, 1.15)) |>
  transmute(`Hypothesized HR` = sprintf("%.2f", test),
            Meaning = c("33% decrease with CABG", "25% decrease with CABG", "Point estimate, 14% decrease",
                        "10% decrease with CABG", "Null hypothesis, no effect",
                        "10% increase with CABG", "15% increase with CABG"),
            `*P* value (two-sided)` = sprintf("%.3f", stich_p(test)),
            `S value (bits)` = sprintf("%.1f", stich_s(test))) |>
  kable(align = "rlrr")


## -----------------------------------------------------------------------------
#| label: tbl-infer-cis
#| tbl-cap: "Confidence intervals of different levels for the STICH hazard ratio (2011), recalculated from the published HR of 0.86 and its 95% CI."
se_stich <- (log(1.04) - log(0.72)) / (2 * 1.96)           # standard error of the log HR
cis <- tibble(level = c(0.80, 0.89, 0.90, 0.95, 0.99)) |>
  mutate(p = 1 - level,                                    # height of the interval on the curve
         lower = exp(log(0.86) - qnorm(1 - p / 2) * se_stich),
         upper = exp(log(0.86) + qnorm(1 - p / 2) * se_stich),
         label = sprintf("%.0f%% CI", 100 * level))
cis |>
  transmute(`Confidence level` = sprintf("%.0f%%", 100 * level), `Height on the curve (P)` = sprintf("%.2f", p),
            `Lower limit` = sprintf("%.3f", lower), `Upper limit` = sprintf("%.3f", upper),
            `Includes HR = 1?` = ifelse(upper > 1, "Yes", "No")) |>
  kable(align = "rrrrr")


## -----------------------------------------------------------------------------
#| label: fig-infer-pvalue-function
#| fig-cap: "*P* value function for the STICH trial (2011), HR 0.86, 95% CI 0.72 to 1.04. The segments are the 80%, 89%, 90%, 95% and 99% confidence intervals, each drawn at the height of its *P* value. The dashed line is the null hypothesis."
#| fig-alt: "A tent shaped curve peaking at P = 1 for a hazard ratio of 0.86. The 89% confidence interval ends just below a hazard ratio of 1, while the 90%, 95% and 99% intervals include 1."
#| fig-width: 8
#| fig-height: 4.5
curve <- tibble(hr = seq(0.6, 1.25, by = 0.001), p = stich_p(hr), s = stich_s(hr))

ggplot(curve, aes(hr, p)) +
  geom_line(linewidth = 1, colour = "#041E42") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_segment(data = cis, aes(x = lower, xend = upper, yend = p), colour = "#D55E00", linewidth = 0.8) +
  # the 89% label goes on the right, because the 89% and 90% intervals are very close
  geom_text(data = filter(cis, level != 0.89), aes(x = lower, label = label), hjust = 1.15, vjust = -0.2, size = 3.5, colour = "#D55E00") +
  geom_text(data = filter(cis, level == 0.89), aes(x = upper, label = label), hjust = -0.25, vjust = -0.2, size = 3.5, colour = "#D55E00") +
  annotate("text", x = 1.01, y = 0.9, label = "Null hypothesis", hjust = 0, colour = "grey30") +
  scale_x_log10(breaks = c(0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2)) +
  labs(x = "Hypothesized hazard ratio (log scale)", y = "P value (two-sided)")


## -----------------------------------------------------------------------------
#| label: fig-infer-size
#| fig-cap: "The same hazard ratio of 0.86 in the STICH trial (2011) and in two hypothetical trials with more deaths. Points are the estimates, lines the 95% confidence intervals, and the dashed line marks no effect. Only the amount of information differs."
#| fig-alt: "Three horizontal confidence intervals, all centred on a hazard ratio of 0.86. The STICH interval crosses 1. The intervals for twice and four times as many deaths are narrower and lie below 1."
#| fig-height: 3
sizes <- tibble(trial = c("STICH", "Twice the deaths\n(hypothetical)", "Four times the deaths\n(hypothetical)"),
                times = c(1, 2, 4)) |>
  mutate(se = se_stich / sqrt(times),                  # more deaths, smaller standard error
         lower = exp(log(0.86) - 1.96 * se),
         upper = exp(log(0.86) + 1.96 * se),
         p = 2 * pnorm(-abs(log(0.86)) / se),          # two-sided P value for HR = 1
         label = sprintf("%.2f to %.2f, P = %s", lower, upper, sprintf(ifelse(p < 0.01, "%.3f", "%.2f"), p)),
         trial = factor(trial, levels = rev(trial)))

ggplot(sizes, aes(0.86, trial)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_segment(aes(x = lower, xend = upper, yend = trial), colour = "#0072B2", linewidth = 0.9) +
  geom_point(size = 3.5, colour = "#0072B2") +
  geom_text(aes(x = 1.07, label = label), hjust = 0, size = 3.8) +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1), limits = c(0.7, 1.4)) +
  labs(x = "Hazard ratio (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: fig-infer-svalue-curve
#| fig-cap: "S values (bits of information) against each hypothesized hazard ratio in the STICH trial (2011). The maximum likelihood estimate, HR 0.86, has the least evidence against it (0 bits). The dashed line is the null hypothesis."
#| fig-alt: "A U shaped curve with its minimum of 0 bits at a hazard ratio of 0.86. It reaches 2.8 bits at 0.75, 3.2 bits at 1 and 9 bits at 1.15."
#| fig-width: 8
#| fig-height: 4.5
marks <- tibble(hr = c(0.67, 0.75, 0.86, 0.90, 1, 1.10, 1.15), s = stich_s(hr),
                label = sprintf("HR %.2f\n%.1f bits", hr, s),
                hj = c(1.2, 1.2, 0.5, -0.2, -0.2, -0.2, -0.2),   # label left, centred or right
                vj = c(0.9, 0.9, -0.8, 0.9, 0.9, 0.9, 0.9))

ggplot(curve, aes(hr, s)) +
  geom_line(linewidth = 1, colour = "#041E42") +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_point(data = marks, size = 2.8, colour = "#D55E00") +
  geom_text(data = marks, aes(label = label, hjust = hj, vjust = vj), size = 3.3, lineheight = 0.9, colour = "#D55E00") +
  scale_x_log10(breaks = c(0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2), limits = c(0.62, 1.25)) +
  coord_cartesian(ylim = c(0, 11)) +
  labs(x = "Hypothesized hazard ratio (log scale)", y = "Evidence against the HR (bits)")


## -----------------------------------------------------------------------------
#| label: tbl-infer-exam
#| tbl-cap: "Probability of the observed agreement (13 matches in 16 questions) if the students were guessing independently, for two values of the chance probability of a match."
# exam_test() tests 13 matches and 3 non-matches in 16 questions.
# Takes   chance, the probability of a match if both students guess.
# Returns a one-row table with the expected matches and the two P values.
# Needed  to repeat the same two tests for different chance probabilities.
exam_test <- function(chance) {
  exact <- binom.test(13, n = 16, p = chance, alternative = "greater")   # 13 or more matches
  # R warns that the chi-square approximation is poor in a small sample. We know, so we silence it
  approx <- suppressWarnings(chisq.test(c(13, 3), p = c(chance, 1 - chance)))
  tibble(expected = 16 * chance, exact = exact$p.value, chisq = approx$p.value)
}
small_p <- function(p) ifelse(p < 0.00001, "< 0.00001", sprintf("%.5f", p))   # readable small P values

bind_rows(exam_test(1/3), exam_test(1/4)) |>
  transmute(`Chance of a match` = c("1/3 (3 wrong answers)", "1/4 (naive)"),
            `Expected matches` = sprintf("%.1f", expected),
            `Exact binomial *P* value (one-sided)` = small_p(exact),
            `Chi-square *P* value` = small_p(chisq)) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: fig-infer-exam
#| fig-cap: "Number of identical wrong answers, out of 16, in 10,000 simulated pairs of students who guess independently. The arrow marks the observed number, 13. The bar there is too small to see."
#| fig-alt: "Bar chart centred on 5 matches, with almost no simulated pair above 11. The observed value of 13 lies far to the right."
#| fig-width: 8
#| fig-height: 3.8
set.seed(2021)
# rbinom() draws random binomial counts, here 10,000 counts of matches in 16 questions
sim <- tibble(matches = rbinom(10000, size = 16, prob = 1/3))
n_extreme <- sum(sim$matches >= 13)     # simulated pairs with 13 or more matches

ggplot(sim, aes(matches)) +
  geom_bar(aes(y = after_stat(prop)), fill = "#56B4E9", width = 0.85) +
  annotate("segment", x = 13, xend = 13, y = 0.05, yend = 0.005, colour = "#D55E00", linewidth = 1,
           arrow = arrow(length = unit(0.25, "cm"))) +
  annotate("text", x = 13, y = 0.075, colour = "#D55E00",
           label = sprintf("Observed value, 13\n(%d of 10,000 simulated\npairs had 13 or more)", n_extreme)) +
  scale_x_continuous(breaks = 0:16, limits = c(-0.5, 16.5)) +
  labs(x = "Number of identical wrong answers", y = "Proportion of simulations")


## -----------------------------------------------------------------------------
#| label: fig-infer-venn
#| code-fold: true
#| fig-cap: "Venn diagrams for the addition rule, the multiplication rule (written here as the conditional probability of A given B) and the total probability rule. In the third diagram A is the circle, and the rectangle is divided into B and not B."
#| fig-alt: "Two diagrams of overlapping circles A and B, and one of a circle A lying across a rectangle that is split into B and not B, with the formula for each rule underneath."
#| fig-width: 10
#| fig-height: 3.8
#| out-width: "100%"
# circle() returns the outline of a circle of radius 1, for geom_polygon().
# Takes the x position of its centre, returns a table of x and y coordinates.
circle <- function(x0) {
  tibble(a = seq(0, 2 * pi, length.out = 200), x = x0 + cos(a), y = sin(a))
}
# venn() draws two overlapping circles, with a title and a formula (plotmath text) below.
venn <- function(title, formula) {
  ggplot(mapping = aes(x, y)) +
    geom_polygon(data = circle(-0.6), fill = "#D55E00", alpha = 0.45) +
    geom_polygon(data = circle(0.6), fill = "#56B4E9", alpha = 0.45) +
    annotate("text", x = c(-1, 0, 1), y = 0, label = c("A", "A*intersect(B)", "B"), parse = TRUE, size = 4.5) +
    annotate("text", x = 0, y = -1.5, label = formula, parse = TRUE, size = 3.6) +
    coord_equal(xlim = c(-1.9, 1.9), ylim = c(-1.8, 1.1)) + theme_void() + labs(title = title)
}
v1 <- venn("Addition rule", "P(A*union(B))==P(A)+P(B)-P(A*intersect(B))")
v2 <- venn("Multiplication rule", "P(A*'|'*B)==P(A*intersect(B))/P(B)")
v3 <- ggplot() +
  annotate("rect", xmin = -1.8, xmax = 0, ymin = -1.05, ymax = 1.05, fill = "#D55E00", alpha = 0.45) +
  annotate("rect", xmin = 0, xmax = 1.8, ymin = -1.05, ymax = 1.05, fill = "#56B4E9", alpha = 0.45) +
  geom_path(data = circle(0), aes(x * 0.95, y * 0.95), linewidth = 1) +
  annotate("text", x = c(-1.45, 1.45, 0.12, -0.47, 0.47), y = c(0.75, 0.75, 0.62, -0.1, -0.1),
           label = c("B", "bar(B)", "A", "A*intersect(B)", "A*intersect(bar(B))"), parse = TRUE, size = 4.2) +
  annotate("text", x = 0, y = -1.5, label = "P(A)==P(A*intersect(B))+P(A*intersect(bar(B)))", parse = TRUE, size = 3.6) +
  coord_equal(xlim = c(-1.9, 1.9), ylim = c(-1.8, 1.1)) + theme_void() + labs(title = "Total probability rule")
wrap_plots(v1, v2, v3)        # wrap_plots() (patchwork) places the plots side by side


## -----------------------------------------------------------------------------
#| label: tbl-infer-cells-check
#| tbl-cap: "The four cells and the PPV for 1,000 adequately powered exploratory epidemiology studies, calculated with study_ppv()."
# study_ppv() applies Ioannidis' formulas for the four cells of the 2 x 2 table.
# Takes   R, pre-study odds of a true relationship
#         u, bias (0 to 1)
#         beta, type II error, and alpha, type I error
#         n, the number of relationships studied (cancels out of the PPV)
# Returns a table with the cells A, B, C, D and the PPV = A / (A + B). Accepts vectors.
# Needed  to find the probability that a positive finding is true for any study design.
study_ppv <- function(R, u, beta, alpha = 0.05, n = 1000) {
  tibble(R = R, u = u, beta = beta,
         A = (n * (1 - beta) * R + u * n * beta * R) / (R + 1),
         B = (n * alpha + u * n * (1 - alpha)) / (R + 1),
         C = (1 - u) * n * beta * R / (R + 1),
         D = (1 - u) * n * (1 - alpha) / (R + 1),
         ppv = A / (A + B))
}

study_ppv(R = 0.1, u = c(0, 0.3), beta = 0.2) |>
  transmute(`Bias u` = sprintf("%.1f", u), A = round(A), B = round(B), C = round(C), D = round(D),
            PPV = sprintf("%.2f", ppv)) |>
  kable(align = "rrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-infer-design
#| tbl-cap: "Positive predictive values (PPV) for various research designs and parameters, recalculated from the examples in Table 4 of Ioannidis' 2005 paper (alpha = 0.05)."
designs <- tribble(          # tribble() (tibble package) enters a small table row by row
  ~power, ~odds,     ~R,     ~u,  ~example,
  0.80,   "1:1",     1,      0.10, "Adequately powered RCT with little bias and 1:1 pre-study odds",
  0.95,   "2:1",     2,      0.30, "Confirmatory meta-analysis of good-quality RCTs",
  0.80,   "1:3",     1/3,    0.40, "Meta-analysis of small inconclusive studies",
  0.20,   "1:5",     1/5,    0.20, "Underpowered, but well-performed phase I/II RCT",
  0.20,   "1:5",     1/5,    0.80, "Underpowered, poorly performed phase I/II RCT",
  0.80,   "1:10",    1/10,   0.30, "Adequately powered exploratory epidemiological study",
  0.20,   "1:10",    1/10,   0.30, "Underpowered exploratory epidemiological study",
  0.20,   "1:1,000", 1/1000, 0.80, "Discovery-oriented exploratory research with massive testing",
  0.20,   "1:1,000", 1/1000, 0.20, "As in previous example, but with more limited bias (more standardized)"
)
designs |>
  mutate(ppv = study_ppv(R, u, beta = 1 - power)$ppv) |>
  transmute(Power = sprintf("%.2f", power), `Pre-study odds R` = odds, `Bias u` = sprintf("%.2f", u),
            `Practical example` = example,
            PPV = ifelse(ppv < 0.01, sprintf("%.4f", ppv), sprintf("%.2f", ppv))) |>
  kable(align = "rrrlr")


## -----------------------------------------------------------------------------
#| label: fig-infer-ppv-u30
#| fig-cap: "Probability that a positive research finding is true as a function of the pre-study odds, for a bias of 0.3 (alpha = 0.05, power = 80%). The points are the exploratory epidemiology study with pre-study odds of 0.1, and pre-study odds of 1."
#| fig-alt: "Curve rising from 0 at pre-study odds of 0 to about 0.72 at odds of 1, with a point at odds 0.1 and a probability of 0.20."
#| fig-width: 7
#| fig-height: 4
ex <- study_ppv(R = c(0.1, 1), u = 0.3, beta = 0.2)      # the two points that are marked
ggplot(study_ppv(R = seq(0, 1, by = 0.01), u = 0.3, beta = 0.2), aes(R, ppv)) +
  geom_line(linewidth = 1, colour = "#041E42") +
  geom_segment(data = ex, aes(xend = R, yend = 0), linetype = "dashed", colour = "#D55E00") +
  geom_point(data = ex, size = 3, colour = "#D55E00") +
  geom_text(data = ex, aes(label = sprintf("PPV = %.2f", ppv)), hjust = c(-0.2, 0.9), vjust = c(0.5, -1), colour = "#D55E00") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Pre-study odds (R)", y = "Post-study probability (PPV)")


## -----------------------------------------------------------------------------
#| label: fig-infer-ppv-bias
#| fig-cap: "Probability that a positive research finding is true as a function of the pre-study odds, for four levels of bias (alpha = 0.05, power = 80%). The numbers are the PPV at pre-study odds of 1."
#| fig-alt: "Four rising curves. At pre-study odds of 1 the probability is about 0.89 with a bias of 0.05, 0.78 with 0.20, 0.63 with 0.50 and 0.54 with 0.80."
#| fig-width: 7.5
#| fig-height: 4.3
grid_bias <- expand_grid(R = seq(0, 1, by = 0.01), u = c(0.05, 0.20, 0.50, 0.80))
ppv_bias <- study_ppv(grid_bias$R, grid_bias$u, beta = 0.2)

ggplot(ppv_bias, aes(R, ppv, colour = factor(u))) +
  geom_line(linewidth = 1) +
  # the PPV at pre-study odds of 1, written at the end of each curve
  geom_text(data = filter(ppv_bias, R == 1), aes(label = sprintf("%.2f", ppv)), hjust = -0.2, show.legend = FALSE) +
  scale_colour_manual(values = c("#009E73", "#0072B2", "#E69F00", "#D55E00")) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.25), limits = c(0, 1.07)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Pre-study odds (R)", y = "Post-study probability (PPV)", colour = "Bias (u)")


## -----------------------------------------------------------------------------
#| label: fig-infer-bayes
#| code-fold: true
#| fig-cap: "Bayes theorem. The data enter through the likelihood p(x|θ), on the left, and past knowledge through the prior p(θ), on the right. The denominator p(x) is the total probability of the data over all values of θ, a constant that makes the posterior probabilities sum to 1. The posterior is therefore proportional to the likelihood times the prior, p(θ|x) ∝ p(x|θ) × p(θ). For two competing hypotheses the theorem can be written as posterior odds = Bayes factor × prior odds."
#| fig-alt: "Diagram. A box for the observed data and a box for prior knowledge both point to Bayes theorem, which points to the posterior, the updated knowledge."
#| fig-width: 8
#| fig-height: 4.6
boxes <- tibble(
  x = c(-2, 2, 0, 0), y = c(3, 3, 1.6, 0.2),
  label = c("Data (observed)", "Prior knowledge", "Bayes theorem", "Posterior\n(updated knowledge)"),
  fill = c("#56B4E9", "#F0E442", "grey80", "#E69F00"))
arrows <- tibble(x = c(-2, 2, 0), y = c(2.68, 2.68, 1.28), xend = c(-0.4, 0.4, 0), yend = c(1.92, 1.92, 0.55))

ggplot(boxes, aes(x, y)) +
  geom_segment(data = arrows, aes(xend = xend, yend = yend), arrow = arrow(length = unit(0.25, "cm"))) +
  geom_tile(aes(fill = fill), width = 1.8, height = 0.62, colour = "grey30") +
  geom_text(aes(label = label), size = 4) +
  scale_fill_identity() +                    # use the colours exactly as given
  annotate("text", x = c(-2, 2), y = 3.5, label = c("p(x*'|'*theta)", "p(theta)"), parse = TRUE, size = 4.5) +
  annotate("text", x = 2.4, y = 0.2, parse = TRUE, size = 4.5,
           label = "p(theta*'|'*x)==frac(p(x*'|'*theta)%*%p(theta), p(x))") +
  coord_cartesian(xlim = c(-3.1, 3.7), ylim = c(-0.3, 3.7)) +
  theme_void()


## -----------------------------------------------------------------------------
#| label: tbl-infer-posterior
#| tbl-cap: "Combining an illustrative sceptical prior with the STICH trial (2011). The log HR of the posterior is the average of the two others, weighted by their precisions. The intervals are 95% intervals."
prior_mean <- log(1)
prior_sd   <- log(1.5) / 1.96               # 95% of the prior lies between 1/1.5 and 1.5
data_mean  <- log(0.86)
data_se    <- se_stich                      # calculated earlier from the published 95% CI
w_prior <- 1 / prior_sd^2                   # precision = 1 / variance
w_data  <- 1 / data_se^2
post_mean <- (w_prior * prior_mean + w_data * data_mean) / (w_prior + w_data)
post_sd   <- sqrt(1 / (w_prior + w_data))   # the precisions add up
pr_benefit <- pnorm(0, post_mean, post_sd)  # area below log HR = 0, that is HR < 1

tibble(Source = c("Prior (illustrative)", "Data (STICH)", "Posterior"),
       m = c(prior_mean, data_mean, post_mean), sd = c(prior_sd, data_se, post_sd),
       w = c(w_prior, w_data, NA) / (w_prior + w_data)) |>
  transmute(Source, `Log HR` = sprintf("%.3f", m), SD = sprintf("%.3f", sd),
            Weight = ifelse(is.na(w), "", sprintf("%.0f%%", 100 * w)),
            `HR (95% interval)` = sprintf("%.2f (%.2f to %.2f)", exp(m), exp(m - 1.96 * sd), exp(m + 1.96 * sd)),
            `Pr(HR < 1)` = c("", "", sprintf("%.0f%%", 100 * pr_benefit))) |>
  kable(align = "lrrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-infer-bf-simple
#| tbl-cap: "Updating a prior probability of 50% for the null hypothesis after observing *P* = 0.05."
# min_bf() gives the minimum Bayes factor (null hypothesis in the numerator).
# Takes z, the number of standard errors from the null. Returns exp(-z^2 / 2).
# Needed to express a P value as the strongest possible evidence against the null.
min_bf <- function(z) exp(-z^2 / 2)

# post_prob() updates the probability of the null hypothesis.
# Takes the prior probability and a Bayes factor. Returns the posterior probability.
# Needed because Bayes factors multiply odds, not probabilities.
post_prob <- function(prior, bf) {
  post_odds <- bf * prior / (1 - prior)      # Bayes factor x prior odds
  post_odds / (1 + post_odds)                # from odds back to a probability
}

bf_05 <- min_bf(1.96)
tibble(`*P* value` = "0.05", z = 1.96,
       `Minimum Bayes factor` = sprintf("%.2f (1/%.1f)", bf_05, 1 / bf_05),
       `Prior probability of the null` = "50%",
       `Posterior probability of the null` = sprintf("%.0f%%", 100 * post_prob(0.5, bf_05))) |>
  kable(align = "rrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-infer-conv
#| tbl-cap: "*P* values, minimum Bayes factors and the probability of the null hypothesis, recalculated after Goodman (1999). Posterior probabilities are the lowest possible values. The labels in the last column are Goodman's."
tibble(p = c(0.10, 0.05, 0.03, 0.01, 0.001),
       strength = c("Weak", "Moderate", "Moderate", "Moderate to strong", "Strong to very strong")) |>
  mutate(z = qnorm(1 - p / 2),                       # z for a two-sided P value
         bf = min_bf(z),
         # largest prior for which the posterior could be 5%. Divide the posterior odds by the Bayes factor
         odds5 = (0.05 / 0.95) / bf, prior5 = odds5 / (1 + odds5)) |>
  transmute(`*P* value` = format(p, drop0trailing = TRUE), z = sprintf("%.2f", z),
            `Minimum Bayes factor` = sprintf("%s (1/%.*f)", format(signif(bf, 2), drop0trailing = TRUE, scientific = FALSE, trim = TRUE),
                                             ifelse(bf > 0.1, 1, 0), 1 / bf),
            `Posterior if prior is 75%` = sprintf("%.1f%%", 100 * post_prob(0.75, bf)),
            `Posterior if prior is 50%` = sprintf("%.1f%%", 100 * post_prob(0.50, bf)),
            `Largest prior for which 5% is possible` = sprintf("%.0f%%", 100 * prior5),
            `Strength of evidence` = strength) |>
  kable(align = "rrrrrrl")


## -----------------------------------------------------------------------------
#| label: fig-infer-post-prob
#| fig-cap: "Posterior probability that the null hypothesis is true as a function of the prior probability, for five Bayes factors from weak (0.2) to strong (0.01). A Bayes factor of 0.15 is the minimum for *P* = 0.05. The dashed line is a posterior probability of 0.05."
#| fig-alt: "Five curves rising from 0. Four end above 0.8 and the curve for 0.01 ends at 0.50. The smaller the Bayes factor, the longer the curve stays near 0. The curve for 0.15 crosses the 0.05 line at a prior of about 0.26."
#| fig-width: 8
#| fig-height: 4.8
grid_bf <- expand_grid(prior = seq(0, 0.99, by = 0.005), bf = c(0.2, 0.15, 0.1, 0.05, 0.01)) |>
  mutate(posterior = post_prob(prior, bf))

ggplot(grid_bf, aes(prior, posterior, colour = factor(bf))) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey30") +
  scale_y_continuous(breaks = c(0, 0.05, 0.25, 0.5, 0.75, 1), limits = c(0, 1)) +
  scale_colour_manual(values = c("#000000", "#0072B2", "#009E73", "#E69F00", "#D55E00")) +
  guides(colour = guide_legend(reverse = TRUE)) +     # legend in the same order as the curves
  labs(x = "Prior probability that the null hypothesis is true",
       y = "Posterior probability that\nthe null hypothesis is true", colour = "Bayes factor")


## -----------------------------------------------------------------------------
#| label: tbl-infer-d2b
#| tbl-cap: "In-hospital mortality in the first and last years of the door-to-balloon study, unadjusted."
d2b <- tibble(year = c("2005 to 2006", "2008 to 2009"),
              dead = c(938, 1268), n = c(19664, 27245)) |>
  mutate(mortality = dead / n)
d2b_test <- prop.test(d2b$dead, d2b$n)               # compares two proportions
p_d2b <- d2b_test$p.value
z_d2b <- qnorm(1 - p_d2b / 2)                        # z value for this two-sided P value
bf_d2b <- min_bf(z_d2b)

d2b |>
  transmute(Period = year, Deaths = dead, Patients = n,
            Mortality = sprintf("%.2f%%", 100 * mortality),
            `Difference per 1000 (95% CI)` =
              c(sprintf("%.1f (%.1f to %.1f)", 1000 * (mortality[1] - mortality[2]),
                        1000 * d2b_test$conf.int[1], 1000 * d2b_test$conf.int[2]), ""),
            `*P* value` = c(sprintf("%.2f", p_d2b), "")) |>
  kable(align = "lrrrrr", format.args = list(big.mark = ","))


## -----------------------------------------------------------------------------
#| label: tbl-infer-d2b-bf
#| tbl-cap: "Minimum Bayes factor for no change in mortality versus the best supported alternative, for our *P* value and for the two published *P* values."
tibble(Source = c("Our two-period comparison", "Published, risk-adjusted", "Published, unadjusted trend"),
       p = c(p_d2b, 0.34, 0.43)) |>
  mutate(z = qnorm(1 - p / 2), bf = min_bf(z)) |>
  transmute(Source, `*P* value` = sprintf("%.2f", p), z = sprintf("%.2f", z),
            `Minimum Bayes factor` = sprintf("%.2f", bf),
            `Support for the alternative over the null` = sprintf("at most %.1f times", 1 / bf)) |>
  kable(align = "lrrrr")

