# R code for chapter: 11-p-values.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch11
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
#| label: fig-pval-tails
#| fig-cap: "The standard normal distribution of z under the null hypothesis. The shaded tails beyond ±1.96 hold 5% of the probability."
#| fig-width: 7
#| fig-height: 3
# tibble::tibble() (tibble package) builds a data frame; dnorm() is the standard normal density
tibble::tibble(z = seq(-4, 4, by = 0.01), d = dnorm(z)) |>
  ggplot(aes(z, d)) +
  # data = a function, so each layer draws only the rows of the main data that it keeps.
  # \(x) is R's short form of function(x), so \(x) filter(x, z <= -1.96) keeps the lower tail
  geom_area(data = \(x) filter(x, z <= -1.96), fill = "#56B4E9") +   # lower tail
  geom_area(data = \(x) filter(x, z >= 1.96), fill = "#56B4E9") +    # upper tail
  geom_line(linewidth = 1, colour = "#041E42") +
  geom_vline(xintercept = c(-1.96, 1.96), linetype = "dashed", colour = "grey40") +
  annotate("text", x = c(-2.9, 2.9), y = 0.08, label = "2.5%", colour = "#0072B2") +
  labs(x = "z = estimate / SE", y = "Density under the null")


## -----------------------------------------------------------------------------
#| label: fig-quiz-answers
#| fig-cap: "Answers to the question above from 17 clinicians and 15 epidemiology graduate students. The correct answer is 4 (0.0002 to 0.5)."
#| fig-width: 8
#| fig-height: 3.8
answers <- c("1. 0.02 to 0.05", "2. 0.002 to 0.05", "3. 0.0002 to 0.05", "4. 0.0002 to 0.5")
quiz <- tibble::tibble(
  Answer = factor(rep(answers, 2), levels = answers),
  Group  = rep(c("Clinicians (n = 17)", "Epidemiology graduate students (n = 15)"), each = 4),
  Count  = c(8, 5, 0, 4,      # clinicians
             7, 5, 0, 3))     # graduate students
# print(quiz)     # the counts plotted below
ggplot(quiz, aes(Answer, Count, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = Count), position = position_dodge(width = 0.8), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = c("#041E42", "#56B4E9")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Range of the ten P values", y = "Number of responses", fill = NULL) +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: ten-pvalues
set.seed(123)
z_ten <- rnorm(10, mean = 2, sd = 1)                  # ten replications of the same study
p_ten <- 2 * (1 - pnorm(abs(z_ten)))                 # two-sided P value for each
tibble::tibble(Replication = 1:10, z = round(z_ten, 2), `P value` = sprintf("%.4f", p_ten)) |>
  kable(align = "rrr",
        caption = "Ten replications of a study whose true z is 2. Observed z statistic and two-sided P value.")


## -----------------------------------------------------------------------------
#| label: ten-pvalues-repeat
set.seed(321)
# replicate() (base R) repeats an expression and collects the results. Each run draws ten
# z values from N(2, 1), converts them to P values, and keeps the smallest and the largest,
# so ranges is a 2 x 5000 matrix (row 1 smallest P, row 2 largest P).
ranges <- replicate(5000, range(2 * pnorm(-abs(rnorm(10, mean = 2, sd = 1)))))
p_min <- ranges[1, ]
p_max <- ranges[2, ]
tibble::tibble(
  `Summary over 5000 sets of ten` = c("Median", "2.5th percentile", "97.5th percentile"),
  # format(scientific = FALSE) prints 0.0005 rather than 5e-04
  `Smallest P in the set` = format(signif(quantile(p_min, c(0.5, 0.025, 0.975)), 2), scientific = FALSE, drop0trailing = TRUE),
  `Largest P in the set`  = sprintf("%.2f", quantile(p_max, c(0.5, 0.025, 0.975)))) |>
  kable(align = "lrr",
        caption = "Smallest and largest of ten P values, in 5000 repetitions of the ten-replication experiment (true z = 2).")


## -----------------------------------------------------------------------------
#| label: fig-quiz-answer
#| fig-cap: "Why the ten P values vary so much. Left, the distribution of z for a study whose true z is 2, N(2, 1), with the ten replications from the table as points below the axis, one row each, ordered by z. Right, the same ten values judged against the null distribution N(0, 1) (blue). Replications beyond the dashed line at z = 1.96 have P < 0.05 (shaded dark), and those below it have P > 0.05 (shaded light), although the true effect is the same in all of them."
#| fig-width: 10
#| fig-height: 4
#| out-width: "100%"
p_sig    <- 1 - pnorm(1.96, mean = 2, sd = 1)          # Pr(z > 1.96) when the true z is 2, about 0.52
p_nonsig <- pnorm(1.96, mean = 2, sd = 1)              # Pr(z < 1.96), about 0.48
# p_sig; p_nonsig   # the two probabilities quoted below
# the ten points are drawn below the axis, one row per replication ordered by z,
# so that values close together do not hide each other
pts_ten <- tibble::tibble(z = z_ten, significant = z_ten > 1.96, y = -0.03 * rank(z_ten))
curve_grid <- tibble::tibble(z = seq(-3.5, 5.5, 0.01),
                             alt  = dnorm(z, mean = 2, sd = 1),   # true effect, N(2, 1)
                             null = dnorm(z, mean = 0, sd = 1))   # null hypothesis, N(0, 1)

q_left <- ggplot(curve_grid, aes(z, alt)) +
  geom_line(colour = "#B22222", linewidth = 1) +
  geom_point(data = pts_ten, aes(z, y), colour = "#B22222", size = 2.5) +
  geom_hline(yintercept = 0, colour = "grey60") +
  scale_y_continuous(breaks = c(0, 0.2, 0.4)) +   # no density labels below 0, where the points sit
  coord_cartesian(ylim = c(-0.33, 0.5)) +
  labs(title = "Ten replications drawn from N(2, 1)",
       x = "z = estimate / SE", y = "Density")

q_right <- ggplot(curve_grid, aes(z)) +
  geom_area(data = \(d) filter(d, z >= 1.96), aes(y = alt), fill = "#B22222", alpha = 0.45) +
  geom_area(data = \(d) filter(d, z <= 1.96), aes(y = alt), fill = "#B22222", alpha = 0.12) +
  geom_line(aes(y = alt), colour = "#B22222", linewidth = 1) +
  geom_line(aes(y = null), colour = "#0072B2", linewidth = 1) +
  geom_vline(xintercept = 1.96, linetype = "dashed") +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(data = pts_ten, aes(z, y, shape = significant), colour = "#041E42", size = 2.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                     labels = c(`TRUE` = "P < 0.05", `FALSE` = "P > 0.05"), name = NULL) +
  annotate("text", x = 3.0, y = 0.46, hjust = 0, colour = "#B22222", size = 3.2,
           label = sprintf("P < 0.05\n%.0f%% of replications", 100 * p_sig)) +
  annotate("text", x = 0.9, y = 0.46, hjust = 1, colour = "#B22222", size = 3.2,
           label = sprintf("P > 0.05\n%.0f%% of replications", 100 * p_nonsig)) +
  annotate("text", x = -2.2, y = 0.3, colour = "#0072B2", size = 3.5, label = "Null, N(0, 1)") +
  scale_y_continuous(breaks = c(0, 0.2, 0.4)) +
  coord_cartesian(ylim = c(-0.33, 0.5)) +
  labs(title = "The ten values judged against the null",
       x = "z = estimate / SE", y = "Density") +
  theme(legend.position = "bottom")

patchwork::wrap_plots(q_left, q_right)


## -----------------------------------------------------------------------------
#| label: fig-pval-noise
#| fig-cap: "Left, the two-sided P value as a function of z. Right, P values from 2000 replications of a study whose true z is 2 (power about 50%), on a log scale. Dark bars are replications with P < 0.05."
#| fig-width: 10
#| fig-height: 3.8
#| out-width: "100%"
marks <- tibble::tibble(z = 0:3, p = 2 * pnorm(-z))   # P at z = 0, 1, 2, 3
p_left <- tibble::tibble(z = seq(0, 4, 0.01), p = 2 * pnorm(-z)) |>
  ggplot(aes(z, p)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "#B22222") +
  geom_line(linewidth = 1.2, colour = "#041E42") +
  geom_point(data = marks, colour = "#B22222", size = 2.5) +
  geom_text(data = marks, aes(label = sprintf("%.3f", p)), nudge_x = 0.28, nudge_y = 0.04, size = 3.5) +
  labs(x = "z = estimate / SE", y = "Two-sided P value")
set.seed(2024)
z_rep <- rnorm(2000, 2, 1)                             # 2000 replications of the same study
p_right <- tibble::tibble(p = 2 * pnorm(-abs(z_rep))) |>
  ggplot(aes(p, fill = p < 0.05)) +
  geom_histogram(bins = 40, boundary = 0.05) +
  geom_vline(xintercept = 0.05, linetype = "dashed", colour = "#B22222") +
  scale_x_log10(breaks = c(1e-4, 1e-3, 0.01, 0.05, 0.2, 1),
                labels = c("0.0001", "0.001", "0.01", "0.05", "0.2", "1")) +
  scale_fill_manual(values = c(`TRUE` = "#041E42", `FALSE` = "grey65"), guide = "none") +
  labs(x = "P value (log scale)", y = "Replications")
# wrap_plots() (patchwork package) places separate ggplots side by side
patchwork::wrap_plots(p_left, p_right)
# quantile(2 * pnorm(-abs(z_rep)), c(0.025, 0.975))   # middle 95% of the P values, quoted below


## -----------------------------------------------------------------------------
#| label: fig-pval-uniform
#| fig-cap: "P values from 10 000 two-sample t tests, all with the null hypothesis true. The dashed line at 500 per bin is what a uniform distribution would give."
#| fig-width: 6
#| fig-height: 3.2
set.seed(1234)
p_t <- replicate(10000, t.test(rnorm(100), rnorm(100))$p.value)   # 10 000 P values, null true
# mean(p_t < 0.05)   # proportion below 0.05, quoted below
tibble::tibble(p = p_t) |>
  ggplot(aes(p)) +
  geom_histogram(breaks = seq(0, 1, 0.05), fill = "#041E42", colour = "white") +
  geom_hline(yintercept = 500, linetype = "dashed", colour = "#B22222") +
  labs(x = "P value", y = "Number of simulated tests")


## -----------------------------------------------------------------------------
#| label: pval-discrete
k_all  <- 0:100                                                   # every possible number of events
p_k    <- sapply(k_all, \(k) binom.test(k, 100, p = 0.2)$p.value)  # exact P value for each count
pr_k   <- dbinom(k_all, 100, 0.2)                                 # probability of each count under the null
reject <- p_k < 0.05                                              # counts declared significant at 0.05
tibble::tibble(
  Quantity = c("Counts with P < 0.05",
               "Pr(P < 0.05) when the null is true",
               "Nominal α"),
  Value = c(paste(c(paste(range(k_all[reject & k_all < 20]), collapse = " to "),
                    paste(range(k_all[reject & k_all > 20]), collapse = " to ")), collapse = " and "),
            sprintf("%.3f", sum(pr_k[reject])),
            "0.050")) |>
  kable(align = "lr",
        caption = "Exact binomial test of an event probability of 0.2 in 100 patients, with the null hypothesis true.")


## -----------------------------------------------------------------------------
#| label: stich-by-hand
se_stich <- (log(1.04) - log(0.72)) / (2 * 1.96)        # SE of log HR from the 95% CI
z_075    <- (log(0.86) - log(0.75)) / se_stich          # distance of the estimate from HR = 0.75, in SEs
p_075    <- 2 * (1 - pnorm(abs(z_075)))                 # two-sided P value for HR = 0.75
tibble::tibble(Step = c("SE of log HR = (log 1.04 - log 0.72) / 3.92",
                        "z = (log 0.86 - log 0.75) / SE",
                        "P = 2 x (1 - pnorm(abs(z)))",
                        "S = -log2(P), in bits"),
               Value = c(sprintf("%.3f", se_stich), sprintf("%.2f", z_075),
                         sprintf("%.3f", p_075), sprintf("%.1f", -log2(p_075)))) |>
  kable(align = "lr", caption = "STICH, P value and S value for the hypothesis HR = 0.75, computed step by step.")


## -----------------------------------------------------------------------------
#| label: stich-svalues
# s_curve() takes a published ratio estimate (hr) with its 95% CI (lo, hi) and a vector of
# hypothesised ratios (hr_test). It returns a tibble with the two-sided P value and the
# S value (bits) for each hypothesis. It is needed because published reports give only the
# estimate and CI, and this rebuilds the whole compatibility curve from them.
s_curve <- function(hr, lo, hi, hr_test) {
  se <- (log(hi) - log(lo)) / (2 * 1.96)               # SE of log HR from the 95% CI
  p  <- 2 * pnorm(-abs(log(hr_test) - log(hr)) / se)   # two-sided P for each hypothesis
  tibble::tibble(hr_test, p, s = -log2(p))
}
stich <- s_curve(0.86, 0.72, 1.04, exp(seq(log(0.6), log(1.25), length.out = 400)))
s_at  <- s_curve(0.86, 0.72, 1.04, c(0.75, 1))
s_at |>
  # transmute() (dplyr) keeps only the new columns it creates
  transmute(`Hypothesised HR` = sprintf("%.2f", hr_test),
            `P value` = sprintf("%.3f", p),
            `S value (bits)` = sprintf("%.1f", s)) |>
  kable(align = "rrr",
        caption = "STICH (HR 0.86, 95% CI 0.72 to 1.04). P value and S value for two hypothesised hazard ratios.")


## -----------------------------------------------------------------------------
#| label: fig-stich
#| fig-cap: "Compatibility curves for STICH (HR 0.86, 95% CI 0.72 to 1.04). Left, the P value for each hypothesised hazard ratio. The range where the curve lies above P = 0.05 (dashed line) is, apart from rounding, the 95% confidence interval, whose published limits 0.72 and 1.04 are the dotted blue lines. Right, the same as S values (bits of information against each hazard ratio)."
#| fig-width: 10
#| fig-height: 3.8
#| out-width: "100%"
pts <- s_at |> mutate(lab = sprintf("HR %.2f\nP = %.2f, S = %.1f", hr_test, p, s))
p_curve <- ggplot(stich, aes(hr_test, p)) +
  geom_line(linewidth = 1.1, colour = "#041E42") +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = c(0.72, 1.04), linetype = "dotted", colour = "#0072B2") +   # published 95% CI limits
  geom_point(data = pts, colour = "#B22222", size = 2.5) +
  scale_x_log10(breaks = c(0.6, 0.75, 0.86, 1, 1.2)) +
  labs(x = "Hypothesised hazard ratio", y = "P value")
s_plot <- ggplot(stich, aes(hr_test, s)) +
  geom_line(linewidth = 1.1, colour = "#041E42") +
  geom_point(data = pts, colour = "#B22222", size = 2.5) +
  geom_label(data = pts, aes(y = 6.6, label = lab), size = 3.1, lineheight = 0.9, label.size = 0) +
  geom_segment(data = pts, aes(xend = hr_test, y = 5.9, yend = s + 0.3), colour = "grey50") +
  scale_x_log10(breaks = c(0.6, 0.75, 0.86, 1, 1.2)) +
  coord_cartesian(ylim = c(0, 8)) +
  labs(x = "Hypothesised hazard ratio", y = "S value (bits)")
patchwork::wrap_plots(p_curve, s_plot)


## -----------------------------------------------------------------------------
#| label: runs-sim
set.seed(629)
n <- 200
coin   <- rbinom(n, 1, 0.5)                                    # independent fair tosses
switch <- numeric(n)                                          # 70% switching sequence
switch[1] <- rbinom(1, 1, 0.5)                                # first value, a fair toss
for (i in 2:n) {                                              # each later value switches with probability 0.7
  switch[i] <- if (runif(1) < 0.7) 1 - switch[i - 1] else switch[i - 1]
}
runs <- tibble::tibble(Sequence = c("Fair coin", "70% switching"),
                       switches = c(sum(diff(coin) != 0), sum(diff(switch) != 0)),
                       longest_run = c(max(rle(coin)$lengths), max(rle(switch)$lengths)))
# print(runs)     # number of switches and longest run in each sequence


## -----------------------------------------------------------------------------
#| label: fig-runs
#| fig-cap: "Two binary sequences of 200 draws, read left to right in rows of 50. Which is random?"
#| fig-width: 9
#| fig-height: 3.2
tibble::tibble(value = c(coin, switch),
               seq = rep(c("A", "B"), each = n), i = rep(seq_len(n) - 1, 2)) |>
  mutate(row = i %/% 50, col = i %% 50) |>                     # position in a 4 x 50 grid
  ggplot(aes(col, row, fill = factor(value))) +
  geom_tile(colour = "white") +
  scale_y_reverse() +
  scale_fill_manual(values = c("grey85", "#041E42"), guide = "none") +
  facet_wrap(~ seq, ncol = 1, labeller = as_labeller(c(A = "Sequence A", B = "Sequence B"))) +
  theme_void() + theme(strip.text = element_text(face = "bold"))


## -----------------------------------------------------------------------------
#| label: tbl-simpson-data
#| tbl-cap: "Recovery with and without a drug, overall and by subgroup. Number recovered / number in the group (percentage recovered), and the percentage of each subgroup given the drug."
sp <- tibble::tribble(
  ~Subgroup,    ~drug_rec, ~drug_n, ~none_rec, ~none_n,
  "Stratum 1",        81,      87,      234,     270,
  "Stratum 2",       192,     263,       55,      80)
sp <- bind_rows(sp, summarise(sp, Subgroup = "All patients", across(-Subgroup, sum)))
sp |>
  # transmute() (dplyr) keeps only the new columns it creates
  transmute(Subgroup,
            Drug    = sprintf("%d/%d (%.0f%%)", drug_rec, drug_n, 100 * drug_rec / drug_n),
            `No drug` = sprintf("%d/%d (%.0f%%)", none_rec, none_n, 100 * none_rec / none_n),
            `% of stratum given the drug` = sprintf("%.0f%%", 100 * drug_n / (drug_n + none_n))) |>
  kable(align = "lrrr")
# shares of each arm that are in stratum 2, quoted in the mediator story below
share2_drug <- sp$drug_n[2] / sp$drug_n[3]   # 263 / 350
share2_none <- sp$none_n[2] / sp$none_n[3]   # 80 / 350
# c(share2_drug, share2_none)


## -----------------------------------------------------------------------------
#| label: fig-simpson-dags
#| fig-cap: "Two causal structures consistent with the same 2×2 tables. Left, the stratifying variable is a confounder, so adjust for it. Right, it is a mediator, and adjusting for it blocks part of the effect."
#| fig-width: 9
#| fig-height: 2.8
# dag_plot() takes a tibble of arrows (edges, with start x, y, end xend, yend and a curvature),
# a tibble of variables (nodes, with x, y and a label) and a title. It returns a ggplot of the
# causal diagram. It is needed so that both diagrams are drawn in exactly the same style.
dag_plot <- function(edges, nodes, title) {
  ggplot() +
    geom_curve(data = edges, aes(x, y, xend = xend, yend = yend), curvature = edges$curv[1],
               arrow = arrow(length = unit(0.25, "cm"), type = "closed"), colour = "#041E42") +
    geom_label(data = nodes, aes(x, y, label = lab), fill = "#F4F6F8", size = 3.8) +
    coord_cartesian(xlim = c(-0.4, 2.4), ylim = c(-0.4, 1.3)) +
    labs(title = title) + theme_void() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}
# Confounder: Sex -> Drug, Sex -> Recovery, Drug -> Recovery
n1 <- tibble::tibble(x = c(0, 2, 1), y = c(0, 0, 1), lab = c("Drug", "Recovery", "Sex"))
e1 <- tibble::tibble(x = c(0.25, 0.9, 1.1), y = c(0, 0.85, 0.85), xend = c(1.65, 0.15, 1.85),
                     yend = c(0, 0.12, 0.12), curv = 0)
# Mediator: Drug -> Blood pressure -> Recovery, Drug -> Recovery
n2 <- tibble::tibble(x = c(0, 2, 1), y = c(0, 0, 1), lab = c("Drug", "Recovery", "Blood\npressure"))
e2 <- tibble::tibble(x = c(0.25, 0.15, 1.1), y = c(0, 0.12, 0.8), xend = c(1.65, 0.8, 1.85),
                     yend = c(0, 0.85, 0.12), curv = 0)
patchwork::wrap_plots(dag_plot(e1, n1, "Confounder, so stratify"),
                      dag_plot(e2, n2, "Mediator, so do not stratify"))

