# R code for chapter: 07-appraising-reviews.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch07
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
library(dagitty)   # causal diagrams: d-separation
library(ggdag)     # drawing causal diagrams with ggplot2


## -----------------------------------------------------------------------------
#| label: fig-collider-dag
#| fig-cap: "A collider. Income and blood pressure (BP) are independent of each other (no arrow joins them), but both cause a medical visit (Visit). Left, nothing is conditioned on and the path Income → Visit ← BP is blocked, so income and BP are independent. Right, the analysis is restricted to people with a visit (the square node), which opens the path. The dashed line marks the association this creates between income and BP."
#| fig-width: 8
#| fig-height: 3.6
# dagify() (ggdag): build a DAG from formulas, outcome ~ causes
collider_dag <- dagify(Visit ~ Income + BP,
                       coords = list(x = c(Income = 0, BP = 2, Visit = 1),
                                     y = c(Income = 1, BP = 1, Visit = 0)))
# d-separation: are Income and BP independent, without and with conditioning on Visit?
# dseparated() (dagitty): TRUE if every path between the two variables is blocked
dseparated(collider_dag, "Income", "BP", list())     # TRUE: independent
dseparated(collider_dag, "Income", "BP", "Visit")    # FALSE: associated once Visit is fixed
# ggdag() draws the DAG, ggdag_adjust() marks the conditioned node and the
# association it induces, and patchwork::wrap_plots() puts the two panels side by side
patchwork::wrap_plots(
  ggdag(collider_dag, text_size = 3) + theme_dag() + ggplot2::ggtitle("Unconditioned") +
    ggplot2::expand_limits(x = c(-0.4, 2.4), y = c(-0.4, 1.4)),          # room for the nodes
  ggdag_adjust(collider_dag, var = "Visit", text_size = 3, collider_lines = TRUE) +
    theme_dag() + ggplot2::ggtitle("Conditioned on Visit") +
    ggplot2::expand_limits(x = c(-0.4, 2.4), y = c(-0.4, 1.4)) +
    ggplot2::theme(legend.position = "bottom"))


## -----------------------------------------------------------------------------
#| label: collider-sim
set.seed(123)
n <- 5000
population <- tibble::tibble(
  income = rnorm(n),                       # standardised; independent of BP
  bp     = rnorm(n)) |>
  # plogis() (base R): inverse logit, turns log odds into a probability
  # rbinom(n, 1, p): one 0/1 draw per person with probability p
  mutate(visit = rbinom(n, 1, plogis(-2 + 2 * income + 2 * bp)))   # the collider
sampled <- filter(population, visit == 1)

# slope_row(): takes a data frame d (with columns bp and income) and a label who.
# Returns a one-row data frame with the sample size, the slope of BP on income,
# its 95% CI and P value, so that the two samples can be stacked in one table.
slope_row <- function(d, who) {
  fit <- lm(bp ~ income, data = d)
  ci  <- confint(fit)["income", ]
  data.frame(Sample = who, n = nrow(d), slope = coef(fit)[["income"]],
             lo = ci[[1]], hi = ci[[2]],
             p = format.pval(summary(fit)$coefficients["income", 4], digits = 2, eps = 0.001))
}
collider_tab <- rbind(slope_row(population, "Whole population"),
                      slope_row(sampled, "People with a medical visit"))
kable(collider_tab, digits = 2, format.args = list(big.mark = ","),
      col.names = c("Sample", "N", "Slope of BP on income", "95% CI, lower", "95% CI, upper", "P"),
      caption = "Linear regression of blood pressure on income, in the whole simulated population and among the people who had a medical visit. Both variables are in standard deviation units.")


## -----------------------------------------------------------------------------
#| label: fig-collider
#| fig-cap: "Income and blood pressure are independent in the population (grey line), but negatively associated among the people who had a medical visit (red line), because a visit is a common effect of both."
#| fig-width: 7
#| fig-height: 4.5
ggplot(population, aes(income, bp)) +
  geom_point(aes(colour = factor(visit)), alpha = 0.3, size = 0.8) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey30") +
  geom_smooth(data = sampled, method = "lm", se = FALSE, colour = "#C8102E") +
  scale_colour_manual(values = c("0" = "grey75", "1" = "#C8102E"),
                      labels = c("No visit", "Visit"), name = NULL) +
  labs(x = "Income (standardised)", y = "Blood pressure (standardised)")


## -----------------------------------------------------------------------------
#| label: fig-myopia-dag
#| fig-cap: "Two causal models for fluoroquinolone (FQ) use, myopia and retinal detachment (RD). (A) Myopia as a confounder. (B) Myopia as a collider of low socioeconomic status (SES) and unknown causes of detachment (U), which forms an M-structure. The FQ to RD arrow is the effect under study."
#| fig-width: 9
#| fig-height: 3.4
# tibble::tribble() writes a small data frame row by row
nodes <- tibble::tribble(
  ~panel, ~node,    ~x,  ~y,
  "A",    "FQ",     0,   1,
  "A",    "RD",     2,   1,
  "A",    "Myopia", 1,   0,
  "B",    "SES",    0,   2,
  "B",    "U",      2,   2,
  "B",    "Myopia", 1,   1.2,
  "B",    "FQ",     0,   0,
  "B",    "RD",     2,   0)
edges <- tibble::tribble(
  ~panel, ~from,    ~to,
  "A",    "FQ",     "RD",
  "A",    "Myopia", "FQ",
  "A",    "Myopia", "RD",
  "B",    "SES",    "FQ",
  "B",    "SES",    "Myopia",
  "B",    "U",      "Myopia",
  "B",    "U",      "RD",
  "B",    "FQ",     "RD") |>
  left_join(nodes, by = c("panel", from = "node")) |>                         # start coordinates
  left_join(nodes, by = c("panel", to = "node"), suffix = c("", "end")) |>   # suffix "end" names the joined coordinates xend and yend
  mutate(shrink = 0.12,
         dx = xend - x, dy = yend - y, len = sqrt(dx^2 + dy^2),
         x = x + shrink * dx / len, y = y + shrink * dy / len,
         xend = xend - shrink * dx / len, yend = yend - shrink * dy / len)
ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend),
               arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
               colour = "grey35") +
  geom_label(data = nodes, aes(x, y, label = node,
                               fill = node == "Myopia"),
             size = 3.6, label.size = 0, show.legend = FALSE) +
  scale_fill_manual(values = c("TRUE" = "#F2C14E", "FALSE" = "#DCE3EE")) +
  facet_wrap(~ panel, labeller = as_labeller(c(A = "(A) Myopia as confounder",
                                               B = "(B) Myopia as collider"))) +
  coord_cartesian(xlim = c(-0.3, 2.3), ylim = c(-0.3, 2.3)) +
  theme_void() +
  theme(strip.text = element_text(face = "bold", size = 11))


## -----------------------------------------------------------------------------
#| label: mbias-function
# one_mbias(): simulates one data set from the M-structure in @tbl-mbias-model.
# Inputs: n people; strength = s, the log OR per SD for the arrows of the M-structure;
#   beta_fq = the true log OR for FQ -> RD (0: no effect);
#   strength_u_rd = s_U, the log OR per SD for U -> RD (default: same as strength);
#   strength_ses_fq = s_F, the log OR per SD for SES -> FQ (default: same as strength).
# Returns a named vector of two odds ratios for FQ, crude and adjusted for myopia,
# so that repeating it shows what each analysis estimates when the truth is known.
one_mbias <- function(n = 20000, strength = 1.5, beta_fq = 0, strength_u_rd = strength,
                      strength_ses_fq = strength) {
  ses    <- rnorm(n)                                    # low SES (standardised)
  u      <- rnorm(n)                                    # unknown causes of RD
  myopia <- rbinom(n, 1, plogis(-1 + strength * ses + strength * u))
  fq     <- rbinom(n, 1, plogis(-1.5 + strength_ses_fq * ses))
  rd     <- rbinom(n, 1, plogis(-3 + strength_u_rd * u + beta_fq * fq))   # beta_fq = 0: no effect
  # glm(..., family = binomial) fits a logistic regression; exp(coefficient) is the OR
  c(crude    = exp(coef(glm(rd ~ fq, family = binomial))[["fq"]]),
    adjusted = exp(coef(glm(rd ~ fq + myopia, family = binomial))[["fq"]]))
}


## -----------------------------------------------------------------------------
#| label: mbias-one
set.seed(1)
one_run <- one_mbias(strength = 1.5)
kable(data.frame(Analysis = c("Crude, rd ~ fq", "Adjusted for myopia, rd ~ fq + myopia"),
                 OR = unname(one_run)),
      digits = 2, col.names = c("Logistic regression", "Odds ratio for FQ (true value 1)"),
      caption = "One simulated data set of 20,000 people with all four arrows strong (log OR 1.5).")


## -----------------------------------------------------------------------------
#| label: mbias-sim
set.seed(2012)
mbias <- rbind(
  data.frame(arrows = "Strong, log OR 1.5 (OR 4.5 per SD)",
             t(replicate(200, one_mbias(strength = 1.5)))),
  data.frame(arrows = "Moderate, log OR 0.5 (OR 1.6 per SD)",
             t(replicate(200, one_mbias(strength = 0.5)))),
  data.frame(arrows = "Mixed, three arrows log OR 1.5, U to RD log OR 0.5",
             t(replicate(200, one_mbias(strength = 1.5, strength_u_rd = 0.5)))),
  data.frame(arrows = "Mixed, three arrows log OR 1.5, SES to FQ log OR 0.5",
             t(replicate(200, one_mbias(strength = 1.5, strength_ses_fq = 0.5)))))
# print(head(mbias))   # one row per replication: setting, crude OR, adjusted OR
mbias_summary <- mbias |>
  mutate(arrows = factor(arrows, levels = unique(arrows))) |>   # keep the settings in this order
  group_by(arrows) |>
  summarise(across(c(crude, adjusted), median)) |>
  mutate(arrows = as.character(arrows))
kable(mbias_summary, digits = 2,
      col.names = c("Strength of the four arrows in the M-structure",
                    "Crude OR (median)", "Adjusted for myopia (median)"),
      caption = "Median odds ratios for fluoroquinolones over 200 simulated data sets per setting, when the true odds ratio is 1.")


## -----------------------------------------------------------------------------
#| label: amstar-function
critical_items <- c(2, 4, 7, 9, 11, 13, 15)

# amstar2_rating(): applies the AMSTAR 2 rating rule to one review.
# Input: ratings, a character vector of 16 responses in item order
#   ("Yes", "Partial Yes", "No", "No MA").
# Returns: "High", "Moderate", "Low" or "Critically low".
# Needed so that the same rule is applied identically to every review.
amstar2_rating <- function(ratings) {
  flaw <- ratings == "No"                 # "Partial Yes" and "No MA" are not flaws
  n_critical     <- sum(flaw[critical_items])    # critical flaws
  n_noncritical  <- sum(flaw[-critical_items])   # non-critical weaknesses (minus sign: all items except the critical ones)
  if (n_critical > 1) "Critically low"
  else if (n_critical == 1) "Low"
  else if (n_noncritical > 1) "Moderate"
  else "High"
}


## -----------------------------------------------------------------------------
#| label: amstar-profiles
review_a <- rep("Yes", 16); review_a[c(2, 4)] <- "No"       # no protocol; narrow search
review_b <- rep("Yes", 16); review_b[c(11, 13)] <- "No"     # wrong model; RoB ignored
reviews <- list(A = review_a, B = review_b)
profile_tab <- data.frame(
  Review    = names(reviews),
  rated_no  = sapply(reviews, function(r) paste(which(r == "No"), collapse = ", ")),
  n_crit    = sapply(reviews, function(r) sum(r[critical_items] == "No")),
  n_noncrit = sapply(reviews, function(r) sum(r[-critical_items] == "No")),
  rating    = sapply(reviews, amstar2_rating))
kable(profile_tab, row.names = FALSE,
      col.names = c("Review", "Items rated No", "Critical flaws",
                    "Non-critical weaknesses", "AMSTAR 2 rating"),
      caption = "Two constructed reviews with the same AMSTAR 2 rating for different reasons.")


## -----------------------------------------------------------------------------
#| label: amstar-data
# read_csv() (readr): read a csv file into a data frame
amstar_reviews <- readr::read_csv("data/ch07/amstar2vis_reviews.csv",
                                  show_col_types = FALSE)
item_cols <- paste0("Item", 1:16)
kable(head(amstar_reviews[, 1:8], 3),
      caption = "The first three reviews in the data, first seven items only. Columns Item8 to Item16 have the same form.")
# apply(..., 1, f) runs f on each row, here giving one rating per review
amstar_reviews$overall <- apply(amstar_reviews[, item_cols], 1, amstar2_rating)
overall_tab <- table(factor(amstar_reviews$overall,
                            levels = c("High", "Moderate", "Low", "Critically low")))
# print(overall_tab)   # raw counts by rating, shown as a table below and quoted in the text
kable(data.frame(Rating  = names(overall_tab),
                 Reviews = as.vector(overall_tab),
                 Percent = round(100 * as.vector(overall_tab) / sum(overall_tab))),
      col.names = c("AMSTAR 2 rating", "Number of reviews", "Percentage of reviews"),
      caption = "AMSTAR 2 overall confidence ratings of 495 systematic reviews, computed with amstar2_rating().")
pct_no <- round(100 * colMeans(amstar_reviews[, item_cols] == "No"))   # % rated "No", by item
# print(pct_no)   # % of reviews rated "No" for each item, drawn in the figure and quoted below
n_fail_2_7 <- sum(amstar_reviews$Item2 == "No" & amstar_reviews$Item7 == "No")


## -----------------------------------------------------------------------------
#| label: fig-amstar-items
#| fig-cap: "AMSTAR 2 item ratings across 495 systematic reviews. Critical items are marked with an asterisk. Data distributed with the amstar2Vis package [@bougioukas2024amstar2vis]."
#| fig-width: 9
#| fig-height: 5.5
item_short <- c("PICO", "Protocol", "Study designs explained", "Search",
                "Duplicate selection", "Duplicate extraction", "Excluded studies listed",
                "Studies described", "Risk-of-bias technique", "Funding of studies",
                "Meta-analysis methods", "RoB impact on meta-analysis",
                "RoB in interpretation", "Heterogeneity", "Publication bias",
                "Conflicts of interest")                       # short names, in item order
amstar_reviews |>
  pivot_longer(all_of(item_cols), names_to = "item", values_to = "rating") |>
  mutate(item_no = as.integer(sub("Item", "", item)),
         item = paste0(item_no, ifelse(item_no %in% critical_items, "*", ""), " ", item_short[item_no]),
         item = factor(item, levels = rev(unique(item[order(item_no)]))),
         rating = factor(rating, levels = c("No", "Partial Yes", "Yes", "No MA"))) |>
  ggplot(aes(y = item, fill = rating)) +
  geom_bar(position = "fill") +
  scale_x_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("No" = "#C8102E", "Partial Yes" = "#F2C14E",
                               "Yes" = "#2E7D32", "No MA" = "grey70"), name = NULL) +
  labs(x = "Percentage of reviews", y = "AMSTAR 2 item") +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: amstar-robis-pair
# Statins review: answers from its description, items not described taken as "Yes"
statins <- rep("Yes", 16)
statins[3]  <- "No"            # mixing trials and cohorts not explained
statins[4]  <- "Partial Yes"   # databases only, no registers or grey literature
statins[5]  <- "No"            # single screener
statins[c(9, 11, 12, 13, 14)] <- "No"   # NOS on trials; designs pooled; RoB unused; I2 dismissed
review_c <- rep("Yes", 16); review_c[c(2, 7)] <- "No"   # no protocol, no list of exclusions
pair <- list("Statins review" = statins, "Review C" = review_c)
kable(data.frame(
        Review   = names(pair),
        rated_no = sapply(pair, function(r) paste(which(r == "No"), collapse = ", ")),
        amstar   = sapply(pair, amstar2_rating),
        robis    = c("High", "Low")),   # ROBIS phase 3, judged by hand (see text)
      row.names = FALSE,
      col.names = c("Review", "AMSTAR 2 items rated No", "AMSTAR 2 rating (computed)",
                    "ROBIS risk of bias (judged)"),
      caption = "AMSTAR 2 and ROBIS applied to the same two reviews.")

