# R code for chapter: 06-study-designs.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-design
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
#| label: packages-design
#| message: false
library(dplyr)       # data manipulation
library(ggplot2)     # figures
library(patchwork)   # several plots side by side
library(knitr)       # kable() tables
library(epiR)        # epi.2by2(), measures of association

# fmt() takes a number x and a number of decimals d, and returns text with exactly d decimals.
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)


## -----------------------------------------------------------------------------
#| label: fig-design-pyramid
#| fig-cap: "The usual EBM pyramid of research designs."
#| fig-alt: "Pyramid with five levels. From top to bottom, meta-analysis, randomized trials, cohort studies, case-control studies and expert opinion."
#| fig-width: 7
#| fig-height: 3.8
#| out-width: "85%"
#| code-fold: true
# draw_pyramid(): takes the heights at which the levels begin and end (from 1 at the top to 0
# at the base), the names and colours of the levels, and the colours of the names.
# Returns the drawing. Needed for the two pyramids.
draw_pyramid <- function(cuts, names, fills, text_colour) {
  top <- head(cuts, -1); bottom <- tail(cuts, -1)          # limits of each level
  level <- seq_along(names)
  corners <- tibble(                                       # half-width of a pyramid = 1 - height
    level = rep(level, each = 4),
    x = as.vector(rbind(-(1 - top), 1 - top, 1 - bottom, -(1 - bottom))),
    y = as.vector(rbind(top, top, bottom, bottom)))
  # the name goes in the middle of the level, a little lower in a level that ends in a point
  words <- tibble(level, y = ifelse(top == 1, bottom + 0.3 * (top - bottom), (top + bottom) / 2),
                  names = names, size = ifelse(top == 1, 3.7, 4.6))   # smaller letters in the point
  ggplot(corners, aes(x, y)) +
    geom_polygon(aes(group = level, fill = factor(level)), colour = "white", linewidth = 1.5) +
    geom_text(data = words, aes(0, y, label = names, size = size), lineheight = 0.9,
              colour = text_colour) +
    scale_size_identity() +
    scale_fill_manual(values = fills) +
    theme_void() + theme(legend.position = "none")
}
draw_pyramid(cuts = seq(1, 0, by = -0.2),
             names = c("Meta-\nanalysis", "Randomized trials", "Cohort studies",
                       "Case-control studies", "Expert opinion"),
             fills = c("#D55E00", "#E69F00", "#009E73", "#0072B2", "#6A3D9A"),
             text_colour = c("black", "black", "black", "white", "white"))


## -----------------------------------------------------------------------------
#| label: fig-design-better
#| fig-cap: "A better EBM pyramid of research designs, redrawn after an idea posted on Twitter by the account statsepi."
#| fig-alt: "Pyramid with two levels. The top, in blue, is thoughtful, well-conducted studies of any design. The larger base, in orange, is all the rest."
#| fig-width: 7
#| fig-height: 3.8
#| out-width: "85%"
#| code-fold: true
draw_pyramid(cuts = c(1, 0.6, 0),
             names = c("Thoughtful,\nwell-conducted\nstudies of\nany design",
                       "All the rest"),
             fills = c("#56B4E9", "#D55E00"), text_colour = "black")


## -----------------------------------------------------------------------------
#| label: fig-design-overview
#| fig-cap: "Overview of different research designs, with some examples and special types of each (orange boxes)."
#| fig-alt: "Tree diagram. Epidemiologic study designs divide into experimental and observational studies. Observational studies divide into ecological, cross-sectional, case-control and cohort. Examples are given under each design."
#| fig-width: 10
#| fig-height: 5
#| out-width: "100%"
#| code-fold: true
# draw_boxes(): takes a table of boxes (id, centre x and y, half-width w, half-height h, text,
# fill) and a table of arrows (from, to, as ids). Returns the drawing.
# `across` is TRUE for arrows that go from left to right, FALSE for arrows that go down.
draw_boxes <- function(boxes, arrows, across = FALSE) {
  a <- boxes[match(arrows$from, boxes$id), ]; b <- boxes[match(arrows$to, boxes$id), ]
  lines <- if (across) tibble(x = a$x + a$w, y = a$y, xend = b$x - b$w, yend = b$y) else
    tibble(x = a$x, y = a$y - a$h, xend = b$x, yend = b$y + b$h)
  ggplot(boxes) +
    geom_segment(data = lines, aes(x, y, xend = xend, yend = yend),
                 arrow = arrow(length = unit(0.2, "cm"), type = "closed"), colour = "grey30") +
    geom_rect(aes(xmin = x - w, xmax = x + w, ymin = y - h, ymax = y + h, fill = fill),
              colour = "grey30") +
    geom_text(aes(x, y, label = text), size = 4.2, lineheight = 1) +
    scale_fill_identity() + theme_void()
}
blue <- "#CFE3F1"; orange <- "#F6D9B8"                   # the two colours of the boxes
boxes <- tribble(
  ~id,     ~x,  ~y,  ~w,   ~h,   ~text,                         ~fill,
  "all",   5.0, 6.0, 2.0,  0.35, "Epidemiologic study designs", "white",
  "exp",   1.0, 4.6, 0.95, 0.35, "Experimental",                blue,
  "obs",   6.2, 4.6, 0.95, 0.35, "Observational",               blue,
  "eco",   3.1, 3.2, 0.95, 0.35, "Ecological",                  blue,
  "cross", 5.2, 3.2, 0.95, 0.35, "Cross-sectional",             blue,
  "cc",    7.3, 3.2, 0.95, 0.35, "Case-control",                blue,
  "coh",   9.4, 3.2, 0.95, 0.35, "Cohort",                      blue,
  "exp2",  1.0, 1.2, 0.95, 0.80, "Individually\nrandomized\nCluster randomized\nQuasi-experimental", orange,
  "eco2",  3.1, 1.2, 0.95, 0.80, "Time series\nMulti-level",    orange,
  "cro2",  5.2, 1.2, 0.95, 0.80, "One-time\nPanel (serial)",    orange,
  "cc2",   7.3, 1.2, 0.95, 0.80, "Case-based\nNested\nCase-cohort\nCase-crossover", orange,
  "coh2",  9.4, 1.2, 0.95, 0.80, "Concurrent\nNon-concurrent\nMixed", orange)
arrows <- tibble(from = c("all", "all", rep("obs", 4), "exp", "eco", "cross", "cc", "coh"),
                 to   = c("exp", "obs", "eco", "cross", "cc", "coh",
                          "exp2", "eco2", "cro2", "cc2", "coh2"))
draw_boxes(boxes, arrows)


## -----------------------------------------------------------------------------
#| label: fig-design-ecology
#| fig-cap: "Ecological bias, simulated data. Small points are individuals in four populations, with one regression line for each (solid). Diamonds are the population averages, with their regression line (dashed)."
#| fig-alt: "Scatter plot of outcome against exposure. Four clouds of points lie along a rising diagonal. The solid line within each cloud goes down, while the dashed line through the four averages goes up."
#| fig-width: 7
#| fig-height: 4.4
set.seed(2021)
people <- tibble(population = rep(1:4, each = 25),
                 exposure = 3 * population + rnorm(100, sd = 0.8)) |>
  mutate(outcome = 5 + 5 * population - 1 * exposure + rnorm(100, sd = 0.5),  # -1 within a population
         population = factor(population))
averages <- people |>
  summarise(exposure = mean(exposure), outcome = mean(outcome), .by = population)

slope_groups <- coef(lm(outcome ~ exposure, data = averages))["exposure"]             # 4 averages
slope_people <- coef(lm(outcome ~ exposure + population, data = people))["exposure"]  # within populations

ggplot(people, aes(exposure, outcome)) +
  geom_point(aes(colour = population), alpha = 0.6) +
  geom_smooth(aes(colour = population), method = "lm", formula = y ~ x, se = FALSE, linewidth = 1) +
  geom_smooth(data = averages, method = "lm", formula = y ~ x, se = FALSE,
              linetype = "dashed", colour = "black", linewidth = 0.8) +
  geom_point(data = averages, shape = 23, size = 4, fill = "white", stroke = 1.2) +
  scale_colour_manual(values = c("#0072B2", "#D55E00", "#009E73", "#CC79A7")) +
  labs(x = "Exposure", y = "Outcome", colour = "Population",
       subtitle = paste0("Slope through the averages ", fmt(slope_groups),
                         ", average slope within the populations ", fmt(slope_people)))


## -----------------------------------------------------------------------------
#| label: fig-design-cohort-rct
#| fig-cap: "a) A cohort study. b) A randomized trial. The essential difference is how people come to be exposed."
#| fig-alt: "Two flow diagrams from left to right. In a, the source population leads directly to exposed and unexposed, and each to case or non-case. In b, a box for randomized assignment is added between the source population and the two groups."
#| fig-width: 10
#| fig-height: 4.4
#| out-width: "100%"
#| code-fold: true
flow_boxes <- tribble(
  ~id,   ~x,  ~y,  ~w,   ~h,   ~text,                      ~fill,
  "src", 1.0, 2.0, 0.85, 0.45, "Source\npopulation",       "white",
  "ran", 3.6, 2.0, 0.85, 0.45, "Randomized\nassignment",   orange,
  "e1",  6.2, 2.7, 0.85, 0.35, "Exposed",                  blue,
  "e0",  6.2, 1.3, 0.85, 0.35, "Unexposed",                blue,
  "d1",  8.8, 2.7, 0.85, 0.35, "Case or\nnon-case",        "white",
  "d0",  8.8, 1.3, 0.85, 0.35, "Case or\nnon-case",        "white")
cohort <- draw_boxes(filter(flow_boxes, id != "ran"), across = TRUE,
                     arrows = tibble(from = c("src", "src", "e1", "e0"), to = c("e1", "e0", "d1", "d0")))
trial  <- draw_boxes(flow_boxes, across = TRUE,
                     arrows = tibble(from = c("src", "ran", "ran", "e1", "e0"),
                                     to   = c("ran", "e1", "e0", "d1", "d0")))
(cohort + labs(title = "a) Observational, cohort study")) /
  (trial + labs(title = "b) Experimental, randomized trial"))


## -----------------------------------------------------------------------------
#| label: fig-design-cc
#| fig-cap: "Who can be sampled as a control in a closed cohort of 12 people? Each line is one person, followed until the disease occurs (cross) or until year 10. Points mark those available as controls, 1 at the end of follow-up, 2 at the beginning, 3 at the time of each case."
#| fig-alt: "Twelve horizontal lines from year 0. The four upper lines end in a cross at years 2, 4.5, 6 and 8 and the others continue to year 10. Orange triangles at year 0 are on all 12 lines. Blue squares, above one another at each of the four case times, are on the lines of those still at risk, 11, 10, 9 and 8 people. Green circles at year 10 are on the eight lines without disease."
#| fig-width: 8
#| fig-height: 4.6
#| code-fold: true
small <- tibble(person = 12:1, end = c(2, 4.5, 6, 8, rep(10, 8)), case = end < 10)
option <- c("1. End of follow-up", "2. Beginning of follow-up", "3. When each case occurs")
eligible <- bind_rows(
  tibble(filter(small, !case), time = 10, option = option[1]),          # still free of disease
  tibble(small, time = 0, option = option[2]),                          # everybody
  cross_join(small, tibble(time = small$end[small$case])) |>            # at risk when a case occurs
    filter(end > time) |> mutate(option = option[3]))

ggplot(small) +
  geom_segment(aes(x = 0, xend = end, y = person, yend = person), colour = "grey55") +
  geom_point(data = filter(small, case), aes(end, person), shape = 4, size = 4, stroke = 1.5) +
  geom_point(data = eligible, aes(time, person, colour = option, shape = option), size = 3) +
  scale_colour_manual(values = c("#009E73", "#D55E00", "#0072B2")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  scale_x_continuous(breaks = seq(0, 10, 2)) +
  labs(x = "Years of follow-up", y = "Person", colour = "Controls sampled", shape = "Controls sampled") +
  theme(legend.position = "top", panel.grid = element_blank(), axis.text.y = element_blank()) +
  guides(colour = guide_legend(title.position = "top"), shape = guide_legend(title.position = "top"))


## -----------------------------------------------------------------------------
#| label: tbl-design-sampling
#| tbl-cap: "Three ways of sampling the controls from the same cohort, simulated data. The first five rows are the true values and the others are the estimates from the case-control studies."
set.seed(2021)
# sample_controls(): takes the rate of disease in the unexposed (per person-year), the size n of
# the cohort, the rate ratio and the years of follow-up.
# Returns the true risks and ratios, the odds ratios of three case-control studies in that cohort
# and the numbers of matched pairs, each with a name.
# Needed to repeat the same study for a common and for a rare disease.
sample_controls <- function(rate0, n, rate_ratio = 2.5, years = 2) {
  # the cohort, one row per person, sorted by the time at which the disease occurs
  cohort <- tibble(exposed = rbinom(n, 1, 0.3),
                   time = rexp(n, rate0 * ifelse(exposed == 1, rate_ratio, 1))) |>
    arrange(time)
  m <- sum(cohort$time <= years)                     # number of cases, they are the first m rows
  cases <- cohort$exposed[1:m]

  # one control per case, sampled in three ways (exposure of each control, 1 or 0)
  at_end   <- sample(cohort$exposed[-(1:m)], m, replace = TRUE)   # the rows after the cases, no disease
  at_start <- sample(cohort$exposed, m, replace = TRUE)           # anybody
  # The rows are in order of time. When case number 3 occurs, cases 1 and 2 have left, and those
  # still at risk are the rows 4 to n. We therefore draw one row between (case number + 1) and n.
  row      <- 1:m
  during   <- cohort$exposed[row + ceiling(runif(m) * (n - row))]

  odds <- function(x) sum(x == 1) / sum(x == 0)                   # exposure odds
  risk1 <- 1 - exp(-rate0 * rate_ratio * years)                   # true risk in the exposed
  risk0 <- 1 - exp(-rate0 * years)                                # true risk in the unexposed
  pairs <- c(both         = sum(cases == 1 & during == 1),        # who was exposed in each pair?
             case_only    = sum(cases == 1 & during == 0),
             control_only = sum(cases == 0 & during == 1),
             neither      = sum(cases == 0 & during == 0))
  c(risk1 = risk1, risk0 = risk0, rr = risk1 / risk0, irr = rate_ratio,
    or = (risk1 / (1 - risk1)) / (risk0 / (1 - risk0)),
    or_end = odds(cases) / odds(at_end), or_start = odds(cases) / odds(at_start),
    or_matched = pairs[["case_only"]] / pairs[["control_only"]],
    or_unmatched = odds(cases) / odds(during), pairs)
}
common <- sample_controls(rate0 = 0.2,   n = 200000)
rare   <- sample_controls(rate0 = 0.002, n = 2000000)

rows <- c(rr = "True risk ratio", irr = "True rate ratio", or = "True odds ratio",
          or_end = "OR, controls sampled at the end (1)",
          or_start = "OR, controls sampled at the beginning (2)",
          or_matched = "OR, controls sampled when each case occurs (3)",
          or_unmatched = "The same (3), matching on time ignored")
risk_pct <- function(x) paste0(fmt(100 * x[c("risk1", "risk0")], 1), "%")
tibble(` ` = c("True 2-year risk, exposed", "True 2-year risk, unexposed", rows),
       `Common disease` = c(risk_pct(common), fmt(common[names(rows)])),
       `Rare disease`   = c(risk_pct(rare),   fmt(rare[names(rows)]))) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: tbl-design-pairs
#| tbl-cap: "Matched pairs of the common disease, with controls sampled when each case occurs."
tibble(` ` = c("Case exposed", "Case not exposed"),
       `Control exposed`     = as.integer(common[c("both", "control_only")]),
       `Control not exposed` = as.integer(common[c("case_only", "neither")])) |>
  kable(align = "lrr", format.args = list(big.mark = ","))


## -----------------------------------------------------------------------------
#| label: tbl-design-counts
#| tbl-cap: "A full cohort and three case-control studies sampled from it."
dat <- matrix(c(200, 100, 1800, 1900), nrow = 2,
              dimnames = list(c("Exposed", "Not exposed"), c("MI yes", "MI no")))
# sample_table(): takes the fraction of the cases and of the non-cases that are sampled.
# Returns the 2 by 2 table that is expected, in the layout required by epi.2by2().
sample_table <- function(cases, controls) as.table(sweep(dat, 2, c(cases, controls), "*"))

studies <- list("Full cohort"                      = sample_table(1, 1),
                "All cases, 10% of controls"       = sample_table(1, 0.1),
                "10% of cases, 10% of controls"    = sample_table(0.1, 0.1),
                "10% of cases, all controls"       = sample_table(0.1, 1))

counts <- t(sapply(studies, function(tab) as.vector(t(tab))))   # one row per study
kable(counts, col.names = c("Study", "Exposed, MI", "Exposed, no MI",
                            "Not exposed, MI", "Not exposed, no MI"))


## -----------------------------------------------------------------------------
#| label: tbl-design-or
#| tbl-cap: "Risk ratio (full cohort only) and odds ratios, exposed to not exposed, for the four studies."
# or_row(): takes the name of a study and its epi.2by2() method. Returns one row of the table.
or_row <- function(study, method) {
  tab <- studies[[study]]
  res <- epi.2by2(tab, method = method)$massoc.detail   # the list where epiR stores the estimates
                                                        # RR.strata.wald is the RR, OR.strata.wald the OR
  ci  <- function(x) paste0(fmt(x$est), " (", fmt(x$lower), " to ", fmt(x$upper), ")")
  tibble(Study = study,
         `Risk ratio (95% CI)` = if (method == "cohort.count") ci(res$RR.strata.wald) else "not available",
         `Odds ratio (95% CI)` = ci(res$OR.strata.wald),
         `SE of log OR` = fmt(sqrt(sum(1 / tab)), 3))
}
bind_rows(or_row("Full cohort", "cohort.count"),
          or_row("All cases, 10% of controls", "case.control"),
          or_row("10% of cases, 10% of controls", "case.control"),
          or_row("10% of cases, all controls", "case.control")) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: tbl-design-se
#| tbl-cap: "Precision with 300 cases and an increasing number of controls per case."
n_cases <- sum(dat[, "MI yes"])                                      # 300 cases
exposure_controls <- dat[, "MI no"] / sum(dat[, "MI no"])            # 49% exposed, 51% not
# se_ratio(): takes the number of controls per case, returns the SE of the log OR.
se_ratio <- function(k) sqrt(sum(1 / dat[, "MI yes"]) + sum(1 / (k * n_cases * exposure_controls)))
k <- c(1, 2, 3, 4, 5, 10, Inf)                    # Inf is an unlimited number of controls
se <- sapply(k, se_ratio)
tibble(`Controls per case` = c(k[-7], "Unlimited"), `Number of controls` = c(k[-7] * n_cases, "Unlimited"),
       `SE of log OR` = fmt(se, 3), `SE relative to 1 control per case` = fmt(se / se[1])) |>
  kable(align = "rrrr")

