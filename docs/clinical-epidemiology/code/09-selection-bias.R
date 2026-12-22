# R code for chapter: 09-selection-bias.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-selection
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
#| label: packages-selection
#| message: false
library(dplyr)       # data manipulation
library(tidyr)       # pivot_wider()
library(purrr)       # map() and list_rbind(), repeat a calculation
library(ggplot2)     # figures
library(dagitty)     # d-separation rules
library(ggdag)       # drawing of DAGs
library(patchwork)   # several plots side by side
library(knitr)       # kable() tables


## -----------------------------------------------------------------------------
#| label: fig-selection-airplane
#| fig-cap: "Damage on the bombers that returned. An original sketch with invented data."
#| fig-alt: "Outline of a twin-engine aircraft seen from above. Fourteen bullet holes are on the wings, the fuselage and the tail. There are none on the two engines or the cockpit."
#| fig-width: 7
#| fig-height: 5
#| code-fold: true
# rounded_box(): takes a centre (x0, y0), half-width a, half-height b and a part name,
# returns the outline of a box with rounded corners. Needed to draw the aircraft.
rounded_box <- function(x0, y0, a, b, part) {
  t <- seq(0, 2 * pi, length.out = 200)
  tibble(part = part,
         x = x0 + a * sign(cos(t)) * abs(cos(t))^0.4,
         y = y0 + b * sign(sin(t)) * abs(sin(t))^0.4)
}
aircraft <- bind_rows(rounded_box(0, 1, 5, 0.75, "wings"),
                      rounded_box(0, 0, 0.6, 4, "fuselage"),
                      rounded_box(0, -3.3, 2, 0.45, "tail"))
engines <- bind_rows(rounded_box(-1.9, 1.5, 0.45, 0.85, "left engine"),
                     rounded_box(1.9, 1.5, 0.45, 0.85, "right engine"))
holes <- tibble(
  x = c(-4.3, -3.6, -3.3, -2.8, 2.9, 3.3, 3.9, 4.4, 0.1, -0.2, 0.2, -0.1, -1.3, 1.2),
  y = c(1.1, 0.7, 1.4, 0.9, 1.2, 0.6, 1.3, 0.9, 0.1, -0.8, -1.6, -2.4, -3.3, -3.2))

ggplot(aircraft, aes(x, y, group = part)) +
  geom_polygon(fill = "grey88") +
  geom_polygon(data = engines, fill = "grey65") +
  geom_point(data = holes, aes(x, y), inherit.aes = FALSE, colour = "#D55E00", size = 3) +
  annotate("text", x = c(-1.9, 1.9), y = 2.65, label = "Engine", size = 4) +
  annotate("text", x = 0, y = 3, label = "Cockpit", size = 3.4) +
  annotate("text", x = 3.4, y = -1.6, label = "Holes seen on\nreturning aircraft",
           colour = "#B34700", size = 4) +
  coord_equal() +
  theme_void()


## -----------------------------------------------------------------------------
#| label: fig-selection-2x2
#| fig-cap: "Selection bias in a case-control design, hypothetical numbers. Each arrow gives the proportion of the cell that is selected. The exposed non-cases (thin orange arrow) are under-sampled."
#| fig-alt: "Two 2 by 2 tables, the reference population on the left and the study sample on the right. Four arrows link the corresponding cells and are labelled 100 percent, 100 percent, 0.5 percent and 1 percent. The arrow from the exposed non-cases to the exposed controls is thin and orange."
#| fig-width: 10
#| fig-height: 4.6
#| code-fold: true
cells <- tibble(
  exposure = c("E+", "E-", "E+", "E-"),
  group    = c("Cases", "Cases", "Controls", "Controls"),
  N        = c(200, 800, 20000, 80000),      # reference population, odds ratio 1
  fraction = c(1, 1, 0.005, 0.01)) |>        # probability of selection into the study
  mutate(n = N * fraction)                   # study sample

# odds_ratio(): takes four counts in the order of the rows of `cells`
# (exposed cases, unexposed cases, exposed controls, unexposed controls), returns the odds ratio.
odds_ratio <- function(x) (x[1] * x[4]) / (x[2] * x[3])
or_population <- odds_ratio(cells$N)
or_sample     <- odds_ratio(cells$n)
or_selection  <- odds_ratio(cells$fraction)

positions <- cells |>
  mutate(y  = c(4, 3, 2, 1),
         status = ifelse(group == "Cases", "diseased", "healthy"),
         label_left  = paste0(ifelse(group == "Cases", "Cases", "Non-cases"), " (", status, "), ", exposure, "\nN = ",
                              format(N, big.mark = ",", trim = TRUE)),
         label_right = paste0(group, " (", status, "), ", exposure, "\nn = ", n),
         under = fraction == 0.005)

ggplot(positions) +
  geom_tile(aes(1, y, fill = group), width = 1.5, height = 0.85) +
  geom_tile(aes(4, y, fill = group), width = 1.5, height = 0.85) +
  geom_text(aes(1, y, label = label_left), size = 4) +
  geom_text(aes(4, y, label = label_right), size = 4) +
  geom_segment(aes(x = 1.85, xend = 3.15, y = y, yend = y, colour = under, linewidth = under),
               arrow = arrow(length = unit(0.25, "cm"), type = "closed")) +
  geom_text(aes(2.5, y + 0.2, colour = under,
                label = paste0(100 * fraction, "% selected")), size = 4) +
  annotate("text", x = c(1, 4), y = 4.75, fontface = "bold", size = 4.5,
           label = c(paste0("Reference population, OR = ", or_population),
                     paste0("Study sample, OR = ", or_sample))) +
  scale_fill_manual(values = c(Cases = "#CFE3F1", Controls = "#EDEDED")) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "#B34700")) +
  scale_linewidth_manual(values = c(`FALSE` = 1.4, `TRUE` = 0.5)) +
  coord_cartesian(xlim = c(0.1, 4.9), ylim = c(0.5, 4.9)) +
  theme_void() + theme(legend.position = "none")


## -----------------------------------------------------------------------------
#| label: selection-dag-functions
#| code-fold: true
# connected(): takes a DAG, an exposure, an outcome and the variables conditioned on.
# Returns TRUE if exposure and outcome are d-connected (associated), FALSE if d-separated.
# Needed so that the panel titles come from the d-separation rules and not from our memory.
connected <- function(dag, exposure, outcome, given = list()) {
  dconnected(dag, exposure, outcome, given)
}

# plot_dag(): takes a DAG with coordinates, a title, optional long names for the nodes,
# the node conditioned on, a pair of nodes to join by a dashed line, and the nodes whose
# long name is written above instead of below. Returns a ggplot.
# Circles are variables, a square is a variable we condition on.
plot_dag <- function(dag, title, names = NULL, given = NULL, spurious = NULL,
                     curvature = -0.35, above = NULL) {
  drop <- if (!is.null(names) && curvature > 0) 0.6 else 0   # start the dashed line below the names
  d <- as_tibble(tidy_dagitty(dag))
  nodes <- d |> distinct(name, x, y) |>
    mutate(conditioned = name %in% given,
           label_y = ifelse(name %in% above, y + 0.35, y - 0.35),
           long = if (is.null(names)) "" else unname(names[name]))
  p <- ggplot(nodes, aes(x, y)) +
    geom_dag_edges_link(data = filter(d, !is.na(xend)),
                        aes(x = x, y = y, xend = xend, yend = yend), edge_width = 0.8)
  if (!is.null(spurious)) {
    ends <- nodes[match(spurious, nodes$name), ]
    p <- p + annotate("curve", x = ends$x[1], y = ends$y[1] - drop, xend = ends$x[2],
                      yend = ends$y[2] - drop, curvature = curvature, linetype = "dashed",
                      colour = "#D55E00", linewidth = 0.9)
  }
  p +
    geom_point(aes(shape = conditioned, fill = conditioned), size = 13) +
    geom_text(aes(label = name), size = 5) +
    geom_text(aes(y = label_y, label = long), size = 4.4, lineheight = 0.9) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 22)) +
    scale_fill_manual(values = c(`FALSE` = "#CFE3F1", `TRUE` = "#F6D9B8")) +
    scale_x_continuous(expand = expansion(add = 0.5)) +
    scale_y_continuous(expand = expansion(add = c(if (is.null(names)) 0.45 else 0.35, 0.3))) +
    labs(title = title) + theme_dag_blank() +
    theme(legend.position = "none", plot.title = element_text(size = 14))
}


## -----------------------------------------------------------------------------
#| label: tbl-selection-collider
#| tbl-cap: "Association between X and Y, two independent causes of Z, before and after conditioning on Z."
collider <- dagitty("dag { X -> Z ; Y -> Z }")
tibble(`Conditioned on` = c("nothing", "Z"),
       `X and Y associated?` = ifelse(c(connected(collider, "X", "Y"),
                                        connected(collider, "X", "Y", "Z")), "Yes", "No")) |>
  kable()


## -----------------------------------------------------------------------------
#| label: fig-selection-dag
#| fig-cap: "Three types of associations between X and Y. a) Z is a common cause. b) Z is a mediator. c) Z is a common effect (a collider), here with conditioning on Z (square). The dashed line is the association created by the conditioning."
#| fig-alt: "Three causal diagrams, each with an arrow from X to Y. In a, Z points to X and Y. In b, X points to Z and Z points to Y. In c, X and Y both point to Z, Z is in a square, and a dashed curve joins X and Y."
#| fig-width: 10
#| fig-height: 3.6
#| out-width: "100%"
triangle <- list(x = c(X = 1, Z = 2, Y = 3), y = c(X = 1, Z = 2, Y = 1))
confounding <- dagify(X ~ Z, Y ~ Z + X, coords = triangle)
mediation   <- dagify(Z ~ X, Y ~ Z + X, coords = triangle)
collision   <- dagify(Y ~ X, Z ~ X + Y, coords = triangle)

plot_dag(confounding, "a) Confounding\nZ is a common cause") +
  plot_dag(mediation, "b) Causation\nZ is a mediator") +
  plot_dag(collision, "c) Collision\nselection on a common effect", given = "Z",
           spurious = c("X", "Y"), curvature = 0.35)


## -----------------------------------------------------------------------------
#| label: fig-selection-berkson
#| fig-cap: "Selection bias (Berkson bias). a) In the population there is no open path between estrogens and MI. b) Conditioning on selection (square) creates a spurious association (dashed line)."
#| fig-alt: "Two causal diagrams with the same arrows, estrogen to hip fracture to selection, and MI to selection. In b, selection is in a square and a dashed curve joins estrogen and MI."
#| fig-width: 10
#| fig-height: 3
#| out-width: "100%"
#| code-fold: true
# dag_pair(): takes a DAG with nodes E, D and S, long names for the nodes, the curvature
# of the dashed line and the nodes named above. Returns two panels, before and after conditioning on S.
# The words d-separated and d-connected are written by connected(), defined above.
dag_pair <- function(dag, names, curvature = -0.3, above = NULL) {
  status <- function(given) ifelse(connected(dag, "E", "D", given), "d-connected", "d-separated")
  plot_dag(dag, paste0("a) No conditioning\nE and D are ", status(list())), names,
           above = above) +
    plot_dag(dag, paste0("b) Conditional on S\nE and D are ", status("S")), names,
             given = "S", spurious = c("E", "D"), curvature = curvature, above = above)
}

berkson <- dagify(F ~ E, S ~ F + D,
                  coords = list(x = c(E = 1, F = 2, S = 3, D = 4),
                                y = c(E = 1, F = 1, S = 1, D = 1)))
dag_pair(berkson, c(E = "Estrogens", F = "Hip fracture", S = "Selected\nfor study", D = "MI"))


## -----------------------------------------------------------------------------
#| label: fig-selection-rct
#| fig-cap: "Selection bias in a randomized trial. a) Randomization leaves no open path between the drug and the outcome. b) Analysing only the patients who stayed (square) opens one."
#| fig-alt: "Two causal diagrams with the same arrows, drug to side effects to stayed in study, and frailty to both stayed in study and death. In b, stayed in study is in a square and a dashed curve joins drug and death."
#| fig-width: 10
#| fig-height: 3
#| out-width: "100%"
rct <- dagify(F ~ E, S ~ F + L, D ~ L,
              coords = list(x = c(E = 1, F = 2, S = 3, L = 4, D = 5),
                            y = c(E = 1, F = 1, S = 1, L = 1, D = 1)))
dag_pair(rct, c(E = "Drug", F = "Side\neffects", S = "Stayed\nin study",
                L = "Frailty", D = "Death"))


## -----------------------------------------------------------------------------
#| label: tbl-selection-dropout
#| tbl-cap: "Complete-case analysis of a simulated randomized trial of a drug with no effect on mortality. Risk differences (RD) are drug minus control, in deaths per 100 patients."
set.seed(2021)
n <- 200000
trial <- tibble(E = rbinom(n, 1, 0.5),               # randomized drug
                L = rbinom(n, 1, 0.3),               # frailty
                D = rbinom(n, 1, 0.1 + 0.2 * L),     # death, E plays no role
                u = runif(n))                        # used to decide who drops out

# complete_case(): takes the probability of dropout of each patient and a description.
# Returns the dropout by arm, the crude RD and the RD adjusted for frailty, with 95% CIs
# (adjusted is the RD within each frailty stratum, averaged with the 70% and 30% of the whole trial).
complete_case <- function(p_drop, reason) {
  stay <- trial |> mutate(kept = u > p_drop)
  loss <- stay |> summarise(lost = mean(!kept), .by = E) |> arrange(E)
  arm  <- stay |> filter(kept) |> summarise(p = mean(D), m = n(), .by = E) |> arrange(E)
  rd   <- arm$p[2] - arm$p[1]
  se   <- sqrt(sum(arm$p * (1 - arm$p) / arm$m))
  strata <- stay |> filter(kept) |> summarise(p = mean(D), v = p * (1 - p) / n(), .by = c(L, E)) |>
    pivot_wider(names_from = E, values_from = c(p, v)) |>
    mutate(rd = p_1 - p_0, v = v_1 + v_0, weight = ifelse(L == 1, mean(trial$L), 1 - mean(trial$L)))
  tibble(reason, lost_drug = loss$lost[2], lost_control = loss$lost[1],
         rd = rd, low = rd - 1.96 * se, high = rd + 1.96 * se,
         adjusted = sum(strata$rd * strata$weight),
         se_adj = sqrt(sum(strata$v * strata$weight^2)))
}
dropout <- bind_rows(
  complete_case(rep(0, n), "No dropout"),
  complete_case(rep(0.2, n), "Completely at random"),
  complete_case(0.1 + 0.2 * trial$E, "Drug only"),
  complete_case(0.1 + 0.4 * trial$E * trial$L, "Drug and frailty together"))

dropout |>
  transmute(`Reason for dropout` = reason,
            `Lost, drug arm` = sprintf("%.0f%%", 100 * lost_drug),
            `Lost, control arm` = sprintf("%.0f%%", 100 * lost_control),
            `RD (95% CI)` = sprintf("%.1f (%.1f to %.1f)", 100 * rd, 100 * low, 100 * high),
            `RD adjusted for frailty (95% CI)` =
              sprintf("%.1f (%.1f to %.1f)", 100 * adjusted, 100 * (adjusted - 1.96 * se_adj),
                      100 * (adjusted + 1.96 * se_adj))) |>
  kable(align = "lrrrr")


## -----------------------------------------------------------------------------
#| label: fig-selection-survival
#| fig-cap: "Selection bias (survival bias). S is survival to the age at which the study recruits."
#| fig-alt: "Two causal diagrams with the same arrows, physical activity to survival, and smoking to both survival and dementia. In b, survival is in a square and a dashed curve joins physical activity and dementia."
#| fig-width: 10
#| fig-height: 3
#| out-width: "100%"
survival <- dagify(D ~ F, S ~ F + E,
                   coords = list(x = c(E = 1, S = 2, F = 3, D = 4),
                                 y = c(E = 1, S = 1, F = 1, D = 1)))
dag_pair(survival, c(E = "Physical\nactivity", S = "Survived\nto old age",
                     F = "Smoking", D = "Dementia"))


## -----------------------------------------------------------------------------
#| label: fig-selection-prevalent
#| fig-cap: "Selection bias (prevalent user bias). S is selection into a study that enrols only patients who are still on treatment."
#| fig-alt: "Two causal diagrams with the same arrows, drug initiation to continued use, alcohol to both continued use and liver disease, and continued use to selection. In b, selection is in a square and a dashed curve joins drug initiation and liver disease."
#| fig-width: 10
#| fig-height: 4.4
#| out-width: "100%"
prevalent <- dagify(E1 ~ E + F, S ~ E1, D ~ F,
                    coords = list(x = c(E = 1, E1 = 2, F = 3, D = 4, S = 2),
                                  y = c(E = 1, E1 = 1, F = 1, D = 1, S = 2)))
dag_pair(prevalent, c(E = "Drug\ninitiation", E1 = "Continued\nuse", F = "Alcohol",
                      D = "Liver\ndisease", S = "Selected as prevalent user"),
         curvature = 0.2, above = "S")


## -----------------------------------------------------------------------------
#| label: fig-selection-index
#| fig-cap: "Selection bias (index event bias). S is a first MI. Obesity and the recurrent event are already d-connected in a), but through a causal path. The dashed line in b) is the non-causal path only."
#| fig-alt: "Two causal diagrams with the same arrows, obesity to first MI, first MI to recurrent event, and smoking to both first MI and recurrent event. In b, first MI is in a square and a dashed curve joins obesity and recurrent event."
#| fig-width: 10
#| fig-height: 4.4
#| out-width: "100%"
index_event <- dagify(D ~ S + F, S ~ F + E,
                      coords = list(x = c(E = 1, S = 2, F = 2.5, D = 3),
                                    y = c(E = 1, S = 1, F = 2, D = 1)))
dag_pair(index_event, c(E = "Obesity", S = "First MI", F = "Smoking",
                        D = "Recurrent\nevent"), curvature = 0.2, above = "F")


## -----------------------------------------------------------------------------
#| label: fig-selection-riskfactors
#| fig-cap: "Adjusted odds ratio of in-hospital death by number of risk factors in patients with a first MI, with 5 risk factors as the reference. Redrawn from the values published by Canto and colleagues."
#| fig-alt: "Forest plot of odds ratios. With 0 risk factors 1.54, with 1 1.39, with 2 1.30, with 3 1.10, with 4 1.09 and with 5 the reference value of 1."
#| fig-width: 8.5
#| fig-height: 4
canto <- tibble(
  factors = 0:5,
  or    = c(1.54, 1.39, 1.30, 1.10, 1.09, 1),
  lower = c(1.23, 1.11, 1.03, 0.87, 0.86, NA),
  upper = c(1.94, 1.75, 1.63, 1.39, 1.38, NA),
  p     = c("<.001", ".005", ".03", ".41", ".49", ""),
  crude_risk = c(14.9, 10.9, 7.9, 5.3, 4.2, 3.6)) |>      # unadjusted mortality, %
  mutate(text = ifelse(is.na(lower), "1 (reference)",
                       sprintf("%.2f (%.2f to %.2f)", or, lower, upper)))
# Crude odds ratio, 0 versus 5 risk factors, quoted in the text below the figure
odds <- function(p) p / (1 - p)            # takes a probability, returns the odds
crude_or <- odds(canto$crude_risk[1] / 100) / odds(canto$crude_risk[6] / 100)

ggplot(canto, aes(or, factor(factors, levels = 5:0))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lower, xmax = upper), colour = "#0072B2", na.rm = TRUE) +
  geom_point(size = 3, colour = "#0072B2") +
  geom_text(aes(x = 2.1, label = text), hjust = 0, size = 4) +
  geom_text(aes(x = 3.35, label = p), hjust = 0, size = 4) +
  annotate("text", x = c(2.1, 3.35), y = 6.7, hjust = 0, size = 4, fontface = "bold",
           label = c("OR (95% CI)", "P value")) +
  scale_x_log10(breaks = c(0.75, 1, 1.5, 2)) +
  coord_cartesian(xlim = c(0.8, 3.8), ylim = c(1, 6.8), clip = "off") +
  labs(x = "Adjusted odds ratio (log scale)", y = "Number of risk factors") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())


## -----------------------------------------------------------------------------
#| label: fig-selection-immortal
#| fig-cap: "Excluded immortal time, a selection bias. Follow-up of the treated patient starts at the first prescription, but follow-up of the untreated patient starts at diagnosis."
#| fig-alt: "Two timelines. The treated patient has a dashed line from diagnosis to first prescription, labelled excluded immortal time, and then a solid bar until the event. The untreated patient has a solid bar from diagnosis to the event."
#| fig-width: 9
#| fig-height: 3.6
#| code-fold: true
bars <- tibble(patient = c(2, 1), start = c(4, 0), end = c(6.5, 3.2),
               group = c("Treated", "Untreated"))
ggplot(bars) +
  geom_rect(aes(xmin = start, xmax = end, ymin = patient - 0.14, ymax = patient + 0.14,
                fill = group), colour = "grey30") +
  annotate("segment", x = 0, xend = 4, y = 2, yend = 2, linetype = "dashed", linewidth = 0.9) +
  annotate("segment", x = 0.05, xend = 3.95, y = 2.3, yend = 2.3, colour = "#B34700",
           arrow = arrow(ends = "both", length = unit(0.2, "cm"))) +
  annotate("text", x = 2, y = 2.47, label = "Excluded immortal time", colour = "#B34700", size = 4.2) +
  annotate("point", x = c(0, 0, 4), y = c(2, 1, 2), size = 3) +
  annotate("point", x = c(6.5, 3.2), y = c(2, 1), size = 4, shape = 4, stroke = 1.5) +
  annotate("text", x = c(0, 4, 6.5, 0, 3.2), y = c(1.68, 1.68, 1.68, 0.68, 0.68), size = 3.7,
           lineheight = 0.9,
           label = c("Diagnosis", "First prescription\n(follow-up starts)", "Event",
                     "Diagnosis\n(follow-up starts)", "Event")) +
  scale_y_continuous(breaks = c(1, 2), labels = c("Untreated", "Treated"), limits = c(0.45, 2.6)) +
  scale_x_continuous(expand = expansion(add = 0.8)) +
  scale_fill_manual(values = c(Treated = "#0072B2", Untreated = "white")) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none", panel.grid = element_blank(), axis.text.x = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-selection-immortal
#| tbl-cap: "Rate ratio for a simulated drug with no effect, according to the wait between diagnosis and first prescription. Rates are per 100 person-years."
set.seed(2021)
# immortal_sim(): takes the wait before the prescription, in years.
# Returns the event rates and the rate ratios with the two ways of handling the wait.
immortal_sim <- function(wait, n = 200000, rate = 0.1, follow_up = 5) {
  tibble(event_time = rexp(n, rate),                     # the drug plays no role
         planned = rbinom(n, 1, 0.5) == 1) |>            # would receive the drug
    mutate(treated = planned & event_time > wait,        # must survive the wait
           time = pmin(event_time, follow_up),
           event = event_time <= follow_up) |>
    summarise(
      rate_treated  = sum(event[treated]) / sum(time[treated] - wait),
      rate_excluded = sum(event[!treated]) / sum(time[!treated]),
      rate_correct  = sum(event[!treated]) / (sum(time[!treated]) + wait * sum(treated))) |>
    mutate(wait = wait, rr_excluded = rate_treated / rate_excluded,
           rr_correct = rate_treated / rate_correct)
}
immortal <- map(c(0.5, 1, 2), immortal_sim) |> list_rbind()

immortal |>
  transmute(`Wait (years)` = wait,
            `Rate, treated` = sprintf("%.1f", 100 * rate_treated),
            `Rate, untreated, wait excluded` = sprintf("%.1f", 100 * rate_excluded),
            `Rate ratio, wait excluded` = sprintf("%.2f", rr_excluded),
            `Rate, untreated, wait included` = sprintf("%.1f", 100 * rate_correct),
            `Rate ratio, wait included` = sprintf("%.2f", rr_correct)) |>
  kable(align = "rrrrrr")

