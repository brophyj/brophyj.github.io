# R code for chapter: 07-causal-inference.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-causal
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
#| label: packages-causal
#| message: false
library(dplyr)       # data manipulation
library(tidyr)       # pivot_wider()
library(ggplot2)     # figures
library(dagitty)     # paths, d-separation rules and adjustment sets
library(ggdag)       # drawing of DAGs
library(patchwork)   # several plots side by side
library(lavaan)      # structural equation models
library(broom)       # tidy(), regression results as a table
library(knitr)       # kable() tables


## -----------------------------------------------------------------------------
#| label: fig-causal-fingers
#| fig-cap: "Association without causation, hypothetical numbers. Yellow fingers are associated with lung cancer in the whole population, but not among smokers or among non-smokers."
#| fig-alt: "Bar chart with three pairs of bars. For everyone, the risk of lung cancer is 8.3 percent with yellow fingers and 2.7 percent without. Among smokers it is 10 percent in both groups and among non-smokers 1 percent in both groups."
#| fig-width: 8
#| fig-height: 4
#| code-fold: true
fingers <- tibble(
  smoker = c("Smokers", "Smokers", "Non-smokers", "Non-smokers"),
  yellow = c("Yellow fingers", "No yellow fingers", "Yellow fingers", "No yellow fingers"),
  share  = c(0.3 * 0.5, 0.3 * 0.5, 0.7 * 0.05, 0.7 * 0.95),  # 30% smoke, 50% or 5% have yellow fingers
  risk   = c(0.10, 0.10, 0.01, 0.01))                        # risk depends on smoking only
everyone <- fingers |>
  summarise(risk = weighted.mean(risk, share), .by = yellow) |>
  mutate(smoker = "Everyone")

bind_rows(everyone, fingers) |>
  mutate(smoker = factor(smoker, levels = c("Everyone", "Smokers", "Non-smokers"))) |>
  ggplot(aes(smoker, 100 * risk, fill = yellow)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", 100 * risk)),
            position = position_dodge(width = 0.8), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("Yellow fingers" = "#E69F00", "No yellow fingers" = "#0072B2")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Risk of lung cancer (%)", fill = NULL) +
  theme(legend.position = "top", panel.grid.major.x = element_blank())


## -----------------------------------------------------------------------------
#| label: tbl-causal-gender
#| tbl-cap: "Recovery with and without a drug, by gender. Data from Pearl and colleagues."
counts <- tibble(
  stratum   = c("first", "second", "first", "second"),
  column    = c("left", "left", "right", "right"),
  recovered = c(81, 192, 234, 55),
  total     = c(87, 263, 270, 80))

# recovery_table(): takes the names of the two rows (strata) and of the two columns (treatments).
# Returns the counts above as a table with percentages and a combined row.
# Needed because we will show the same numbers twice, with different names.
recovery_table <- function(rows, columns) {
  combined <- counts |>
    summarise(recovered = sum(recovered), total = sum(total), .by = column) |>
    mutate(stratum = "all")
  bind_rows(counts, combined) |>
    mutate(cell = sprintf("%d of %d recovered (%.0f%%)", as.integer(recovered),
                          as.integer(total), 100 * recovered / total)) |>
    select(stratum, column, cell) |>
    pivot_wider(names_from = column, values_from = cell) |>
    mutate(stratum = c(rows, "Combined")) |>
    kable(col.names = c("", columns))
}
recovery_table(c("Men", "Women"), c("Drug (exposed)", "No drug (not exposed)"))


## -----------------------------------------------------------------------------
#| label: tbl-causal-bp
#| tbl-cap: "Recovery with and without a drug, by blood pressure (BP) after treatment. The counts are those of the previous table with the names of the two treatment columns exchanged."
recovery_table(c("Low BP", "High BP"), c("No drug (not exposed)", "Drug (exposed)"))


## -----------------------------------------------------------------------------
#| label: tbl-causal-bell
#| tbl-cap: "Two coins and a bell. The four results are equally likely."
bell <- expand_grid(coin1 = c(1, 0), coin2 = c(1, 0)) |>
  mutate(rings = pmax(coin1, coin2))                     # 1 if at least one coin shows heads
rang <- filter(bell, rings == 1)                         # conditioning on the bell
cor_all  <- cor(bell$coin1, bell$coin2)
cor_rang <- cor(rang$coin1, rang$coin2)

bell |>
  transmute(`Coin 1` = ifelse(coin1 == 1, "heads", "tails"),
            `Coin 2` = ifelse(coin2 == 1, "heads", "tails"),
            `Bell`   = ifelse(rings == 1, "rings", "silent"),
            `Used for all tosses` = "yes",
            `Used if conditioning on the bell` = ifelse(rings == 1, "yes", "no")) |>
  kable()


## -----------------------------------------------------------------------------
#| label: causal-dag-function
#| code-fold: true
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
#| label: fig-causal-bell
#| fig-cap: "Collider stratification bias. a) The two coins are independent. b) Among the tosses when the bell rang (square), they are associated (dashed line)."
#| fig-alt: "Two causal diagrams with the same arrows, coin 1 to bell and coin 2 to bell. In b, the bell is in a square and a dashed curve joins the two coins."
#| fig-width: 10
#| fig-height: 2.4
#| out-width: "100%"
bell_dag <- dagify(B ~ C1 + C2,
                   coords = list(x = c(C1 = 1, B = 2, C2 = 3), y = c(C1 = 1, B = 1, C2 = 1)))
bell_names <- c(C1 = "Coin 1", B = "Bell rings", C2 = "Coin 2")
plot_dag(bell_dag, paste0("a) No conditioning\ncorrelation ", cor_all), bell_names) +
  plot_dag(bell_dag, paste0("b) Conditioning on the bell\ncorrelation ", cor_rang), bell_names,
           given = "B", spurious = c("C1", "C2"), curvature = -0.18)


## -----------------------------------------------------------------------------
#| label: fig-causal-visits
#| fig-cap: "Income and blood pressure (BP) both lead to medical visits but are not associated in the population."
#| fig-alt: "Causal diagram with an arrow from BP to medical visit and an arrow from income to medical visit. There is no arrow between BP and income."
#| fig-width: 6
#| fig-height: 3.4
#| out-width: "60%"
visit_dag <- dagify(V ~ I + BP,
                    coords = list(x = c(I = 1, V = 2, BP = 3), y = c(I = 2, V = 1, BP = 2)))
plot_dag(visit_dag, "Income, BP and medical visits",
         c(I = "Income", V = "Medical visit", BP = "Blood pressure"), above = c("I", "BP"))


## -----------------------------------------------------------------------------
#| label: fig-causal-population
#| fig-cap: "Income and BP in the whole simulated population. The line is the linear regression line."
#| fig-alt: "Scatter plot of BP against income for 5,000 people. The points form a round cloud and the regression line is almost flat."
#| fig-width: 7
#| fig-height: 4.5
set.seed(123)
n <- 5000
population <- tibble(
  income = rnorm(n),
  bp     = rnorm(n),                                        # drawn without using income
  p_visit = plogis(-2 + 2 * income + 2 * bp),               # plogis() turns log odds into a probability
  visit  = rbinom(n, 1, p_visit))                           # 1 = saw the doctor
visitors <- filter(population, visit == 1)

ggplot(population, aes(income, bp)) +
  geom_point(alpha = 0.25, colour = "grey40", size = 1) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#0072B2") +
  labs(x = "Income (SD from the mean)", y = "BP (SD from the mean)",
       subtitle = sprintf("n = %d, correlation %.2f", nrow(population),
                          cor(population$income, population$bp)))


## -----------------------------------------------------------------------------
#| label: fig-causal-visitors
#| fig-cap: "The same simulated people, by medical visit. The regression line is for the visitors only."
#| fig-alt: "Scatter plot of BP against income. Those who had a visit are orange and lie towards the upper right. The regression line through the orange points slopes downward."
#| fig-width: 7
#| fig-height: 4.8
ggplot(population, aes(income, bp)) +
  geom_point(aes(colour = factor(visit, labels = c("No visit", "Visit"))), alpha = 0.4, size = 1) +
  geom_smooth(data = visitors, method = "lm", formula = y ~ x, colour = "black") +
  scale_colour_manual(values = c("No visit" = "#56B4E9", "Visit" = "#D55E00")) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  labs(x = "Income (SD from the mean)", y = "BP (SD from the mean)", colour = NULL,
       subtitle = sprintf("Visitors only, n = %d, correlation %.2f", nrow(visitors),
                          cor(visitors$income, visitors$bp))) +
  theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: fig-causal-example
#| fig-cap: "The same counts, two causal structures. a) C is gender, a confounder. b) C is the blood pressure after treatment, a mediator."
#| fig-alt: "Two causal diagrams, each with an arrow from X, the drug, to Y, recovery. In a, gender points to both X and Y. In b, X points to blood pressure, which points to Y."
#| fig-width: 10
#| fig-height: 3.8
#| out-width: "100%"
triangle <- list(x = c(X = 1, C = 2, Y = 3), y = c(X = 1, C = 2, Y = 1))
gender_dag <- dagify(X ~ C, Y ~ X + C, coords = triangle)
bp_dag     <- dagify(C ~ X, Y ~ X + C, coords = triangle)

plot_dag(gender_dag, "a) Gender (C) is a confounder",
         c(X = "Drug", C = "Gender", Y = "Recovery"), above = "C") +
  plot_dag(bp_dag, "b) BP (C) is in the causal pathway",
           c(X = "Drug", C = "BP after treatment", Y = "Recovery"), above = "C")


## -----------------------------------------------------------------------------
#| label: tbl-causal-weights
#| tbl-cap: "Standardization over gender in study (a). The standardized recovery is the sum of the two products."
risks <- counts |>
  mutate(p = recovered / total) |>
  mutate(weight = sum(total) / 700, .by = stratum) |>       # share of the stratum among all 700 people
  mutate(product = p * weight)
stand <- risks |>
  summarise(v = sum(weight^2 * p * (1 - p) / total), p = sum(product), .by = column)

risks |>
  transmute(Treatment = ifelse(column == "left", "Drug", "No drug"),
            Gender = ifelse(stratum == "first", "Men", "Women"),
            Recovery = sprintf("%.4f", p), Weight = sprintf("%.2f", weight),
            Product = sprintf("%.4f", product),
            `Standardized recovery` = c("", sprintf("%.4f", stand$p[1]), "", sprintf("%.4f", stand$p[2]))) |>
  kable(align = "llrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-causal-answer
#| tbl-cap: "Difference in recovery, drug minus no drug, in percentage points (95% CI). The answer supported by each DAG is in bold."
crude <- counts |>
  summarise(p = sum(recovered) / sum(total), n = sum(total), .by = column) |>
  mutate(v = p * (1 - p) / n)                               # variance of a proportion

# difference(): takes the recovery p and its variance v in the left and right columns, and a sign
# (+1 for left minus right, -1 for right minus left). Returns the difference with its 95% CI.
difference <- function(d, sign) {
  est <- 100 * sign * (d$p[1] - d$p[2])
  se  <- 100 * sqrt(sum(d$v))
  sprintf("%+.1f (%.1f to %.1f)", est, est - 1.96 * se, est + 1.96 * se)
}
bold <- function(x) paste0("**", x, "**")                   # takes text, returns it in bold

tibble(Study = c("a) Gender, a confounder", "b) BP, a mediator"),
       `Combined (crude)` = c(difference(crude, 1), bold(difference(crude, -1))),
       `Standardized over C` = c(bold(difference(stand, 1)), difference(stand, -1))) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: fig-causal-ex1
#| fig-cap: "Interpreting a simple DAG."
#| fig-alt: "Causal diagram. X and U both point to Y, and Y points to Z."
#| fig-width: 6
#| fig-height: 2.6
#| out-width: "60%"
simple <- dagify(Y ~ X + U, Z ~ Y,
                 coords = list(x = c(X = 1, U = 1, Y = 2, Z = 3),
                               y = c(X = 2, U = 1, Y = 1.5, Z = 1.5)))
plot_dag(simple, "Simple DAG")


## -----------------------------------------------------------------------------
#| label: tbl-causal-implications
#| tbl-cap: "The 10 statistical implications of the simple DAG, according to the d-separation rules."
# associated(): takes a DAG, two variables and the variable conditioned on ("nothing" if none).
# Returns whether the DAG allows an association between the two variables.
associated <- function(dag, a, b, given) {
  z <- if (given == "nothing") list() else given
  ifelse(dconnected(dag, a, b, z), "Can be associated", "Independent")
}
tribble(~a,  ~b,  ~given,
        "X", "Y", "nothing",
        "U", "Y", "nothing",
        "Y", "Z", "nothing",
        "X", "Z", "nothing",
        "U", "Z", "nothing",
        "X", "U", "nothing",
        "X", "U", "Y",
        "X", "U", "Z",
        "X", "Z", "Y",
        "U", "Z", "Y") |>
  rowwise() |>
  mutate(answer = associated(simple, a, b, given)) |>
  ungroup() |>
  transmute(Number = 7:16, Variables = paste(a, "and", b), `Conditional on` = given, Answer = answer) |>
  kable(align = "rlll")


## -----------------------------------------------------------------------------
#| label: causal-implied
impliedConditionalIndependencies(simple)


## -----------------------------------------------------------------------------
#| label: fig-causal-complex
#| fig-cap: "A more complex DAG. X is the exposure and Y1 the outcome."
#| fig-alt: "Causal diagram with seven variables and 15 arrows. Z0 points to Y0, Z1, P, X and Y1. Z1 points to P, X and Y1. Y0 points to P and X. P points to X and Y1. U points to Y0 and Y1. X points to Y1."
#| fig-width: 8
#| fig-height: 6
complex_dag <- dagify(Y1 ~ X + Z1 + Z0 + U + P,
                      Y0 ~ Z0 + U,
                      X  ~ Y0 + Z1 + Z0 + P,
                      Z1 ~ Z0,
                      P  ~ Y0 + Z1 + Z0,
                      exposure = "X", outcome = "Y1",
                      coords = list(x = c(Z0 = 1, Z1 = 3.2, Y0 = 1.9, P = 2.9, X = 4.4, U = 3.4, Y1 = 6),
                                    y = c(Z0 = 3, Z1 = 5.4, Y0 = 1.2, P = 3.9, X = 2.1, U = 0, Y1 = 3)))
plot_dag(complex_dag, "")


## -----------------------------------------------------------------------------
#| label: tbl-causal-paths
#| tbl-cap: "Paths from X to Y1 in the complex DAG, with nothing conditioned on."
g <- paths(complex_dag, "X", "Y1")                       # $paths, the paths, and $open, TRUE if open
all_paths <- tibble(path = g$paths, open = g$open) |>
  mutate(backdoor = startsWith(path, "X <-"))        # the first arrow points into X
n_backdoor <- sum(all_paths$backdoor)
n_open     <- sum(all_paths$backdoor & all_paths$open)

# arrows(): takes paths written by dagitty with <- and ->. Returns them with real arrow symbols
# (HTML codes), only to make the tables easier to read.
arrows <- function(x) gsub("<-", "&larr;", gsub("->", "&rarr;", x))

all_paths |>
  summarise(Paths = n(), Example = path[which.min(nchar(path))], .by = c(backdoor, open)) |>
  arrange(backdoor, desc(open)) |>
  transmute(`Type of path` = ifelse(backdoor, "Backdoor (spurious)", "Causal"),
            Status = ifelse(open, "Open", "Closed by a collider"), Paths,
            Example = arrows(Example)) |>
  kable(align = "llrl")


## -----------------------------------------------------------------------------
#| label: tbl-causal-sets
#| tbl-cap: "Open backdoor paths from X to Y1 after adjustment."
# open_backdoors(): takes a DAG and the variables adjusted for. Returns the open backdoor paths.
open_backdoors <- function(dag, given) {
  g <- paths(dag, "X", "Y1", given)
  g$paths[g$open & startsWith(g$paths, "X <-")]
}
minimal <- adjustmentSets(complex_dag, "X", "Y1", type = "minimal")
sets <- c(lapply(minimal, as.character), list(c("P", "Z0", "Z1")))
left_open <- lapply(sets, function(s) open_backdoors(complex_dag, s))

tibble(`Adjusted for` = sapply(sets, paste, collapse = ", "),
       `Minimal sufficient set?` = c(rep("Yes", length(minimal)), "No"),
       `Backdoor paths still open` = lengths(left_open)) |>
  kable(align = "llr")


## -----------------------------------------------------------------------------
#| label: fig-causal-tri
#| fig-cap: "Three causal diagrams without confounding, as long as we do not condition on C."
#| fig-alt: "Three causal diagrams, each with an arrow from X to Y. In example 1, Y and U1 point to C and U1 points to X. In example 2, X and U2 point to C and U2 points to Y. In example 3, X, U1 and U2 point to C, U1 points to X and U2 points to Y."
#| fig-width: 10
#| fig-height: 4.2
#| out-width: "100%"
square <- list(x = c(X = 1, Y = 3, C = 2, U1 = 1, U2 = 3),
               y = c(X = 1, Y = 1, C = 2, U1 = 3, U2 = 3))
ex1 <- dagify(Y ~ X, C ~ Y + U1, X ~ U1, coords = square)
ex2 <- dagify(Y ~ X + U2, C ~ X + U2, coords = square)
ex3 <- dagify(Y ~ X + U2, C ~ X + U1 + U2, X ~ U1, coords = square)

plot_dag(ex1, "Ex 1") + plot_dag(ex2, "Ex 2") + plot_dag(ex3, "Ex 3")


## -----------------------------------------------------------------------------
#| label: tbl-causal-tri
#| tbl-cap: "Effect of X on Y (true value 0.8) in the three examples, without and with adjustment for C."
set.seed(2021)
N  <- 200000
e  <- function() rnorm(N)                            # own random variation of each variable
U1 <- e() ; U2 <- e()
x  <- U1 + e()                                       # X in Ex 1 and Ex 3, caused by U1
d1 <- tibble(X = x, Y = 0.8 * X + e(), C = 0.5 * Y + 0.5 * U1 + e())
d2 <- tibble(X = e(), Y = 0.8 * X + U2 + e(), C = 0.5 * X + 0.5 * U2 + e())
d3 <- tibble(X = x, Y = 0.8 * X + U2 + e(), C = 0.5 * X + 0.5 * U1 + 0.5 * U2 + e())

# check_example(): takes a name, a DAG and its data. Returns one row with the non-causal paths
# opened by adjustment for C, and the coefficient of X without and with C in the model.
check_example <- function(name, dag, d) {
  g <- paths(dag, "X", "Y", "C")
  opened <- setdiff(g$paths[g$open], "X -> Y")
  tibble(Example = name,
         `Without C` = sprintf("%.2f", coef(lm(Y ~ X, data = d))["X"]),
         `With C`    = sprintf("%.2f", coef(lm(Y ~ X + C, data = d))["X"]),
         `Non-causal paths opened by C` =
           arrows(paste(opened, collapse = " and ")))
}
tri <- bind_rows(check_example("Ex 1", ex1, d1), check_example("Ex 2", ex2, d2),
                 check_example("Ex 3", ex3, d3))
kable(tri, align = "lrrl")


## -----------------------------------------------------------------------------
#| label: tbl-causal-sem
#| tbl-cap: "Structural equation model fitted to 1,000 simulated people, with the variables U1 and U2 included."
true_model <- "X ~ 1*U1
               Y ~ 0.8*X + 1*U2
               C ~ 1*U1 + 0.5*U2 + 0.5*X"       # numbers = true effects, used to create the data
fitted_model <- "X ~ U1
                 Y ~ X + U2
                 C ~ U1 + U2 + X
                 Y ~~ 0*C"                      # no unexplained covariance

set.seed(12345)
study <- simulateData(true_model, sample.nobs = 1000)
sem_fit <- sem(fitted_model, data = study)

sem_table <- parameterEstimates(sem_fit) |>
  filter(op == "~") |>                          # keep the arrows, drop the variances
  mutate(true = c(1, 0.8, 1, 1, 0.5, 0.5))
sem_x <- filter(sem_table, lhs == "Y", rhs == "X")

sem_table |>
  transmute(Arrow = paste(rhs, "&rarr;", lhs), `True effect` = true,
            Estimate = sprintf("%.2f", est),
            `95% CI` = sprintf("%.2f to %.2f", ci.lower, ci.upper)) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: tbl-causal-lm
#| tbl-cap: "Linear regression of Y in the same 1,000 people, with and without C. The true effect of X is 0.8."
fit_x  <- lm(Y ~ X, data = study)
fit_xc <- lm(Y ~ X + C, data = study)
lm_table <- bind_rows(`Y ~ X` = tidy(fit_x, conf.int = TRUE),
                      `Y ~ X + C` = tidy(fit_xc, conf.int = TRUE), .id = "Model") |>
  filter(term != "(Intercept)")
b_x  <- coef(fit_x)["X"]
b_xc <- coef(fit_xc)["X"]

lm_table |>
  transmute(Model, Variable = term, Estimate = sprintf("%.2f", estimate),
            `95% CI` = sprintf("%.2f to %.2f", conf.low, conf.high),
            `P value` = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))) |>
  kable(align = "llrrr")


## -----------------------------------------------------------------------------
#| label: tbl-causal-exact
#| tbl-cap: "Coefficient of X in the model Y ~ X + C in an infinitely large study, by the strength of the arrow from X to C. The true effect is 0.8."
#| code-fold: true
# large_sample(): takes the effect of X on C. Returns the coefficient of X in Y ~ X + C.
# Each variable is written as a sum of five independent parts with variance 1, U1, U2 and the
# own variation of X, Y and C. Their covariances then give the regression coefficients exactly.
large_sample <- function(x_to_c) {
  X <- c(1, 0, 1, 0, 0)                                     # U1 + own variation
  Y <- 0.8 * X + c(0, 1, 0, 1, 0)                           # 0.8 X + U2 + own variation
  C <- x_to_c * X + c(1, 0.5, 0, 0, 1)                      # x_to_c X + U1 + 0.5 U2 + own variation
  predictors <- cbind(X, C)
  solve(crossprod(predictors), crossprod(predictors, Y))[1] # least squares, coefficient of X
}
exact <- tibble(x_to_c = c(0, 0.5), b = sapply(x_to_c, large_sample))

exact |>
  transmute(`Effect of X on C` = c("0 (no arrow)", "0.5 (as in the study of 1,000 people)"),
            `Coefficient of X` = sprintf("%.2f", b),
            `Difference from the truth` = sprintf("%.0f%%", 100 * (b / 0.8 - 1))) |>
  kable(align = "lrr")

