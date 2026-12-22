# R code for chapter: 04-measures-of-association.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-meas
#| message: false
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
library(knitr)     # kable() prints labelled tables
library(tidyverse) # specifically dplyr and ggplot2
library(survival)  # survfit() gives the Kaplan-Meier estimate
library(epiR)
library(epibasix)
# epitools is optional. TRUE if it is installed, and the chapter also runs without it.
has_epitools <- requireNamespace("epitools", quietly = TRUE)

# fmt() takes a number x and a number of decimals d, and returns text with exactly
# d decimals. It is needed so that tables and text show the same rounded values.
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)
# fmt_ci() takes the two confidence limits and returns the text "lower to upper"
fmt_ci <- function(lower, upper, d = 2) paste(fmt(lower, d), "to", fmt(upper, d))


## -----------------------------------------------------------------------------
#| label: meas-onesample-test
# one sample chi sq test
x <- c(60, 40)
one_sample <- chisq.test(x, p = c(.8, .2))
one_sample


## -----------------------------------------------------------------------------
#| label: meas-tea
Tea <- matrix(c(4, 0, 0, 4), nrow = 2,
      dimnames = list(Guess = c("Milk", "Tea"), Truth = c("Milk", "Tea")))
tea_test <- fisher.test(Tea, alternative = "greater")
Tea
tea_test
# more precise p value
tea_test$p.value
# by hand, 1 correct choice among all the ways of choosing 4 cups from 8
1 / choose(8, 4)


## -----------------------------------------------------------------------------
#| label: tbl-meas-gender
#| tbl-cap: "Number of patients by gender and vital status at last follow-up"
heart <- read.csv("data/heart.csv", header = TRUE)
# create gender factor variable
heart$gender <- factor(heart$gender, levels = c(0, 1), labels = c("men", "women"))
# str(heart)   # the names and types of all the variables
# Create a 2-way contingency table of gender vs outcome
tab <- table(heart$gender, heart$fstat)
kable(addmargins(tab, FUN = list(Total = sum), quiet = TRUE))


## -----------------------------------------------------------------------------
#| label: fig-meas-gender
#| fig-cap: "Number of patients alive and dead at last follow-up, by gender"
#| fig-alt: "Side-by-side bars. Men, 189 alive and 111 dead. Women, 96 alive and 104 dead."
#| fig-width: 6
#| fig-height: 3.8
status_colours <- c(alive = "#56B4E9", dead = "#D55E00")   # colour-blind safe
# Create side-by-side barchart outcome and gender
ggplot(heart, aes(x = gender, fill = fstat)) +
  geom_bar(position = "dodge") +  # position = "dodge", to have a side-by-side (i.e. not stacked) barchart
  scale_fill_manual(values = status_colours) +
  labs(x = NULL, y = "Number of patients", fill = "Status") +
  theme_bw()


## -----------------------------------------------------------------------------
#| label: tbl-meas-prop
#| tbl-cap: "Two ways of turning the same counts into percentages"
by_row <- 100 * prop.table(tab, 1)   # each row (gender) sums to 100%
by_col <- 100 * prop.table(tab, 2)   # each column (vital status) sums to 100%
# rowSums(tab); colSums(tab)         # the margins, already shown in the previous table
cbind(by_row, by_col) |>
  round(1) |>
  kable(col.names = c("Gender", "Alive, % of gender", "Dead, % of gender",
                      "% of those alive", "% of those dead"))


## -----------------------------------------------------------------------------
#| label: meas-gender-tests
# statistical testing
chi_gender <- chisq.test(tab)
fisher_gender <- fisher.test(tab)
chi_gender
fisher_gender


## -----------------------------------------------------------------------------
#| label: tbl-meas-age
#| tbl-cap: "Age, follow-up and percentage who died by gender, crude and standardized to the age distribution of the whole sample"
# cut() places each patient in one of four age groups, <65, 65-74, 75-84 and 85+
heart$age_group <- cut(heart$age, c(0, 65, 75, 85, Inf), right = FALSE)
age_share <- prop.table(table(heart$age_group))                            # share of each age group
died_by_age <- tapply(heart$fstat == "dead", list(heart$gender, heart$age_group), mean)
died_std <- 100 * drop(died_by_age %*% age_share)                          # weighted average by gender
heart |>
  group_by(gender) |>
  summarise(age = round(mean(age), 1), fu = paste(min(lenfol), "to", max(lenfol)),
            died = round(100 * mean(fstat == "dead"), 1)) |>
  mutate(std = round(died_std, 1)) |>
  kable(align = "lrrrr", col.names = c("Gender", "Mean age (years)", "Follow-up, range (days)",
                                       "Died (%)", "Died, age-standardized (%)"))


## -----------------------------------------------------------------------------
#| label: tbl-meas-cvd
#| tbl-cap: "Vital status by gender, in patients without and with a history of cardiovascular disease (CVD)"
heart |>
  group_by(cvd, gender) |>
  summarise(alive = sum(fstat == "alive"), dead = sum(fstat == "dead"), .groups = "drop") |>
  mutate(pct_dead = round(100 * dead / (alive + dead), 1)) |>
  kable(col.names = c("History of CVD", "Gender", "Alive", "Dead", "Dead (%)"))


## -----------------------------------------------------------------------------
#| label: fig-meas-cvd
#| fig-cap: "Vital status at last follow-up by gender, in patients without and with a history of cardiovascular disease (CVD)"
#| fig-alt: "Two panels of stacked bars. In both panels the share of deaths is larger in women than in men."
#| fig-width: 7
#| fig-height: 3.8
# Plot of vital status by gender, one panel per level of cvd
ggplot(heart, aes(x = gender, fill = fstat)) +
  geom_bar() +
  facet_wrap(~ cvd, labeller = as_labeller(c(no = "No history of CVD", yes = "History of CVD"))) +
  scale_fill_manual(values = status_colours) +
  labs(x = NULL, y = "Number of patients", fill = "Status") +
  theme_bw()


## -----------------------------------------------------------------------------
#| label: fig-meas-af
#| fig-cap: "Attributable fraction in the exposed. AF is the orange area divided by the total of the orange and grey areas."
#| fig-alt: "Two bars side by side. The unexposed bar has height I0 and width 1 minus pE and is white. The exposed bar has height I1 and width pE, grey up to I0 and orange from I0 to I1."
#| fig-width: 6
#| fig-height: 4
#| out-width: "60%"
# draw_fraction() takes the fill colour of the unexposed bar and draws the two bars.
# It is needed twice, white here and grey for the population attributable fraction below.
draw_fraction <- function(fill_unexposed, i0 = 0.5, rr = 1.7, p_e = 0.4) {
  bars <- tibble(xmin = c(0, 1 - p_e, 1 - p_e), xmax = c(1 - p_e, 1, 1),
                 ymin = c(0, 0, i0), ymax = c(i0, i0, i0 * rr),
                 fill = c(fill_unexposed, "grey75", "#D55E00"))
  ggplot(bars) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
              colour = "black") +
    scale_fill_identity() +
    annotate("text", x = 1 - p_e / 2, y = i0 * (1 + rr) / 2, label = "I[1] - I[0]",
             parse = TRUE, size = 5) +
    scale_x_continuous(breaks = c((1 - p_e) / 2, 1 - p_e / 2),
                       labels = expression("Unexposed, " * 1 - p[E], "Exposed, " * p[E])) +
    scale_y_continuous(breaks = c(0, i0, i0 * rr), labels = expression(0, I[0], I[1])) +
    labs(x = "Proportion of the population", y = "Incidence") +
    theme(panel.grid = element_blank())
}
draw_fraction("white")


## -----------------------------------------------------------------------------
#| label: fig-meas-paf
#| fig-cap: "Population attributable fraction. PAF is the orange area divided by the total of the orange and grey areas, which now includes the unexposed."
#| fig-alt: "Two bars side by side. The unexposed bar has height I0 and width 1 minus pE and is grey. The exposed bar has height I1 and width pE, grey up to I0 and orange from I0 to I1."
#| fig-width: 6
#| fig-height: 4
#| out-width: "60%"
draw_fraction("grey75")   # the function written for the previous figure


## -----------------------------------------------------------------------------
#| label: tbl-meas-cohort
#| tbl-cap: "Follow-up of 10 subjects"
# Create small data set
set.seed(1234)
data <- data.frame(
  x   = factor(1:10),
  y   = runif(10, 1, 24),
  cen = factor(c("n","y","n","y","n","n","y","n","y","n"),   # censored, no or yes
               levels = c("n", "y"), labels = c("died", "censored"))
)
data |>
  mutate(y = round(y, 1)) |>
  kable(col.names = c("Subject", "Follow-up (months)", "Status at end of follow-up"))


## -----------------------------------------------------------------------------
#| label: fig-meas-followup
#| fig-cap: "Follow-up time of each subject, ending with a death or with censoring"
#| fig-alt: "Ten horizontal lines, six ending in death and four in censoring. The longest ends at 20.8 months."
#| fig-width: 7
#| fig-height: 4
# plot of follow-up time
ggplot(data, aes(x = y, y = x, colour = cen)) +
  geom_segment(aes(x = 0, xend = y, yend = x), linewidth = 0.8) +
  geom_point(aes(shape = cen), size = 3) +
  scale_colour_manual(values = c(died = "#D55E00", censored = "#0072B2")) +
  scale_shape_manual(values = c(died = 16, censored = 1)) +
  scale_x_continuous(breaks = seq(0, 24, 3), limits = c(0, 24)) +
  labs(x = "Follow-up (months)", y = "Subject", colour = "Status", shape = "Status") +
  theme_bw()


## -----------------------------------------------------------------------------
#| label: tbl-meas-rates
#| tbl-cap: "Incidence rate over the whole follow-up, in the first 12 months and afterwards"
deaths <- sum(data$cen == "died")
months <- sum(data$y)
ir_m   <- deaths / months                               # rate per person-month
deaths_12 <- sum(data$cen == "died" & data$y <= 12)     # deaths in the first 12 months
months_12 <- sum(pmin(data$y, 12))                      # person-months in the first 12 months
ir_12  <- deaths_12 / months_12
ir_after <- (deaths - deaths_12) / (months - months_12) # rate after 12 months
tibble(Period = c("Whole follow-up (21 months)", "First 12 months", "After 12 months"),
       Deaths = c(deaths, deaths_12, deaths - deaths_12),
       `Person-months` = fmt(c(months, months_12, months - months_12), 1),
       `Rate per 100 person-months` = fmt(100 * c(ir_m, ir_12, ir_after), 1),
       `Rate per 100 person-years`  = fmt(1200 * c(ir_m, ir_12, ir_after), 1)) |>
  kable(align = "lrrrr")


## -----------------------------------------------------------------------------
#| label: tbl-meas-cuminc
#| tbl-cap: "Three estimates of the cumulative incidence of death in the 10 subjects"
km <- survfit(Surv(y, cen == "died") ~ 1, data = data)
horizon <- c(12, 18, 21)
# extend = TRUE carries the last value from 20.8 to 21 months
km_ci <- 1 - summary(km, times = horizon, extend = TRUE)$surv
simple_ci <- sapply(horizon, function(t) mean(data$cen == "died" & data$y <= t))
const_ci <- 1 - exp(-ir_m * horizon)
tibble(Months = horizon, simple = fmt(simple_ci), const = fmt(const_ci), km = fmt(km_ci)) |>
  kable(align = "rrrr",
        col.names = c("Months", "Deaths / 10, censoring ignored",
                      "Constant rate (whole follow-up)", "Kaplan-Meier"))


## -----------------------------------------------------------------------------
#| label: tbl-meas-rare
#| tbl-cap: "A rare disease in exposed and unexposed groups"
dt <- data.frame(Yes = c(4000, 30, 7970), No = c(16000, 60, 31940),
                 row.names = c("No. initially at risk", "No. cases", "Person-years at risk"))
kable(dt, col.names = c("", "Exposed", "Unexposed"))


## -----------------------------------------------------------------------------
#| label: tbl-meas-rare-ratios
#| tbl-cap: "Three ratio measures for the same rare disease"
cum_inc    <- (dt[2,1]/dt[1,1]) / (dt[2,2]/dt[1,2])                       # (30/4000) / (60/16000)
rate_ratio <- (dt[2,1]/dt[3,1]) / (dt[2,2]/dt[3,2])                       # (30/7970) / (60/31940)
odds_ratio <- (dt[2,1]/(dt[1,1]-dt[2,1])) / (dt[2,2]/(dt[1,2]-dt[2,2]))   # (30/3970) / (60/15940)
tibble(Measure = c("Cumulative incidence ratio", "Incidence rate ratio", "Incidence odds ratio"),
       Calculation = c("(30/4000) / (60/16000)", "(30/7970) / (60/31940)", "(30/3970) / (60/15940)"),
       Estimate = fmt(c(cum_inc, rate_ratio, odds_ratio), 4)) |>
  kable(align = "llr")


## -----------------------------------------------------------------------------
#| label: tbl-meas-cities
#| tbl-cap: "Cases, numbers at risk and risks by age in two populations"
dat <- data.frame(age = c("<40", "40+", "<40", "40+"), cases = c(20, 100, 40, 80),
                  at_risk = c(100, 200, 400, 200), city = rep(c("Population 1", "Population 2"), each = 2))
dat |>
  mutate(risk = cases / at_risk) |>
  select(city, age, cases, at_risk, risk) |>
  kable(col.names = c("Population", "Age", "Cases", "Number at risk", "Risk"))
crude1 <- sum(dat$cases[1:2]) / sum(dat$at_risk[1:2])   # 120/300
crude2 <- sum(dat$cases[3:4]) / sum(dat$at_risk[3:4])   # 120/600
c(crude1, crude2)   # the crude risks quoted below


## -----------------------------------------------------------------------------
#| label: tbl-meas-std
#| tbl-cap: "Expected cases in two standard populations of 600, and the standardized risk ratios"
# stratum specific risks
risk1 <- dat[1:2, "cases"] / dat[1:2, "at_risk"]
risk2 <- dat[3:4, "cases"] / dat[3:4, "at_risk"]

young <- c(500, 100)  # standard young population
older <- c(100, 500)  # standard older population

# expected cases in each standard population with the risks of each population
exp_y1 <- sum(risk1 * young); exp_y2 <- sum(risk2 * young)
exp_o1 <- sum(risk1 * older); exp_o2 <- sum(risk2 * older)

# adjusted risk ratios, Population 1 to Population 2
rr_std_y <- exp_y1 / exp_y2
rr_std_o <- exp_o1 / exp_o2

tibble(`Standard population` = c("Young (500, 100)", "Older (100, 500)"),
       `Expected cases, Population 1 risks` = c(exp_y1, exp_o1),
       `Expected cases, Population 2 risks` = c(exp_y2, exp_o2),
       `Risk ratio (Population 1 to 2)` = fmt(c(rr_std_y, rr_std_o))) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: meas-std-function
# std.direct() takes the cases (x1, x2) and numbers at risk (y1, y2) by stratum in two
# populations, and the standard population by stratum. It returns the standardized risk
# ratio, population 1 to population 2. It saves repeating the code for each new standard.
std.direct <- function(x1, y1, x2, y2, std.pop) {
  risk1 <- x1 / y1
  risk2 <- x2 / y2
  sum(risk1 * std.pop) / sum(risk2 * std.pop)
}
c(young = std.direct(dat[1:2, 2], dat[1:2, 3], dat[3:4, 2], dat[3:4, 3], young),
  older = std.direct(dat[1:2, 2], dat[1:2, 3], dat[3:4, 2], dat[3:4, 3], older))


## -----------------------------------------------------------------------------
#| label: tbl-meas-paf
#| tbl-cap: "The population attributable fraction of living in Population 1, calculated in three ways"
p_e <- 300 / 900            # proportion of the population that is exposed
p_c <- 120 / 240            # proportion of the cases that are exposed
rr_crude <- crude1 / crude2
rr_adj <- 120 / sum(risk2 * dat$at_risk[1:2])   # observed / expected cases in Population 1
# paf_levin() takes the proportion exposed in the population and a RR, and returns the PAF
# from the population formula. It is used twice, with the crude and with the adjusted RR.
paf_levin <- function(p, rr) p * (rr - 1) / (1 + p * (rr - 1))
paf_values <- c(paf_levin(p_e, rr_crude), paf_levin(p_e, rr_adj), p_c * (rr_adj - 1) / rr_adj)
tibble(Method = c("Population formula with crude RR", "Population formula with adjusted RR",
                  "Case-based formula with adjusted RR"),
       RR = fmt(c(rr_crude, rr_adj, rr_adj)),
       PAF = fmt(paf_values, 3),
       Comment = c("Includes the excess due to age", "Wrong, mixes the two", "Correct, 30/240")) |>
  kable(align = "lrrl")


## -----------------------------------------------------------------------------
#| label: meas-directadj
# preprocessing function arguments to matrices
obs <- matrix(dat$cases, nrow = 2, byrow = TRUE,
  dimnames = list(c("Population 1", "Population 2"), c("<40", "40+")))
tar <- matrix(dat$at_risk, nrow = 2, byrow = TRUE,
  dimnames = list(c("Population 1", "Population 2"), c("<40", "40+")))
std <- matrix(data = young, nrow = 1, byrow = TRUE,
  dimnames = list("", c("<40", "40+")))

ans <- epi.directadj(obs, tar, std, units = 1, conf.level = 0.95)
rr <- ans$adj.strata$est[1] / ans$adj.strata$est[2]
ans


## -----------------------------------------------------------------------------
#| label: tbl-meas-ci
#| tbl-cap: "Risk ratios, Population 1 to Population 2, with 95% confidence intervals"
# rr_ci() takes a RR and the SE of its log, and returns a one-row table with the RR, the SE
# and the 95% limits, so that all the intervals below are calculated in the same way.
rr_ci <- function(method, rr, se) {
  tibble(method = method, rr = rr, se = se,
         lower = exp(log(rr) - 1.96 * se), upper = exp(log(rr) + 1.96 * se))
}
# var_std() takes risks p, numbers at risk n and weights w by stratum, and returns the
# variance of the standardized risk. It is needed once for each population and each assumption.
var_std <- function(p, n, w, type = "binomial") {
  v <- if (type == "binomial") p * (1 - p) / n else p / n
  sum(w^2 * v)
}
w  <- young / sum(young)                        # weights 5/6 and 1/6
n1 <- dat$at_risk[1:2]; n2 <- dat$at_risk[3:4]
R1 <- sum(w * risk1);   R2 <- sum(w * risk2)    # 0.25 and 0.15

se_crude <- sqrt(180 / (120 * 300) + 480 / (120 * 600))
se_binom <- sqrt(var_std(risk1, n1, w) / R1^2 + var_std(risk2, n2, w) / R2^2)
se_pois  <- sqrt(var_std(risk1, n1, w, "poisson") / R1^2 + var_std(risk2, n2, w, "poisson") / R2^2)

ci_tab <- bind_rows(
  rr_ci("Crude", crude1 / crude2, se_crude),
  rr_ci("Standardized (young), binomial variance", R1 / R2, se_binom),
  rr_ci("Standardized (young), Poisson variance", R1 / R2, se_pois))
ci_tab |>
  transmute(method, rr = fmt(rr), se = fmt(se, 3), ci = fmt_ci(lower, upper)) |>
  kable(align = "lrrr", col.names = c("Method", "Risk ratio", "SE (log RR)", "95% CI"))


## -----------------------------------------------------------------------------
#| label: meas-2by2-count
# Remember epi.2by2 needs the table in the right order
# 1st column is events and the 2nd row is the reference group
# previous tab needs to be adjusted accordingly
tab <- tab[c("women", "men"), c("dead", "alive")]
tab

# risk ratio (the odds ratio is given as well)
res_count <- epi.2by2(tab, method = "cohort.count")
res_count


## -----------------------------------------------------------------------------
#| label: meas-2by2-cc
# odds ratio
epi.2by2(tab, method = "case.control")


## -----------------------------------------------------------------------------
#| label: tbl-meas-hand
#| tbl-cap: "Hand calculation of the risk ratio and odds ratio, women to men"
rr_hand <- (tab["women", "dead"] / sum(tab["women", ])) / (tab["men", "dead"] / sum(tab["men", ]))
or_hand <- (tab["women", "dead"] / tab["women", "alive"]) / (tab["men", "dead"] / tab["men", "alive"])
tibble(Measure = c("Risk ratio", "Odds ratio"),
       Calculation = c("(104/200) / (111/300)", "(104/96) / (111/189)"),
       Estimate = fmt(c(rr_hand, or_hand), 3)) |>
  kable(align = "llr")


## -----------------------------------------------------------------------------
#| label: tbl-meas-km5
#| tbl-cap: "Deaths divided by number of patients, and Kaplan-Meier 5-year risk of death, by gender"
km_heart <- survfit(Surv(lenfol, fstat == "dead") ~ gender, data = heart)
km5 <- 100 * (1 - summary(km_heart, times = 5 * 365.25)$surv)      # men, then women
crude_died <- 100 * c(111 / 300, 104 / 200)
tibble(Measure = c("Deaths / patients, any follow-up (%)", "Kaplan-Meier, 5 years (%)"),
       Men = fmt(c(crude_died[1], km5[1]), 1), Women = fmt(c(crude_died[2], km5[2]), 1),
       `Ratio, women to men` = fmt(c(crude_died[2] / crude_died[1], km5[2] / km5[1]))) |>
  kable(align = "lrrr")


## -----------------------------------------------------------------------------
#| label: meas-2by2-time
# Base R - tapply for SUM of people who DIED by GENDER and the SUM of FOLLOW-UP TIME by GENDER
events <- tapply(heart$fstat == "dead", heart$gender, sum)
persontime <- tapply(heart$lenfol, heart$gender, sum) / 365.25   # person-years
# make a 2 by 2 table, remembering to make the unexposed group the 2nd row
tab_gender <- cbind(events, persontime)
tab_gender <- as.table(tab_gender[c("women", "men"), ])
res_time <- epi.2by2(tab_gender, method = "cohort.time")
res_time
# massoc.detail is where epiR stores the estimates, and IRR.strata.wald is the rate ratio.
# Below are the rate ratio with its 95% limits, and the two rates per 100 person-years, quoted below
irr <- res_time$massoc.detail$IRR.strata.wald
rate_w <- 100 * events[["women"]] / persontime[["women"]]
rate_m <- 100 * events[["men"]] / persontime[["men"]]
# irr; rate_w; rate_m


## -----------------------------------------------------------------------------
#| label: tbl-meas-tidy
#| tbl-cap: "Incidence rate ratio, women to men, from the tidyverse table"
# Tidyverse approach
heart_rate <- heart |>
  group_by(gender) |>
  summarise(events = sum(fstat == "dead"), time = sum(lenfol) / 365.25) |>
  arrange(desc(gender)) |>      # women first, men (the reference) in the 2nd row
  select(-gender) |>
  as.matrix() |>
  as.table()
# heart_rate   # the same numbers as tab_gender
res_tidy <- epi.2by2(heart_rate, method = "cohort.time")$massoc.detail$IRR.strata.wald
tibble(est = fmt(res_tidy$est), ci = fmt_ci(res_tidy$lower, res_tidy$upper)) |>
  kable(align = "rr", col.names = c("Incidence rate ratio", "95% CI"))


## -----------------------------------------------------------------------------
#| label: meas-epi2x2
# Using `epi2x2()` in the `epibasix` package
# rows are the exposure (women first) and columns are the outcome (deaths first)
# storage.mode "double" stores the counts as decimal numbers. Without it the products of
# large integer counts overflow and the chi-squared statistic is returned as NA.
tab_num <- unclass(tab)               # a plain matrix instead of a table object
storage.mode(tab_num) <- "double"
res_basix <- epi2x2(tab_num)
summary(res_basix)

# the same function with the table transposed by mistake
res_wrong <- epi2x2(t(tab_num))       # t() exchanges rows and columns
res_wrong$RR                          # not the risk ratio


## -----------------------------------------------------------------------------
#| label: tbl-meas-epitab
#| tbl-cap: "Output of epitab() for the risk ratio, women to men"
# Using `epitab()` in the `epitools` package.
# rows and columns need to be reversed
if (has_epitools) {
  tools_rr  <- epitools::epitab(tab, method = "riskratio", rev = "both")$tab
  tools_or  <- epitools::epitab(tab, method = "oddsratio", rev = "both")$tab
  tools_irr <- epitools::epitab(tab_gender, method = "rateratio", rev = "rows")$tab
  # tools_or; tools_irr   # same layout, summarized in the next table
  kable(tools_rr, digits = 3,
        col.names = c("Gender", "Alive", "Proportion alive", "Dead", "Proportion dead",
                      "Risk ratio", "95% CI, lower", "95% CI, upper", "P value (Fisher)"))
} else {
  kable(data.frame(Note = "The package epitools is not installed."))
}


## -----------------------------------------------------------------------------
#| label: tbl-meas-packages
#| tbl-cap: "Measures of association for death, women to men, from three packages. Estimate (95% CI)"
# est_ci() takes an estimate and its two limits, and returns the text "estimate (lower to upper)"
est_ci <- function(est, lower, upper) paste0(fmt(est), " (", fmt_ci(lower, upper), ")")
epir_rr <- res_count$massoc.detail$RR.strata.wald
epir_or <- res_count$massoc.detail$OR.strata.wald
# row 2 of each epitab() table holds the estimate and its limits
tools_ci <- if (has_epitools) {
  c(est_ci(tools_rr[2, "riskratio"], tools_rr[2, "lower"], tools_rr[2, "upper"]),
    est_ci(tools_or[2, "oddsratio"], tools_or[2, "lower"], tools_or[2, "upper"]),
    est_ci(tools_irr[2, "rateratio"], tools_irr[2, "lower"], tools_irr[2, "upper"]))
} else rep("not installed", 3)
tibble(
  Measure = c("Risk ratio", "Odds ratio", "Incidence rate ratio"),
  epiR = c(est_ci(epir_rr$est, epir_rr$lower, epir_rr$upper),
           est_ci(epir_or$est, epir_or$lower, epir_or$upper),
           est_ci(irr$est, irr$lower, irr$upper)),
  epibasix = c(est_ci(res_basix$RR, res_basix$RR.CIL, res_basix$RR.CIU),
               est_ci(res_basix$OR, res_basix$OR.CIL, res_basix$OR.CIU), "not available"),
  epitools = tools_ci) |>
  kable()

