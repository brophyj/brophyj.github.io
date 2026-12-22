# R code for chapter: 01-introduction.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-intro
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
#| label: packages-intro
#| message: false
library(ggplot2)     # figures
library(knitr)       # kable() tables


## -----------------------------------------------------------------------------
#| label: tbl-intro-birthday
#| tbl-cap: "Probability of a shared birthday in groups of three sizes, if birthdays are independent and all 365 days are equally likely."
# birthday() takes n, the number of people in a group (23 if nothing is given).
# It returns the probability that at least 2 of them share a birthday.
# 0:(n - 1) is the list 0, 1, 2, up to n - 1, so the formula is calculated for all people at once.
# Needed to see how the formula above becomes code. prod() multiplies all its elements.
birthday <- function(n = 23) {
  1 - prod(1 - (0:(n - 1)) / 365)   # i = 0 is the 1st person, a factor of 1
}
# percent() takes a probability and returns it as text, such as 50.7%.
# In sprintf(), %.1f means a number with 1 decimal, and %% means a percent sign.
percent <- function(p) sprintf("%.1f%%", 100 * p)

n <- c(22, 23, 60)
# choose(n, 2) is the number of pairs in a group of n people
# sapply(n, birthday) repeats birthday() for each value of n
data.frame(n     = n,
           pairs = format(choose(n, 2), big.mark = ","),
           you   = percent(1 - (364/365)^(n - 1)),
           any   = percent(sapply(n, birthday)),
           R     = percent(sapply(n, pbirthday))) |>
  kable(align = "rrrrr",
        col.names = c("People in the group", "Number of pairs", "Someone shares your birthday",
                      "Any two share a birthday, `birthday()`", "Any two share a birthday, `pbirthday()`"))


## -----------------------------------------------------------------------------
#| label: fig-intro-birthday
#| fig-cap: "Probability of a shared birthday as a function of the size of the group. The dotted lines mark the smallest group, 23 people, where a match between any two people is more likely than not."
#| fig-alt: "Two curves for groups of 1 to 100 people. The probability that any two people share a birthday rises steeply, passes 50 percent at 23 people and is close to 100 percent at 60. The probability that someone shares your birthday rises slowly to 24 percent at 100 people."
#| fig-width: 8
#| fig-height: 4.5
p <- data.frame(n = 1:100)
p$any <- sapply(p$n, birthday)          # a match between any two people
p$you <- 1 - (364/365)^(p$n - 1)        # a match with you

ggplot(p, aes(x = n)) +
  geom_line(aes(y = any), colour = "#0072B2", linewidth = 1) +
  geom_line(aes(y = you), colour = "#D55E00", linewidth = 1) +
  annotate("segment", x = c(0, 23), y = c(0.5, 0.5), xend = c(23, 23), yend = c(0.5, 0),
           linetype = "dotted") +
  annotate("text", x = 47, y = 0.82, label = "Any two people\nshare a birthday", colour = "#0072B2", hjust = 0) +
  annotate("text", x = 62, y = 0.28, label = "Someone shares your birthday", colour = "#D55E00", hjust = 0.5) +
  scale_x_continuous(breaks = c(0, 23, 40, 60, 80, 100)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Number of people in the group", y = "Probability")


## -----------------------------------------------------------------------------
#| label: binomial-intro
binom.test(37100, 53000, p = 0.32)


## -----------------------------------------------------------------------------
#| label: tbl-intro-voters
#| tbl-cap: "Black applicants among 53,000 voter applications on hold in Georgia in October 2018, about 37,100 observed, compared with the number expected by chance under two reference proportions."
on_hold  <- 53000
observed <- 0.70 * on_hold
p0 <- c(0.32, 0.30)      # the two reference proportions
expected <- on_hold * p0
se       <- sqrt(on_hold * p0 * (1 - p0))    # binomial standard error
p_value  <- sapply(p0, function(p) binom.test(observed, on_hold, p)$p.value)

data.frame(ref      = c("Black share of the population, 32%", "Black share of active registered voters, 30%"),
           expected = format(expected, big.mark = ","),
           se       = round(se),
           z        = round((observed - expected) / se),
           p        = ifelse(p_value < 0.0001, "< 0.0001", sprintf("%.4f", p_value))) |>
  kable(align = "lrrrr",
        col.names = c("Reference proportion", "Expected number", "Standard error",
                      "Observed minus expected, in standard errors", "*P* value"))

