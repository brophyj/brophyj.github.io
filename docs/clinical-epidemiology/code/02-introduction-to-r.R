# R code for chapter: 02-introduction-to-r.qmd
# From '(Mostly) Clinical Epidemiology with R' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-soft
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
#| label: packages-soft
#| message: false
library(tidyverse)   # dplyr, tidyr, ggplot2, purrr and others
library(broom)       # tidy(), regression results as a table
library(knitr)       # kable() tables


## -----------------------------------------------------------------------------
#| label: install-soft
#| eval: false
## install.packages(c(
##   # data, tables and graphs
##   "tidyverse", "knitr", "rmarkdown", "broom", "patchwork", "scales",
##   "readxl", "haven", "psych",
##   # epidemiology and statistics
##   "epiR", "epibasix", "survival", "sandwich",
##   # causes and biases
##   "dagitty", "ggdag", "lavaan", "ipw", "EValue", "episensr",
##   # maps and data sets
##   "maps", "sf", "terra", "MASS", "dslabs", "HistData", "gapminder"))
## 
## # optional graphs of the next chapter, can be skipped
## install.packages(c("gganimate", "gifski", "leaflet"))
## 
## # used for one comparison in the chapter on measures of association, can be skipped
## install.packages("epitools")


## -----------------------------------------------------------------------------
#| label: create-soft
# creation of a simple data frame (dat), one vector for each column
dat <- data.frame(id = 1:4,
                  Age = c(21, 15, 14, 18),
                  Gender = c("M", "F", "F", "M"))
print(dat)
str(dat)


## -----------------------------------------------------------------------------
#| label: tbl-soft-read
#| tbl-cap: "The first 3 of the 768 rows of the diabetes data, as they are in the file, without the column DiabetesPedigreeFunction."
dat1_raw <- read.csv("data/pima_db.csv")
# head() returns the first n rows, [, -7] leaves out column 7
head(dat1_raw[, -7], n = 3) |> kable()


## -----------------------------------------------------------------------------
#| label: tbl-soft-zeros
#| tbl-cap: "Number of women with the value 0 in each variable, among all 768 women in the file."
# TRUE counts as 1, so the sum of each column is the number of zeros
zeros <- colSums(dat1_raw == 0)
data.frame(Variable = names(zeros),
           Zeros = zeros,
           Percent = 100 * zeros / nrow(dat1_raw)) |>
  filter(Variable != "Outcome") |>      # all rows except Outcome
  kable(digits = 1, row.names = FALSE,
        col.names = c("Variable", "Number of zeros", "% of women"))


## -----------------------------------------------------------------------------
#| label: tbl-soft-missing
#| tbl-cap: "Means of two variables when the zeros are treated as real values, and when they are treated as missing."
dat1 <- dat1_raw |>
  mutate(Glucose       = na_if(Glucose, 0),
         BloodPressure = na_if(BloodPressure, 0),
         SkinThickness = na_if(SkinThickness, 0),
         Insulin       = na_if(Insulin, 0),
         BMI           = na_if(BMI, 0))

data.frame(Variable  = c("Glucose", "Insulin"),
           Zero_kept = c(mean(dat1_raw$Glucose),
                         mean(dat1_raw$Insulin)),
           Zero_NA   = c(mean(dat1$Glucose, na.rm = TRUE),
                         mean(dat1$Insulin, na.rm = TRUE))) |>
  kable(digits = 1,
        col.names = c("Variable", "Mean, zeros kept", "Mean, zeros as missing"))


## -----------------------------------------------------------------------------
#| label: tbl-soft-newvar
#| tbl-cap: "The new variables in the first 3 women, 2 of the 5 women without a glucose, and the first 2 women older than 50."
dat1 <- dat1 |>
  mutate(Glucose_hi = ifelse(Glucose > 120, 1, 0),
         Age_old    = ifelse(Age > 50, 1, 0))

rows <- c(1:3, which(is.na(dat1$Glucose))[1:2], which(dat1$Age > 50)[1:2])
columns <- c("Glucose", "Age", "Outcome", "Glucose_hi", "Age_old")
dat1[rows, columns] |> kable(col.names = c("Row", columns))


## -----------------------------------------------------------------------------
#| label: base-newvar-soft
base1 <- dat1_raw
base1$Glucose[base1$Glucose == 0] <- NA
base1$Glucose_hi <- NA
base1[which(base1$Glucose > 120), "Glucose_hi"] <- 1
base1[which(base1$Glucose <= 120), "Glucose_hi"] <- 0
identical(base1$Glucose_hi, dat1$Glucose_hi)    # TRUE if the two are the same


## -----------------------------------------------------------------------------
#| label: count-low-soft
table(dat1_raw$Glucose <= 120)


## -----------------------------------------------------------------------------
#| label: tbl-soft-filter
#| tbl-cap: "Women with more than 2 pregnancies and a glucose above 120, first 3 rows and six columns."
sub1 <- dat1 |> filter(Pregnancies > 2 & Glucose_hi == 1)
sub1 |>
  select(Pregnancies, Glucose, BMI, Age, Outcome, Glucose_hi) |>
  head(n = 3) |>
  kable()


## -----------------------------------------------------------------------------
#| label: count-soft
nrow(sub1)      # counts the rows


## -----------------------------------------------------------------------------
#| label: base-subset-soft
sub2 <- subset(dat1, subset = Pregnancies > 2 & Glucose_hi == 1,
               select = c(Pregnancies, Glucose))
sub3 <- dat1[which(dat1$Pregnancies > 2 & dat1$Glucose_hi == 1),
             c("Pregnancies", "Glucose")]
c(nrow(sub2), nrow(sub3))      # number of rows found by each method


## -----------------------------------------------------------------------------
#| label: summary-soft
# Base R
summary(dat1[, c("Glucose", "Insulin", "Outcome")])


## -----------------------------------------------------------------------------
#| label: tbl-soft-describe
#| tbl-cap: "Description of the 8 measurements with the psych package. SD is the standard deviation."
dat1 |>
  select(Pregnancies:Age) |>      # all the columns from Pregnancies to Age
  psych::describe() |>
  as.data.frame() |>              # makes it an ordinary data frame
  select(n, mean, sd, median, min, max) |>
  kable(digits = 1,
        col.names = c("Variable", "Women with a value", "Mean", "SD",
                      "Median", "Minimum", "Maximum"))


## -----------------------------------------------------------------------------
#| label: tbl-soft-groups
#| tbl-cap: "Diabetes by level of glucose in the 768 women."
dat3 <- dat1 |>
  mutate(Glucose_group = factor(Glucose_hi, levels = c(0, 1),
                                labels = c("120 or lower", "Above 120")))
by_glucose <- dat3 |>
  group_by(Glucose_group) |>
  summarise(Women = n(), Diabetes = sum(Outcome)) |>
  mutate(Percent = 100 * Diabetes / Women)

by_glucose |>
  kable(digits = 1,
        col.names = c("Glucose", "Women", "With diabetes", "% with diabetes"))


## -----------------------------------------------------------------------------
#| label: fig-soft-hist
#| fig-cap: "Body mass index (BMI) and glucose in the original file, before the correction. The isolated orange bars at 0 are the missing values (11 for BMI and 5 for glucose)."
#| fig-alt: "Two histograms. BMI has one hump from about 18 to 67, and glucose a wider one from about 45 to 200. In each there is a small orange bar at 0, far from the other values."
#| fig-width: 8
#| fig-height: 3.6
dat1_raw |>
  select(Glucose, BMI) |>
  pivot_longer(c(Glucose, BMI), names_to = "Variable", values_to = "Value") |>
  ggplot(aes(x = Value, fill = Value == 0)) +   # the colour marks the zeros
  geom_histogram(bins = 40, colour = "white") +
  facet_wrap(~ Variable, scales = "free") +     # one panel per variable
  scale_fill_manual(values = c("#0072B2", "#D55E00"),   # blue and orange
                    guide = "none") +                   # no legend
  labs(x = "Value in the file", y = "Number of women")


## -----------------------------------------------------------------------------
#| label: function-soft
# percent_missing() takes a vector and returns the % of missing values
percent_missing <- function(x) {
  100 * mean(is.na(x))
}

dat1 |>
  select(Glucose, BloodPressure, SkinThickness, Insulin, BMI) |>
  sapply(percent_missing) |>   # the name only, sapply() calls the function
  round(1)                     # one decimal


## -----------------------------------------------------------------------------
#| label: tbl-soft-glm
#| tbl-cap: "Logistic regression of diabetes on glucose group, in the 763 women with a glucose measurement. CI is the confidence interval."
model <- glm(Outcome ~ Glucose_group, family = binomial, data = dat3)
# exponentiate = TRUE turns the coefficients into odds ratios
or_glucose <- tidy(model, exponentiate = TRUE, conf.int = TRUE) |>
  filter(term != "(Intercept)")
or_glucose |>            # transmute() is mutate() that keeps only the new columns
  transmute(Comparison = "Glucose above 120 versus 120 or lower",
            `Odds ratio` = sprintf("%.2f", estimate),
            `95% CI` = sprintf("%.2f to %.2f", conf.low, conf.high)) |>
  kable(align = "lrr")


## -----------------------------------------------------------------------------
#| label: seed-soft
set.seed(629)
rbinom(n = 5, size = 10, prob = 0.5)
set.seed(629)                           # the same start, so the same numbers
rbinom(n = 5, size = 10, prob = 0.5)


## -----------------------------------------------------------------------------
#| label: fig-soft-portrait
#| echo: false
#| out-width: "33%"
#| fig-cap: "Self portrait, drawn with the \"Pencil Scribbles\" code of Antonio Sánchez Chinchón."
#| fig-alt: "Head and shoulders of a man, formed by thousands of thin, overlapping grey lines."
knitr::include_graphics("images/brophy.png")


## -----------------------------------------------------------------------------
#| label: fig-soft-art
#| echo: false
#| out-width: "50%"
#| fig-cap: "R art. Example 4 of the jasmines package, © 2019 Danielle Navarro, reproduced under the [MIT licence](https://github.com/djnavarro/jasmines/blob/master/LICENSE.md)."
#| fig-alt: "Three concentric rings of smoky, folded ribbons in brown, blue and purple on a cream background."
knitr::include_graphics("images/navarro_art.png")

