# R code for chapter: 03-question-to-data.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch03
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
suppressPackageStartupMessages({
  library(metafor)
  library(survival)
})


## -----------------------------------------------------------------------------
#| label: glp1-search
query <-'("glucagon-like peptide-1 receptor agonists"[MeSH Terms]
  OR liraglutide[Title/Abstract] OR semaglutide[Title/Abstract]
  OR dulaglutide[Title/Abstract] OR exenatide[Title/Abstract]
  OR lixisenatide[Title/Abstract] OR efpeglenatide[Title/Abstract])
  AND ("myocardial infarction"[MeSH Terms]
       OR "cardiovascular diseases"[MeSH Terms])
  AND "randomized controlled trial"[Publication Type]
  AND "humans"[MeSH Terms]'

glp1_file <- "data/glp1_mace_search.rds"
if (!file.exists(glp1_file)) {           # only runs when no saved result exists
  # rentrez::entrez_search() sends the query, returns the count and the PMIDs
  hits <- rentrez::entrez_search(db = "pubmed", term = query, retmax = 10)
  # rentrez::entrez_summary() fetches title, date etc. for those PMIDs
  summ <- rentrez::entrez_summary(db = "pubmed", id = hits$ids)
  saveRDS(list(
    date  = Sys.Date(),
    query = query,
    count = hits$count,
    first_page = data.frame(
      PMID  = hits$ids,
      Year  = vapply(summ, function(x) substr(x$pubdate, 1, 4), ""),
      Title = vapply(summ, function(x) x$title, ""))),
    glp1_file)
}
glp1 <- readRDS(glp1_file)
# glp1$date, glp1$count   # search date and record count, quoted in the text below


## -----------------------------------------------------------------------------
#| label: tbl-glp1-first
#| tbl-cap: "The first page of results, unedited (titles truncated at 90 characters)."
glp1$first_page |>
  mutate(Title = substr(Title, 1, 90)) |>
  kable(row.names = FALSE, col.names = c("PMID", "Year", "Title (truncated)"))


## -----------------------------------------------------------------------------
#| label: tbl-glp1-ambiguous
#| tbl-cap: "Records from the GLP-1 RA search that test the eligibility criteria. The last column shows whether the saved query retrieves the trial's main report."
landmark <- tibble::tribble(
  ~Trial,                               ~PMID,      ~Drug,              ~Population,                              ~Issue,
  "LEADER [@marso2016leader]",          "27295427", "Liraglutide",      "Type 2 diabetes, high CV risk",          "Dedicated outcome trial, clearly eligible",
  "SUSTAIN-6 [@marso2016sustain6]",     "27633186", "Semaglutide",      "Type 2 diabetes",                        "Clearly eligible",
  "EXSCEL [@holman2017exscel]",         "28910237", "Exenatide",        "Type 2 diabetes",                        "Clearly eligible",
  "REWIND [@gerstein2019rewind]",       "31189511", "Dulaglutide",      "Type 2 diabetes, broader CV risk",       "Lower-risk population. Does it change the estimand?",
  "PIONEER 6 [@husain2019pioneer6]",    "31185157", "Oral semaglutide", "Type 2 diabetes",                        "Designed to show cardiovascular *safety* (non-inferiority), not benefit",
  "SELECT [@lincoff2023select]",        "37952131", "Semaglutide",      "Overweight or obesity, **no diabetes**", "Does a population without diabetes fit the question?")

# Which of the landmark trials does the saved query retrieve? (one request, saved)
check_file <- "data/glp1_landmark_check.rds"
if (!file.exists(check_file)) {
  check_query <- paste0("(", glp1$query, ") AND (",
                        paste0(landmark$PMID, "[pmid]", collapse = " OR "), ")")
  found <- rentrez::entrez_search(db = "pubmed", term = check_query, retmax = 20)
  saveRDS(list(date = Sys.Date(), ids = found$ids), check_file)
}
check <- readRDS(check_file)
n_found <- sum(landmark$PMID %in% check$ids)   # how many of the six were retrieved, quoted below

landmark |>
  mutate(PMID = sprintf("[%s](https://pubmed.ncbi.nlm.nih.gov/%s/)", PMID, PMID),
         Retrieved = ifelse(landmark$PMID %in% check$ids, "Yes", "**No**")) |>
  kable(col.names = c("Trial", "PMID", "Drug", "Population",
                      "Why it is hard to classify", "Retrieved?"))


## -----------------------------------------------------------------------------
#| label: itb-toy
toy <- data.frame(
  id      = 1:6,
  t_death = c(4, 40, 30, 150, 200, 11),   # months from diagnosis to death
  t_rx2   = c(6, 5, Inf, 22, Inf, 12))    # months to 2nd prescription (Inf = never)
toy <- toy |>
  mutate(time    = pmin(t_death, 120),            # follow-up ends at death or 120 months
         status  = as.integer(t_death <= 120),    # 1 = died during follow-up
         exposed = t_rx2 < time)                  # the paper's "ever exposed" label
toy |>
  mutate(status   = ifelse(status == 1, "Yes", "No"),
         exposed  = ifelse(exposed, "Yes", "No"),
         landmark = ifelse(time > 6, "Kept", "Excluded")) |>   # 6-month landmark
  kable(caption = "Six hand-made patients, labelled as in the paper and by the landmark rule.",
      col.names = c("Patient", "Death (months)", "2nd Rx (months)",
                    "Follow-up (months)", "Died", "Exposed (paper's rule)",
                    "In landmark analysis?"))


## -----------------------------------------------------------------------------
#| label: itb-toy-split
pre  <- data.frame(id = toy$id, start = 0, stop = pmin(toy$time, toy$t_rx2),
                   event = ifelse(toy$exposed, 0L, toy$status), x = 0L)
post <- with(subset(toy, exposed),
             data.frame(id = id, start = t_rx2, stop = time, event = status, x = 1L))
rbind(pre, post) |>
  arrange(id, start) |>
  kable(caption = "The same six patients split into unexposed (x = 0) and exposed (x = 1) intervals.",
        col.names = c("Patient", "Start (months)", "Stop (months)",
                      "Died at stop (1 = yes)", "Exposed (x)"))


## -----------------------------------------------------------------------------
#| label: itb-function
# simulate_itb(): one simulated cohort, analysed three ways.
#   Takes: cohort size, prescribing and survival parameters (all in months).
#   Returns: a named vector of three hazard ratios (paper, landmark, aligned).
#   Why: the drug has NO effect on survival, so any HR away from 1 is bias.
simulate_itb <- function(n = 5000,           # patients per cohort
                         median_start = 18,  # median months from diagnosis to 1st Rx
                         p_user = 0.3,       # proportion who ever start the drug
                         median_surv = 60,   # median survival, months
                         max_fu = 120,       # administrative censoring, months
                         lm_time = 6) {      # landmark, months
  t_death <- rexp(n, log(2) / median_surv)  # exponential rate = log(2) / median
  user    <- runif(n) < p_user
  t_rx1   <- ifelse(user, rexp(n, log(2) / median_start), Inf)
  t_rx2   <- t_rx1 + runif(n, 1, 3)          # 2nd prescription 1-3 months later
  time    <- pmin(t_death, max_fu)
  status  <- as.integer(t_death <= max_fu)
  exposed <- t_rx2 < time                    # survived to fill a 2nd prescription
  d <- data.frame(id = seq_len(n), time, status, exposed, t_rx2)

  # 1. Paper's design: exposure fixed at baseline, clock starts at diagnosis
  #    survival::Surv() bundles time and event status; survival::coxph() fits
  #    a Cox model, and exp(coef()) turns its log hazard ratio into an HR
  hr_naive <- exp(coef(coxph(Surv(time, status) ~ exposed, data = d)))

  # 2. Landmark: exclude deaths before lm_time, restart the clock there
  dl <- subset(d, time > lm_time)
  hr_lm <- exp(coef(coxph(Surv(time - lm_time, status) ~ exposed, data = dl)))

  # 3. Aligned: unexposed until the 2nd prescription, exposed afterwards
  pre  <- data.frame(id = d$id, start = 0, stop = pmin(d$time, d$t_rx2),
                     event = ifelse(d$exposed, 0L, d$status), x = 0L)
  de   <- subset(d, exposed)
  post <- data.frame(id = de$id, start = de$t_rx2, stop = de$time,
                     event = de$status, x = 1L)
  #    timefix = FALSE stops coxph() from merging nearly identical times, which
  #    could otherwise treat a stop time and the next start time as tied
  hr_tv <- exp(coef(coxph(Surv(start, stop, event) ~ x,
                          data = rbind(pre, post), timefix = FALSE)))

  c(paper = unname(hr_naive), landmark = unname(hr_lm),
    aligned = unname(hr_tv))
}


## -----------------------------------------------------------------------------
#| label: itb-one
set.seed(1)
one_run <- simulate_itb()   # one cohort, default settings (median delay 18 months)
round(one_run, 2)


## -----------------------------------------------------------------------------
#| label: itb-run
library(survival)
set.seed(2026)
scenarios <- c(6, 18, 36)
itb <- do.call(rbind, lapply(scenarios, function(m) {
  r <- t(replicate(200, simulate_itb(median_start = m)))
  data.frame(delay = m, r)
}))
# head(itb)   # one row per simulated cohort: delay, paper, landmark, aligned HRs

itb_summary <- itb |>
  group_by(delay) |>
  summarise(across(c(paper, landmark, aligned), median))
# Share of the paper-design bias (distance of its HR from 1) removed by the landmark
lm_gain <- with(itb_summary, 100 * (landmark - paper) / (1 - paper))   # quoted below
kable(itb_summary, digits = 2,
      caption = "Median hazard ratio over 200 simulated cohorts per scenario (true HR = 1).",
      col.names = c("Median delay from diagnosis to 1st Rx (months)",
                    "As in the paper", "Landmark", "Time zero aligned"))


## -----------------------------------------------------------------------------
#| label: fig-itb
#| fig-cap: "Hazard ratios from 200 simulated cohorts per scenario in which the drug has no effect (true HR = 1, dashed line). The longer patients wait before starting treatment, the more immortal time is credited to the exposed group."
#| fig-width: 8
#| fig-height: 5
itb |>
  tidyr::pivot_longer(c(paper, landmark, aligned),
                      names_to = "analysis", values_to = "hr") |>
  mutate(analysis = factor(analysis, c("paper", "landmark", "aligned"),
                           c("As in the paper", "Landmark", "Time zero aligned")),
         delay = factor(paste("Median delay", delay, "months"),
                        levels = paste("Median delay", scenarios, "months"))) |>
  ggplot(aes(x = hr, fill = analysis)) +
  geom_density(alpha = 0.6, colour = NA) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  facet_wrap(~ delay, ncol = 1) +
  scale_fill_manual(values = c("firebrick", "darkorange", "steelblue")) +
  labs(x = "Estimated hazard ratio", y = NULL, fill = NULL) +
  theme(legend.position = "bottom", axis.text.y = element_blank())


## -----------------------------------------------------------------------------
#| label: itb-followup
# immortal_share(): share of exposed person-time that is immortal.
#   Takes: follow-up length in months (plus prescribing and event parameters).
#   Returns: one number between 0 and 1, the immortal share for that follow-up.
#   Why: it lets us relate the size of the bias to the immortal fraction.
#   Everyone simulated here is a drug user, so the result describes the exposed group.
immortal_share <- function(max_fu, median_start = 6, median_surv = 240, n = 1e5) {
  t_death <- rexp(n, log(2) / median_surv)
  t_rx2   <- rexp(n, log(2) / median_start) + runif(n, 1, 3)
  time    <- pmin(t_death, max_fu)
  exposed <- t_rx2 < time
  sum(t_rx2[exposed]) / sum(time[exposed])
}

set.seed(2027)
fu_scenarios <- c(24, 48, 96)           # months of follow-up
itb_fu <- do.call(rbind, lapply(fu_scenarios, function(fu) {
  r <- t(replicate(200, simulate_itb(median_start = 6, median_surv = 240,
                                     max_fu = fu)))
  data.frame(max_fu = fu, immortal = immortal_share(fu), r)
}))

itb_fu_summary <- itb_fu |>
  group_by(max_fu) |>
  summarise(immortal = 100 * first(immortal),   # same value on all 200 rows, keep one
            across(c(paper, aligned), median))
# immortal_share(24)   # about 0.37, the 2-year value in the table
kable(itb_fu_summary, digits = c(0, 0, 2, 2),
      caption = "Immortal share and median hazard ratio (200 cohorts per scenario) by length of follow-up, for a drug with no effect.",
      col.names = c("Follow-up (months)", "Immortal share of exposed person-time (%)",
                    "HR as in the paper", "HR time zero aligned"))


## -----------------------------------------------------------------------------
#| label: inception-freq
or_freq    <- (14 / 56) / (10 / 52)                 # odds ECPR / odds conventional
se_log_or  <- sqrt(1/14 + 1/56 + 1/10 + 1/52)       # SE of the log odds ratio
or_freq_ci <- exp(log(or_freq) + c(-1, 1) * 1.96 * se_log_or)
# round(c(or_freq, or_freq_ci), 2)   # OR and 95% CI, quoted below

# Risk in the extracorporeal arm implied by OR = 0.9 and 1.1, given control risk 10/62
p0       <- 10 / 62
risk_at  <- function(or) { o <- or * p0 / (1 - p0); o / (1 + o) }  # OR -> risk
rope_pp  <- 100 * (c(risk_at(0.9), risk_at(1.1)) - p0)              # in percentage points
# round(rope_pp, 1)   # absolute width of the equivalence range, quoted below


## -----------------------------------------------------------------------------
#| label: inception-bayes
set.seed(123)
n_draws <- 200000
p_conv  <- rbeta(n_draws, 1 + 10, 1 + 62 - 10)   # conventional CPR: 10/62
p_ecpr  <- rbeta(n_draws, 1 + 14, 1 + 70 - 14)   # extracorporeal CPR: 14/70
or_post <- (p_ecpr / (1 - p_ecpr)) / (p_conv / (1 - p_conv))

inception <- c(
  median    = median(or_post),
  lower95   = unname(quantile(or_post, 0.025)),
  upper95   = unname(quantile(or_post, 0.975)),
  p_benefit = mean(or_post > 1),                     # any benefit
  p_clin    = mean(or_post > 1.1),                   # clinically meaningful benefit
  p_equiv   = mean(or_post > 0.9 & or_post < 1.1),   # practical equivalence
  p_harm    = mean(or_post < 0.9))                    # clinically meaningful harm
kable(data.frame(
        Quantity = c("Posterior median OR", "95% CrI, lower limit", "95% CrI, upper limit",
                     "P(OR > 1), any benefit", "P(OR > 1.1), meaningful benefit",
                     "P(0.9 < OR < 1.1), practical equivalence",
                     "P(OR < 0.9), meaningful harm"),
        Value = round(unname(inception), 2)),
      caption = "Posterior summaries for the INCEPTION odds ratio (flat priors, 200 000 draws).")


## -----------------------------------------------------------------------------
#| label: fig-inception
#| fig-cap: "Posterior distribution of the odds ratio for a favourable outcome with extracorporeal versus conventional CPR in the INCEPTION trial (flat priors). The vertical lines bound a range of practical equivalence (0.9 to 1.1). The shaded areas show the probability of meaningful harm (pink) and meaningful benefit (teal)."
#| fig-width: 7
#| fig-height: 4
dens <- density(or_post, from = 0, to = 6, n = 2048)
dd   <- data.frame(x = dens$x, y = dens$y)
ggplot(dd, aes(x, y)) +
  geom_area(data = subset(dd, x <= 0.9), fill = "#f4a6b0") +
  geom_area(data = subset(dd, x >= 1.1), fill = "#3fbfbf") +
  geom_line(colour = "grey20") +
  geom_vline(xintercept = c(0.9, 1.1)) +
  coord_cartesian(xlim = c(0, 5)) +
  labs(x = "Odds ratio of a successful outcome (extracorporeal vs conventional CPR)",
       y = "Density")


## -----------------------------------------------------------------------------
#| label: inception-brms
#| eval: false
# library(brms)    # Bayesian regression models fitted with Stan
# d_inc <- data.frame(arm = factor(c("conventional", "extracorporeal")),
#                     y = c(10, 14), n = c(62, 70))
# fit_inc <- brm(y | trials(n) ~ 0 + arm, data = d_inc,
#                family = binomial(link = "identity"),
#                prior  = prior(beta(1, 1), class = b, lb = 0, ub = 1),
#                seed = 123, refresh = 0)
# draws <- as_draws_df(fit_inc)             # one row per posterior draw
# p_c <- draws$b_armconventional; p_e <- draws$b_armextracorporeal
# # 95% CrI lower limit, posterior median and upper limit of the odds ratio
# quantile((p_e / (1 - p_e)) / (p_c / (1 - p_c)), c(0.025, 0.5, 0.975))


## -----------------------------------------------------------------------------
#| label: extraction-schema
# Fixed once, in the protocol
schema <- tribble(
  ~key,             ~Field,               ~Type,
  "study_id",       "Study ID",           "Text",
  "first_author",   "First author",       "Text",
  "year",           "Year",               "Integer",
  "design",         "Design",             "Categorical (RCT / cohort / ...)",
  "n_rand",         "N randomised",       "Integer",
  "mean_age",       "Mean age (SD)",      "Text",
  "pct_female",     "% female",           "Numeric",
  "intervention",   "Intervention",       "Text",
  "dose_duration",  "Dose / duration",    "Text",
  "comparator",     "Comparator",         "Text",
  "outcome",        "Primary outcome",    "Text",
  "followup_mo",    "Follow-up (months)", "Numeric",
  "events_I",       "Events, intervention", "Integer",
  "n_I",            "Total, intervention",  "Integer",
  "events_C",       "Events, control",      "Integer",
  "n_C",            "Total, control",       "Integer",
  "effect",         "Reported estimate",  "Numeric",
  "ci_lo",          "95% CI lower",       "Numeric",
  "ci_hi",          "95% CI upper",       "Numeric",
  "effect_measure", "Effect measure",     "Categorical (RR / OR / HR / RD)",
  "analysis_pop",   "Analysis population","Categorical (ITT / mITT / PP)",
  "registration",   "Registration",       "Text",
  "funding",        "Funding",            "Text",
  "notes",          "Notes / queries",    "Free text"
)

# One study, as a reviewer would fill it in
emperor_r <- list(
  study_id = "EMPEROR-Reduced", first_author = "Packer", year = 2020,
  design = "RCT", n_rand = 3730, mean_age = "66.9 (10.8)", pct_female = 24,
  intervention = "Empagliflozin", dose_duration = "10 mg daily, median 16 months",
  comparator = "Placebo", outcome = "CV death or HF hospitalisation",
  followup_mo = 16, events_I = 361, n_I = 1863, events_C = 462, n_C = 1867,
  effect = 0.75, ci_lo = 0.65, ci_hi = 0.86, effect_measure = "HR",
  analysis_pop = "ITT", registration = "NCT03057977",
  funding = "Boehringer Ingelheim and Eli Lilly", notes = "")
# print(schema)      # 24 rows: key, Field, Type
# str(emperor_r)     # the record, one element per key, shown in the next table


## -----------------------------------------------------------------------------
#| label: tbl-extraction
#| tbl-cap: "A minimal extraction form, filled in for one trial."
schema |>
  mutate(Value = vapply(key, function(k) as.character(emperor_r[[k]]), "")) |>
  select(Field, Type, Value) |>
  kable()


## -----------------------------------------------------------------------------
#| label: binary-first-principles
events_I <- 361; n_I <- 1863   # empagliflozin
events_C <- 462; n_C <- 1867   # placebo

p_I <- events_I / n_I
p_C <- events_C / n_C
RR  <- p_I / p_C
OR  <- (p_I / (1 - p_I)) / (p_C / (1 - p_C))
RD  <- p_I - p_C

# Standard errors on the log scale, used by meta-analysis
se_log_RR <- sqrt(1/events_I - 1/n_I + 1/events_C - 1/n_C)
se_log_OR <- sqrt(1/events_I + 1/(n_I - events_I) + 1/events_C + 1/(n_C - events_C))
se_RD     <- sqrt(p_I * (1 - p_I) / n_I + p_C * (1 - p_C) / n_C)

# ci(): 95% confidence interval for one estimate.
#   Takes: an estimate, its standard error, and whether the SE is on the log scale.
#   Returns: a vector of two numbers, the lower and upper 95% limits.
#   Why: ratio measures need their interval built on the log scale and
#   back-transformed with exp(), while a risk difference does not.
ci <- function(est, se, log = TRUE) {
  if (log) exp(log(est) + c(-1, 1) * 1.96 * se) else est + c(-1, 1) * 1.96 * se
}
data.frame(
  Measure  = c("Risk ratio", "Odds ratio", "Risk difference (percentage points)"),
  Estimate = c(RR, OR, 100 * RD),
  rbind(ci(RR, se_log_RR), ci(OR, se_log_OR), 100 * ci(RD, se_RD, log = FALSE))) |>
  kable(digits = 2, col.names = c("Measure", "Estimate", "95% CI, lower", "95% CI, upper"),
        caption = "EMPEROR-Reduced, effect measures computed by hand from the counts.")


## -----------------------------------------------------------------------------
#| label: epir
tab <- matrix(c(events_I, n_I - events_I,
                events_C, n_C - events_C),
              nrow = 2, byrow = TRUE,
              dimnames = list(Group = c("Empagliflozin", "Placebo"),
                              Outcome = c("Event", "No event")))
# epiR::epi.2by2() computes risks, RR, OR, attributable risk and tests from a 2x2 table
e22 <- epiR::epi.2by2(as.table(tab), method = "cohort.count")
# print(e22)   # full epiR print-out, the same numbers as the table below plus tests

epir_rows <- e22$massoc.summary[1:3, ]   # RR, OR, attributable risk (per 100)
data.frame(
  Measure        = c("Risk ratio", "Odds ratio", "Risk difference (percentage points)"),
  `By hand`      = sprintf("%.2f (%.2f to %.2f)",
                           c(RR, OR, 100 * RD),
                           c(ci(RR, se_log_RR)[1], ci(OR, se_log_OR)[1], 100 * ci(RD, se_RD, FALSE)[1]),
                           c(ci(RR, se_log_RR)[2], ci(OR, se_log_OR)[2], 100 * ci(RD, se_RD, FALSE)[2])),
  `epiR`         = sprintf("%.2f (%.2f to %.2f)", epir_rows$est, epir_rows$lower, epir_rows$upper),
  check.names = FALSE) |>
  kable(caption = "EMPEROR-Reduced, estimate (95% CI) by hand and from epiR::epi.2by2().")


## -----------------------------------------------------------------------------
#| label: hr-vs-counts
log_hr    <- log(emperor_r$effect)                                  # reported HR 0.75
se_log_hr <- (log(emperor_r$ci_hi) - log(emperor_r$ci_lo)) / (2 * 1.96)
data.frame(
  Measure = c("Hazard ratio (reported)", "Risk ratio (from counts)", "Odds ratio (from counts)"),
  Uses    = c("Time to each event, with censoring", "Crude proportions with an event",
              "Crude odds of an event"),
  Est     = sprintf("%.2f (%.2f to %.2f)",
                    c(emperor_r$effect, RR, OR),
                    c(emperor_r$ci_lo, ci(RR, se_log_RR)[1], ci(OR, se_log_OR)[1]),
                    c(emperor_r$ci_hi, ci(RR, se_log_RR)[2], ci(OR, se_log_OR)[2]))) |>
  kable(col.names = c("Measure", "What it uses", "Estimate (95% CI)"),
        caption = "EMPEROR-Reduced primary outcome, three effect measures.")
# c(log_hr, se_log_hr)   # log HR and its SE, quoted below


## -----------------------------------------------------------------------------
#| label: sd-backcalc
# (a) One arm reports its mean with a 95% CI: 24.1 (21.7 to 26.5), n = 60
n1 <- 60
se_arm <- (26.5 - 21.7) / (2 * qt(0.975, df = n1 - 1))
sd_arm <- se_arm * sqrt(n1)

# (b) A paper reports only the mean difference between arms, -5.0,
#     with 95% CI -8.5 to -1.5, and 60 participants per arm
n_I2 <- 60; n_C2 <- 60
df   <- n_I2 + n_C2 - 2
se_diff_ci <- (-1.5 - -8.5) / (2 * qt(0.975, df))
sd_pooled_ci <- se_diff_ci / sqrt(1/n_I2 + 1/n_C2)

# (c) ... or only the mean difference and its P value, P = 0.006
se_diff_p <- abs(-5.0) / qt(1 - 0.006/2, df)
sd_pooled_p <- se_diff_p / sqrt(1/n_I2 + 1/n_C2)

data.frame(
  Report = c("(a) One arm, mean with 95% CI", "(b) Mean difference with 95% CI",
             "(c) Mean difference with P value"),
  SE     = c(se_arm, se_diff_ci, se_diff_p),
  SD     = c(sd_arm, sd_pooled_ci, sd_pooled_p)) |>
  kable(digits = 2, col.names = c("What the paper reports", "Recovered SE", "Recovered SD"),
        caption = "Standard deviations recovered from three kinds of report.")


## -----------------------------------------------------------------------------
#| label: escalc-smd
cont_dat <- data.frame(
  study = "Example trial",
  m1i = 24.1, sd1i = sd_arm, n1i = 60,   # intervention arm (SD recovered above)
  m2i = 28.6, sd2i = 9.2,    n2i = 60)   # control arm (SD reported)

# metafor::escalc() computes effect sizes (yi) and sampling variances (vi)
smd_es <- escalc(measure = "SMD",
                 m1i = m1i, sd1i = sd1i, n1i = n1i,
                 m2i = m2i, sd2i = sd2i, n2i = n2i,
                 data = cont_dat)
smd_es


## -----------------------------------------------------------------------------
#| label: hedges-g
hand <- with(cont_dat, {
  s_p <- sqrt(((n1i - 1) * sd1i^2 + (n2i - 1) * sd2i^2) / (n1i + n2i - 2))
  d   <- (m1i - m2i) / s_p
  J   <- 1 - 3 / (4 * (n1i + n2i) - 9)
  c(s_p = s_p, d = d, J = J, g = J * d)
})
J_10 <- 1 - 3 / (4 * (10 + 10) - 9)     # J for a trial with 10 per arm, quoted below
data.frame(
  Quantity = c("Pooled SD (s_p)", "Cohen's d", "Correction factor J",
               "Hedges' g, by hand", "Hedges' g, escalc() yi"),
  Value    = c(hand, smd_es$yi)) |>
  kable(digits = 3, row.names = FALSE, caption = "Hedges' g for the example trial, step by step and from escalc().")


## -----------------------------------------------------------------------------
#| label: living-pipeline
#| eval: false
# # 1. Search for records added since the last update
# last_update <- as.Date(readLines("data/last_update.txt"))
# new_records <- fetch_rcts(mesh_terms = "heart failure",
#                           start = format(last_update, "%Y/%m/%d"),
#                           end   = format(Sys.Date(), "%Y/%m/%d"))
# 
# # 2. Screen new records against the inclusion criteria (in duplicate)
# # 3. Extract eligible studies (in duplicate) into new_extraction
# 
# # 4. Append to the existing extraction sheet, validate, and save
# extraction <- bind_rows(read.csv("data/extraction.csv"), new_extraction)
# validate_extraction(extraction)
# write.csv(extraction, "data/extraction.csv", row.names = FALSE)
# writeLines(format(Sys.Date()), "data/last_update.txt")
# 
# # 5. Rerun the analysis
# source("analysis/meta_analysis.R")


## -----------------------------------------------------------------------------
#| label: tbl-sglt2
#| tbl-cap: "Extracted data for cardiovascular death or hospitalisation for heart failure in four SGLT2 inhibitor trials."
sglt2 <- data.frame(
  study    = c("EMPEROR-Reduced 2020", "DAPA-HF 2019",
               "EMPEROR-Preserved 2021", "DELIVER 2022"),
  events_I = c(361, 386, 415, 512),
  n_I      = c(1863, 2373, 2997, 3131),
  events_C = c(462, 502, 511, 610),
  n_C      = c(1867, 2371, 2991, 3132))
kable(sglt2, col.names = c("Trial", "Events (SGLT2i)", "N (SGLT2i)",
                           "Events (placebo)", "N (placebo)"))


## -----------------------------------------------------------------------------
#| label: fig-sglt2-forest
#| fig-cap: "Random-effects meta-analysis of four SGLT2 inhibitor trials, using crude risk ratios from the counts (an illustration, the reported hazard ratios would be pooled in practice)."
#| fig-width: 8
#| fig-height: 3.5
sglt2_es <- escalc(measure = "RR",
                   ai = events_I, n1i = n_I, ci = events_C, n2i = n_C,
                   data = sglt2, slab = study)
# metafor::rma() fits the random-effects model (REML estimate of between-trial variance)
res_sglt2 <- rma(yi, vi, data = sglt2_es, method = "REML")
# print(res_sglt2)   # full model summary, pooled RR quoted below the figure

forest_df <- data.frame(
  label = c(sglt2$study, "Pooled (random effects)"),
  est   = exp(c(sglt2_es$yi, coef(res_sglt2))),
  lo    = exp(c(sglt2_es$yi - 1.96 * sqrt(sglt2_es$vi), res_sglt2$ci.lb)),
  hi    = exp(c(sglt2_es$yi + 1.96 * sqrt(sglt2_es$vi), res_sglt2$ci.ub)),
  type  = c(rep("Trial", nrow(sglt2)), "Pooled"))
forest_df$label <- factor(forest_df$label, levels = rev(forest_df$label))

ggplot(forest_df, aes(x = est, y = label, xmin = lo, xmax = hi)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbar(width = 0.2, orientation = "y") +
  geom_point(aes(shape = type), size = 3) +
  scale_shape_manual(values = c(Trial = 15, Pooled = 18), guide = "none") +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1)) +
  labs(x = "Risk ratio with 95% CI (log scale)", y = NULL)


## -----------------------------------------------------------------------------
#| label: validate-function
#| message: true
# validate_extraction(): automated checks of an extraction sheet.
#   Takes: a data frame with columns study, events_I, n_I, events_C, n_C.
#   Returns (invisibly): a list of problems, one element per check that failed,
#   each holding the study names involved. It also prints a message or the list.
#   Why: extraction errors are invisible in the forest plot, so they must be
#   caught before analysis.
validate_extraction <- function(df) {
  issues <- list()
  # Events cannot exceed totals, or be negative
  bad_I <- with(df, events_I > n_I | events_I < 0)
  bad_C <- with(df, events_C > n_C | events_C < 0)
  if (any(bad_I, na.rm = TRUE)) issues$impossible_counts_I <- df$study[which(bad_I)]
  if (any(bad_C, na.rm = TRUE)) issues$impossible_counts_C <- df$study[which(bad_C)]
  # Log risk ratio and its standard error
  log_rr <- with(df, log((events_I / n_I) / (events_C / n_C)))
  se     <- with(df, sqrt(1/events_I - 1/n_I + 1/events_C - 1/n_C))
  if (any(!is.finite(se) | se <= 0, na.rm = TRUE))
    issues$invalid_se <- df$study[which(!is.finite(se) | se <= 0)]
  # Implausibly large effects (|log RR| > 3, i.e. RR < 0.05 or > 20)
  if (any(abs(log_rr) > 3, na.rm = TRUE))
    issues$large_effect <- df$study[which(abs(log_rr) > 3)]
  # Duplicate studies
  if (any(duplicated(df$study)))
    issues$duplicates <- df$study[duplicated(df$study)]

  if (length(issues) == 0) message("All checks passed.") else print(issues)
  invisible(issues)
}

validate_extraction(sglt2)


## -----------------------------------------------------------------------------
#| label: validate-broken
broken <- rbind(sglt2, sglt2[2, ])        # DAPA-HF entered twice
broken$events_C[4] <- 6100                # 610 mistyped as 6100
validate_extraction(broken)

