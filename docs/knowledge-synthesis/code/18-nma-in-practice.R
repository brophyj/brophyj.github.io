# R code for chapter: 18-nma-in-practice.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch18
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
suppressPackageStartupMessages({
  library(metafor)
  library(purrr)
  library(readr)
})
# fmt_ci() takes an estimate m, lower and upper limits l and h, and a number of decimals d,
# and returns the text "m (l to h)", so that every interval in the chapter is printed the same way
fmt_ci <- \(m, l, h, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), m, l, h)
# fmt_p() takes a P value and returns it as text with four decimals, or "< 0.0001" when smaller
fmt_p  <- \(p) ifelse(p < 1e-4, "< 0.0001", sprintf("%.4f", p))


## -----------------------------------------------------------------------------
#| label: published
# tribble() (tibble) types in a small table row by row, one row per line
published <- tibble::tribble(                         # Zhou et al., Figure 4A (SMD vs pill placebo, 95% CrI)
  ~treat,           ~smd,  ~lo,   ~hi,
  "Fluoxetine+CBT", -0.73, -1.39, -0.07,
  "Fluoxetine",     -0.51, -0.84, -0.18,
  "Nortriptyline",   1.14,  0.46,  1.81,
  "WL",              0.99,  0.18,  1.79)
# print(published)   # the four published estimates, shown in the first column of @tbl-repro


## -----------------------------------------------------------------------------
#| label: nma-tools
# arm_data() takes a data frame of arms (study, treat, mean, sd, n) and the name of the reference
# treatment. It returns the arms with the trial's pooled SD (sd_pool), the standardised arm mean
# y = mean / sd_pool, its variance v = 1/n, and clean factor codes for trial, treatment and arm,
# which is the input the arm-level model needs.
arm_data <- function(arms, ref) {
  arms |>
    mutate(.by = study, sd_pool = sqrt(sum((n - 1) * sd^2) / (sum(n) - n()))) |>
    mutate(y = mean / sd_pool, v = 1 / n, se = sqrt(v),
           trt = gsub("[^A-Za-z0-9]", "", treat),                 # "Pill-PBO" becomes "PillPBO"
           trt = relevel(factor(trt), gsub("[^A-Za-z0-9]", "", ref)),
           study = factor(study), arm = paste(study, trt))
}
# nma_freq() takes the output of arm_data() and returns the fitted arm-level NMA.
# rma.mv() (metafor) fits multilevel meta-analysis models. Here trial and treatment are fixed
# effects (mods) and each arm has a random effect, whose variance sigma2 equals tau^2 / 2.
nma_freq <- \(ad) rma.mv(y, v, mods = ~ 0 + study + trt, random = ~ 1 | arm, data = ad)
# nma_tau() takes a fitted model and returns tau, the between-trial SD of a treatment contrast
nma_tau  <- \(fit) sqrt(2 * fit$sigma2)
# nma_effects() takes a fitted model and its data and returns a table of every treatment vs the
# reference, with its SE, 95% CI and 95% prediction interval (PI) for the effect in a new trial
nma_effects <- function(fit, ad) {
  b <- coef(fit); keep <- startsWith(names(b), "trt"); tau2 <- 2 * fit$sigma2
  tibble::tibble(trt = sub("^trt", "", names(b)[keep]), est = b[keep],
                 se = sqrt(diag(vcov(fit)))[keep]) |>
    mutate(lo = est - 1.96 * se, hi = est + 1.96 * se,
           pi_lo = est - 1.96 * sqrt(se^2 + tau2), pi_hi = est + 1.96 * sqrt(se^2 + tau2)) |>
    left_join(distinct(ad, trt = as.character(trt), treat), by = "trt")
}


## -----------------------------------------------------------------------------
#| label: repro
arms_posted <- read_csv("data/ch18/zhou_arms_posted.csv", show_col_types = FALSE)   # as posted
arms        <- read_csv("data/ch18/zhou_arms.csv", show_col_types = FALSE)          # corrected
ad_posted <- arm_data(arms_posted, "Pill-PBO"); f_posted <- nma_freq(ad_posted)
ad1 <- arm_data(arms, "Pill-PBO");              f1 <- nma_freq(ad1)
# fx() takes a fitted model and its data and returns fluoxetine vs placebo as "SMD (95% CI)"
fx <- \(f, ad) with(filter(nma_effects(f, ad), treat == "Fluoxetine"), fmt_ci(est, lo, hi))
audit <- full_join(select(arms_posted, study, treat, m_post = mean, n_post = n),
                   select(arms, study, treat, m_corr = mean, n_corr = n), by = c("study", "treat")) |>
  summarise(.by = study, bad = any(abs(m_post - m_corr) > 0.01 | n_post != n_corr, na.rm = TRUE),
            pbo = any(treat == "Pill-PBO"))
# fx(f_posted, ad_posted)   # fluoxetine vs placebo from the posted file, quoted below
# count(audit, bad, pbo)    # trials with misassigned arms, by whether they have a placebo arm


## -----------------------------------------------------------------------------
#| label: emslie
left_join(filter(arms_posted, study == "Emslie 1997") |> select(treat, mean, sd, n),
          filter(arms, study == "Emslie 1997") |> select(treat, mean, sd, n),
          by = "treat", suffix = c("_posted", "_corrected")) |>
  rename(Arm = treat, `Mean change, posted` = mean_posted, `SD, posted` = sd_posted, `n, posted` = n_posted,
         `Mean change, corrected` = mean_corrected, `SD, corrected` = sd_corrected, `n, corrected` = n_corrected) |>
  kable(digits = 1, caption = "Emslie 1997 in the posted and corrected files. The posted file swaps the results of the two arms.")


## -----------------------------------------------------------------------------
#| label: f1-coef
b1c <- coef(f1)
tibble::tibble(
  Quantity = c("Trial intercepts (coefficients named study...)", "Treatment effects vs pill placebo (named trt...)",
               "trtFluoxetine", "trtFluoxetineCBT", "trtNortriptyline", "trtWL",
               "Arm-level variance, sigma2 (= τ²/2)", "τ = √(2 × sigma2)"),
  Value = c(sum(startsWith(names(b1c), "study")), sum(startsWith(names(b1c), "trt")),
            sprintf("%.2f", b1c[c("trtFluoxetine", "trtFluoxetineCBT", "trtNortriptyline", "trtWL")]),
            sprintf("%.3f", f1$sigma2), sprintf("%.2f", nma_tau(f1)))) |>
  kable(align = "lr", caption = "What the fitted arm-level NMA f1 contains (corrected data).")


## -----------------------------------------------------------------------------
#| label: tbl-repro
#| tbl-cap: "Reproducing Zhou et al. Published estimates, the frequentist arm-level NMA (metafor) and the Bayesian version (brms posterior draws), all as SMD vs pill placebo. The prediction interval is for the effect in a new trial."
draws <- read_csv("data/ch18/zhou_draws.csv", show_col_types = FALSE)
d_full <- filter(draws, fit == "zhou_full")
# bq() takes a data frame of posterior draws, a treatment name and pred (TRUE/FALSE). It returns the
# posterior median and 95% CrI of that treatment vs placebo, or, if pred = TRUE, the 95% prediction
# interval for a new trial. The draws store the arm-level SD, so tau = sqrt(2) * sd_arm__Intercept.
bq <- function(d, t, pred = FALSE) {
  x <- d[[paste0("b_trt", gsub("[^A-Za-z0-9]", "", t))]]
  if (pred) { set.seed(629); x <- x + rnorm(length(x), 0, sqrt(2) * d$sd_arm__Intercept) }
  fmt_ci(median(x), quantile(x, 0.025), quantile(x, 0.975))
}
e1 <- nma_effects(f1, ad1)
published |>
  transmute(Treatment = treat, `Published (95% CrI)` = fmt_ci(smd, lo, hi),
            # map_chr() (purrr) applies a function to each treatment name and returns a character vector
            `Frequentist, metafor (95% CI)` = map_chr(treat, \(t) with(filter(e1, treat == t), fmt_ci(est, lo, hi))),
            `Bayesian, brms (95% CrI)` = map_chr(treat, \(t) bq(d_full, t)),
            `Bayesian, new trial (95% prediction interval)` = map_chr(treat, \(t) bq(d_full, t, pred = TRUE))) |>
  kable(align = "lcccc")


## -----------------------------------------------------------------------------
#| label: nma-brms
#| eval: false
# library(brms)
# # brm() (brms) writes a Stan model from the formula, compiles it and samples the posterior.
# # y | se(se) gives each arm mean its known sampling SE, 0 + study + trt gives the fixed trial
# # intercepts and treatment effects, and (1 | arm) the arm-level random effect.
# # brms truncates priors on SDs (class sd) at 0, so normal(0, 1) on class sd is a half-normal(0, 1).
# nma_priors <- c(prior(normal(0, 10), class = b), prior(normal(0, 1), class = sd))
# b1 <- brm(y | se(se) ~ 0 + study + trt + (1 | arm), data = ad1, prior = nma_priors,
#           chains = 4, iter = 3000, warmup = 1000, seed = 629, control = list(adapt_delta = 0.95))
# # summary(b1)                  # long print-out; the lines b_trtFluoxetine etc. are the SMDs vs placebo
# # as_draws_df(b1)              # the 8,000 posterior draws; every second one is saved as the "zhou_full" rows of zhou_draws.csv


## -----------------------------------------------------------------------------
#| label: fig-flx-pairwise
#| fig-cap: "Pairwise meta-analysis of the nine fluoxetine-placebo trials, direct evidence only, with the HKSJ confidence interval. Grey band, ±0.35 SD. Red, 95% prediction interval."
#| fig-width: 8
#| fig-height: 4.2
pw <- arms |>
  filter(.by = study, all(c("Fluoxetine", "Pill-PBO") %in% treat)) |>
  reframe(.by = study,                       # reframe() (dplyr) returns one row per trial here
          m1 = mean[treat == "Fluoxetine"], s1 = sd[treat == "Fluoxetine"], n1 = n[treat == "Fluoxetine"],
          m2 = mean[treat == "Pill-PBO"], s2 = sd[treat == "Pill-PBO"], n2 = n[treat == "Pill-PBO"]) |>
  escalc(measure = "SMD", m1i = m1, sd1i = s1, n1i = n1, m2i = m2, sd2i = s2, n2i = n2, data = _)
pw_fit <- rma(yi, vi, data = pw, method = "REML", test = "knha"); pw_pr <- predict(pw_fit)
# print(pw_fit)   # full model summary; the pooled SMD, CI and PI are quoted below
bind_rows(
  as.data.frame(pw) |> transmute(label = study, est = yi, lo = yi - 1.96 * sqrt(vi), hi = yi + 1.96 * sqrt(vi), type = "Trial"),
  tibble::tibble(label = c("Pooled (95% CI)", "95% prediction interval"), est = pw_pr$pred,
                 lo = c(pw_pr$ci.lb, pw_pr$pi.lb), hi = c(pw_pr$ci.ub, pw_pr$pi.ub), type = c("Pooled", "PI"))) |>
  mutate(label = factor(label, levels = rev(unique(label)))) |>
  ggplot(aes(est, label, colour = type)) +
  annotate("rect", xmin = -0.35, xmax = 0.35, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  scale_colour_manual(values = c(Trial = "#041E42", Pooled = "#041E42", PI = "#B22222"), guide = "none") +
  labs(x = "SMD, fluoxetine vs placebo (< 0 favours fluoxetine)", y = NULL)


## -----------------------------------------------------------------------------
#| label: loop-edges
# every pair of arms within a trial (a < b keeps each pair once)
pairs <- inner_join(select(arms, study, a = treat, na = n), select(arms, study, b = treat, nb = n),
                    by = "study", relationship = "many-to-many") |> filter(a < b)
edges <- summarise(pairs, .by = c(a, b), trials = n(), patients = sum(na + nb))
loop_trt <- c("Fluoxetine", "Nortriptyline", "Pill-PBO")
edges <- mutate(edges, in_loop = a %in% loop_trt & b %in% loop_trt)
filter(edges, in_loop) |>
  transmute(Comparison = paste(a, "vs", b), Trials = trials, Patients = patients) |>
  kable(align = "lcc", caption = "The three sides of the fluoxetine-nortriptyline-placebo loop, direct evidence.")


## -----------------------------------------------------------------------------
#| label: fig-nma-network
#| fig-cap: "The Zhou et al. efficacy network (corrected data). Each line joins two treatments randomised in the same trial, with width proportional to the number of trials. Red, the fluoxetine-nortriptyline-placebo loop."
#| fig-width: 8
#| fig-height: 8
trts <- sort(unique(arms$treat))
others_trt <- setdiff(trts, loop_trt)
# place the three loop treatments a third of the circle apart, and the others in between
ord <- c("Pill-PBO", others_trt[1:10], "Fluoxetine", others_trt[11:20], "Nortriptyline", others_trt[21:length(others_trt)])
nodes <- tibble::tibble(treat = ord, ang = pi / 2 - 2 * pi * (seq_along(ord) - 1) / length(ord),
                        x = cos(ang), y = sin(ang), loop = treat %in% loop_trt)
ed <- edges |> left_join(select(nodes, a = treat, x, y), by = "a") |>
  left_join(select(nodes, b = treat, xend = x, yend = y), by = "b")
ggplot() +
  geom_segment(data = filter(ed, !in_loop), aes(x, y, xend = xend, yend = yend, linewidth = trials), colour = "grey70") +
  geom_segment(data = filter(ed, in_loop), aes(x, y, xend = xend, yend = yend, linewidth = trials), colour = "#B22222") +
  geom_label(data = filter(ed, in_loop), aes((x + xend) / 2, (y + yend) / 2,
             label = sprintf("%d trial%s, %d patients", trials, ifelse(trials > 1, "s", ""), patients)),
             colour = "#B22222", size = 3.2) +
  geom_point(data = nodes, aes(x, y, colour = loop), size = 3) +
  geom_text(data = nodes, aes(1.13 * x, 1.13 * y, label = treat, colour = loop), size = 3) +
  scale_colour_manual(values = c(`FALSE` = "#041E42", `TRUE` = "#B22222"), guide = "none") +
  scale_linewidth(range = c(0.3, 2.5), name = "Trials") +
  coord_equal(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3)) + theme_void() + theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: nma-split-tools
# nma_contrast() takes a fitted model and two treatment codes A and B, and returns the network
# estimate of A vs B and its variance, needed because the model only reports effects vs the reference
nma_contrast <- function(fit, A, B) {
  b <- coef(fit); cv <- setNames(rep(0, length(b)), names(b))
  if (paste0("trt", A) %in% names(b)) cv[paste0("trt", A)] <- 1
  if (paste0("trt", B) %in% names(b)) cv[paste0("trt", B)] <- -1
  c(est = sum(cv * b), var = as.numeric(t(cv) %*% vcov(fit) %*% cv))   # Var(a) + Var(b) - 2 Cov(a, b)
}
# node_split() takes the arm data, the fitted network model and two treatments A and B. It fits A vs B
# using only the trials that randomised both (direct evidence), with tau fixed at the network value,
# back-calculates the indirect estimate from the network and direct estimates, and returns both
# with a P value for their difference.
node_split <- function(ad, fit, A, B) {
  A <- gsub("[^A-Za-z0-9]", "", A); B <- gsub("[^A-Za-z0-9]", "", B)
  dd <- ad |> filter(.by = study, all(c(A, B) %in% trt)) |> filter(trt %in% c(A, B)) |>
    mutate(trt = relevel(droplevels(trt), B), study = droplevels(study))
  form <- if (nlevels(dd$study) > 1) ~ 0 + study + trt else ~ trt
  fd   <- rma.mv(y, v, mods = form, random = ~ 1 | arm, data = dd, sigma2 = fit$sigma2)
  dir  <- coef(fd)[[paste0("trt", A)]]; vdir <- vcov(fd)[paste0("trt", A), paste0("trt", A)]
  net  <- nma_contrast(fit, A, B)
  vind <- 1 / (1 / net[["var"]] - 1 / vdir)                    # w_ind = w_net - w_dir
  ind  <- (net[["est"]] / net[["var"]] - dir / vdir) * vind    # (w_net est_net - w_dir est_dir) / w_ind
  tibble::tibble(comparison = paste(A, "vs", B), k_direct = n_distinct(dd$study),
                 direct = dir, se_dir = sqrt(vdir), indirect = ind, se_ind = sqrt(vind),
                 network = net[["est"]], p = 2 * pnorm(-abs((dir - ind) / sqrt(vdir + vind))))
}


## -----------------------------------------------------------------------------
#| label: tbl-nodesplit
#| tbl-cap: "Node-splitting in the fluoxetine-nortriptyline-placebo loop (frequentist back-calculation). SMD (SE), where < 0 favours the first-named treatment."
loop <- list(c("Fluoxetine", "Pill-PBO"), c("Nortriptyline", "Pill-PBO"), c("Nortriptyline", "Fluoxetine"))
ns <- map_dfr(loop, \(x) node_split(ad1, f1, x[1], x[2]))
ns |>
  transmute(Comparison = sub("PillPBO", "pill placebo", comparison), `Direct trials` = k_direct,
            `Direct, SMD (SE)` = sprintf("%.2f (%.2f)", direct, se_dir),
            `Indirect, SMD (SE)` = sprintf("%.2f (%.2f)", indirect, se_ind),
            `Network SMD` = sprintf("%.2f", network), `P (direct = indirect)` = fmt_p(p)) |>
  kable(align = "lccccc")


## -----------------------------------------------------------------------------
#| label: make-contrasts
# make_contrasts() takes a data frame of arms and returns one row per non-first arm, with the SMD
# (Hedges' g) of that arm vs the trial's first arm in yi and its variance in vi. It is needed for
# a contrast-level view of the data, for the outlier plot in @fig-outlier and in @sec-nma-practice-arm.
make_contrasts <- function(arms) {
  arms |>
    mutate(.by = study, ref = first(treat), mref = first(mean), sref = first(sd),
           nref = first(n), N = sum(n), k = row_number()) |>
    filter(k > 1) |>
    escalc(measure = "SMD", m1i = mean, sd1i = sd, n1i = n, m2i = mref, sd2i = sref, n2i = nref, data = _)   # _ is the data piped in
}
contr <- make_contrasts(arms)
as.data.frame(contr) |> slice_max(abs(yi), n = 5) |>
  transmute(Trial = study, Comparison = paste(treat, "vs", ref), Patients = N,
            `Absolute SMD` = abs(yi), SE = sqrt(vi)) |>
  kable(digits = 2, caption = "The five within-trial comparisons with the largest absolute SMDs (corrected data).")


## -----------------------------------------------------------------------------
#| label: fig-outlier
#| fig-cap: "Every within-trial comparison in the network (each arm vs its trial's first arm), by SMD and standard error. The sign reflects only which arm is listed first. Red, the comparison with the largest absolute SMD."
#| fig-width: 7
#| fig-height: 4
cdf <- as.data.frame(contr) |> mutate(se = sqrt(vi), extreme = abs(yi) == max(abs(yi)))
ext <- filter(cdf, extreme)                     # the most extreme comparison, found from the data
ggplot(cdf, aes(yi, se, colour = extreme)) +
  geom_vline(xintercept = 0, colour = "grey60") + geom_point(size = 2.3, alpha = 0.8) +
  annotate("text", x = ext$yi, y = ext$se - 0.04, hjust = 0.8, vjust = 0, colour = "#B22222",
           label = sprintf("%s\n(n = %d)", ext$study, ext$N)) +
  scale_y_reverse() + scale_colour_manual(values = c(`FALSE` = "#041E42", `TRUE` = "#B22222"), guide = "none") +
  labs(x = "Trial-level SMD", y = "Standard error")


## -----------------------------------------------------------------------------
#| label: loo
loo <- map_dfr(levels(ad1$study), \(s) {
  d <- filter(ad1, study != s) |> mutate(study = droplevels(study), trt = droplevels(trt))
  if (!all(c("Fluoxetine", "PillPBO") %in% d$trt)) return(NULL)
  f <- nma_freq(d); e <- nma_contrast(f, "Fluoxetine", "PillPBO")
  tibble::tibble(omitted = s, est = e[["est"]], tau = nma_tau(f),
                 p_incons = node_split(d, f, "Fluoxetine", "Pill-PBO")$p)
})
est_full <- nma_contrast(f1, "Fluoxetine", "PillPBO")[["est"]]
loo_att <- slice_max(loo, abs(est - est_full), n = 1)     # the most influential trial, found from the data
others  <- filter(loo, omitted != loo_att$omitted)
# print(loo)   # one row per omitted trial
tibble::tibble(
  `Trial omitted` = c(sprintf("Any one of the other %d trials (range)", nrow(others)), paste(loo_att$omitted, "(most influential)")),
  `Fluoxetine vs placebo, SMD` = c(sprintf("%.2f to %.2f", min(others$est), max(others$est)), sprintf("%.2f", loo_att$est)),
  τ = c(sprintf("%.2f to %.2f", min(others$tau), max(others$tau)), sprintf("%.2f", loo_att$tau)),
  `Inconsistency P` = c(sprintf("%s to %s", fmt_p(min(others$p_incons)), fmt_p(max(others$p_incons))), fmt_p(loo_att$p_incons))) |>
  kable(align = "lccc", caption = sprintf("Leave-one-trial-out analysis of the arm-level NMA (corrected data). With all trials the fluoxetine SMD is %.2f.", est_full))


## -----------------------------------------------------------------------------
#| label: bayes-split-brms
#| eval: false
# # split = 1 for the fluoxetine arm of each trial that also has a pill-placebo arm, 0 for every other arm
# ad_split <- ad1 |> mutate(.by = study, split = as.numeric(trt == "Fluoxetine" & any(trt == "PillPBO")))
# b_split <- brm(y | se(se) ~ 0 + study + trt + split + (1 | arm), data = ad_split, prior = nma_priors,
#                chains = 4, iter = 3000, warmup = 1000, seed = 629, control = list(adapt_delta = 0.95))
# # as_draws_df(b_split)   # b_trtFluoxetine and b_split are saved as the "zhou_split" rows of zhou_split_draws.csv
# # the same model fitted to ad_split without Attari 2006 gives the "zhou_split_noatt" rows


## -----------------------------------------------------------------------------
#| label: split-freq
ad_split <- ad1 |> mutate(.by = study, split = as.numeric(trt == "Fluoxetine" & any(trt == "PillPBO")))
# split_fit() takes arm data with a split column and returns the indirect and direct fluoxetine SMDs
# from the node-split version of the arm-level model, for comparison with the Bayesian draws below
split_fit <- function(d) {
  b <- coef(rma.mv(y, v, mods = ~ 0 + study + trt + split, random = ~ 1 | arm, data = d))
  c(indirect = b[["trtFluoxetine"]], direct = b[["trtFluoxetine"]] + b[["split"]])
}
sf <- rbind(`All trials` = split_fit(ad_split),
            `Attari 2006 excluded` = split_fit(filter(ad_split, study != "Attari 2006") |> mutate(study = droplevels(study))))
tibble::tibble(Analysis = rownames(sf), `Arms with split = 1` = sum(ad_split$split),
               `Direct SMD` = sf[, "direct"], `Indirect SMD` = sf[, "indirect"]) |>
  kable(digits = 2, align = "lccc", caption = "Frequentist node-split of fluoxetine vs pill placebo, using the split indicator (metafor).")


## -----------------------------------------------------------------------------
#| label: fig-bayes-split
#| fig-cap: "Bayesian node-split, fluoxetine vs placebo. Posterior distributions of the direct and indirect SMDs, with all trials and without Attari 2006."
#| fig-width: 8
#| fig-height: 3.8
sp <- read_csv("data/ch18/zhou_split_draws.csv", show_col_types = FALSE) |>
  mutate(Analysis = recode(fit,                         # recode() (dplyr) renames the fit labels
                           zhou_split = "All trials", zhou_split_noatt = "Attari 2006 excluded"),
         Indirect = b_trtFluoxetine, Direct = b_trtFluoxetine + b_split)
# pivot_longer() (tidyr) stacks the Direct and Indirect columns into one, as ggplot needs
sp |> pivot_longer(c(Direct, Indirect), names_to = "Evidence", values_to = "smd") |>
  ggplot(aes(smd, fill = Evidence, colour = Evidence)) +
  geom_density(alpha = 0.3) + geom_vline(xintercept = 0, colour = "grey40") +
  facet_wrap(~ Analysis) +
  scale_fill_manual(values = c(Direct = "#041E42", Indirect = "#B22222")) +
  scale_colour_manual(values = c(Direct = "#041E42", Indirect = "#B22222")) +
  coord_cartesian(xlim = c(-3, 1)) +
  labs(x = "SMD, fluoxetine vs placebo", y = "Posterior density") + theme(legend.position = "top")


## -----------------------------------------------------------------------------
#| label: tbl-bayes-split
#| tbl-cap: "Bayesian node-split, fluoxetine vs pill placebo. Posterior median SMD (95% CrI) for the direct and indirect evidence."
p_split <- sp |> summarise(.by = Analysis, p = mean(b_split > 0))
sp |>
  summarise(.by = Analysis,
            `Direct (95% CrI)` = fmt_ci(median(Direct), quantile(Direct, 0.025), quantile(Direct, 0.975)),
            `Indirect (95% CrI)` = fmt_ci(median(Indirect), quantile(Indirect, 0.025), quantile(Indirect, 0.975)),
            `P(indirect more favourable than direct)` = sprintf("%.3f", mean(b_split > 0))) |>
  kable(align = "lccc")


## -----------------------------------------------------------------------------
#| label: contrasts
att_c <- filter(contr, study == "Attari 2006")
att_y <- filter(ad1, study == "Attari 2006")      # the two standardised arm means of the arm-level model
smd_arm <- with(att_y, y[treat == "Nortriptyline"] - y[treat == "Fluoxetine"])
tau2_a <- 2 * f1$sigma2
v_arm  <- 1 / 20 + 1 / 20                                  # arm-level variance of the contrast (20 per arm)
tibble::tibble(
  Quantity = c("SMD, nortriptyline vs fluoxetine, Hedges' g (> 0 favours fluoxetine)",
               "SMD, nortriptyline vs fluoxetine, uncorrected, as in the arm-level model",
               "Variance, arm-level model", "Variance, contrast-level (escalc)",
               "Weight ratio, arm-level ÷ contrast-level (τ² added to both)"),
  Value = c(att_c$yi, smd_arm, v_arm, att_c$vi, (1 / (v_arm + tau2_a)) / (1 / (att_c$vi + tau2_a)))) |>
  kable(digits = 2, caption = "Attari 2006 in the arm-level and contrast-level analyses.")


## -----------------------------------------------------------------------------
#| label: fig-attari-r
#| fig-cap: "Attari 2006. The change-score SMD implied by the reported baseline and week-8 means and SDs, for each assumed pre-post correlation r. Grey band, the usual range of r (0.3 to 0.7). Only r ≈ 0.97 reproduces the SMD that entered both Lancet NMAs (4.24 as Hedges' g, 4.33 uncorrected)."
#| fig-width: 6.5
#| fig-height: 3.8
att <- list(bF = 28.9, sbF = 8.4, eF = 17.9, seF = 8.1,      # CDI, mean (SD), 20 per arm
            bN = 28.4, sbN = 8.7, eN = 25.8, seN = 8.6)      # b = baseline, e = week 8, F/N = drug
# sd_change() takes the baseline SD, the final SD and their correlation r, and returns the SD of the
# change score (@sec-missing-change), which the trial's own change-score SDs can be compared with
sd_change <- \(sb, se, r) sqrt(sb^2 + se^2 - 2 * r * sb * se)
r_grid <- tibble::tibble(r = seq(0, 0.99, 0.01)) |>
  mutate(smd = ((att$bF - att$eF) - (att$bN - att$eN)) /
               sqrt((sd_change(att$sbF, att$seF, r)^2 + sd_change(att$sbN, att$seN, r)^2) / 2))
# filter(r_grid, abs(r - 0.3) < 1e-9 | abs(r - 0.7) < 1e-9)   # the SMDs at the ends of the usual range, quoted below
ggplot(r_grid, aes(r, smd)) +
  annotate("rect", xmin = 0.3, xmax = 0.7, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_line(linewidth = 1, colour = "#041E42") +
  geom_hline(yintercept = att_c$yi, colour = "#B22222", linetype = "dashed") +
  annotate("text", x = 0.02, y = att_c$yi + 0.21, hjust = 0, colour = "#B22222",
           label = sprintf("SMD used in the NMAs (%.2f, Hedges' g)", att_c$yi)) +
  labs(x = "Assumed pre-post correlation r", y = "Implied change-score SMD")


## -----------------------------------------------------------------------------
#| label: implied-r
sd_rep <- setNames(att_y$sd, att_y$treat)              # reported change-score SDs, 2.61 and 0.8
# r_needed() takes a baseline SD, a final SD and a reported change SD, and returns the r that reproduces it
r_needed <- \(sb, se, sdc) uniroot(\(r) sd_change(sb, se, r) - sdc, c(0, 0.9999))$root
tibble::tibble(Arm = c("Fluoxetine", "Nortriptyline"),
               `Baseline SD` = c(att$sbF, att$sbN), `Week-8 SD` = c(att$seF, att$seN),
               `Reported change SD` = sd_rep[c("Fluoxetine", "Nortriptyline")],
               `Correlation needed` = c(r_needed(att$sbF, att$seF, sd_rep[["Fluoxetine"]]),
                              r_needed(att$sbN, att$seN, sd_rep[["Nortriptyline"]]))) |>
  kable(digits = c(0, 1, 1, 2, 3), align = "lcccc", caption = "Attari 2006, the pre-post correlation needed to produce each reported change-score SD.")


## -----------------------------------------------------------------------------
#| label: ancova
# anc_attari() takes an assumed correlation r and returns the ANCOVA-type SMD of nortriptyline vs
# fluoxetine in Attari 2006 (d, > 0 favours fluoxetine) and its variance (v), used below to correct the trial
anc_attari <- function(r) {
  sd_e <- sqrt((att$seF^2 + att$seN^2) / 2); sd_b <- sqrt((att$sbF^2 + att$sbN^2) / 2)
  d <- ((att$eN - att$eF) - r * sd_e / sd_b * (att$bN - att$bF)) / sd_e
  c(d = d, v = (2 / 20) * (1 - r^2) + d^2 / 80)
}
map_dfr(c(0.3, 0.5, 0.7), \(r) c(r = r, anc_attari(r))) |>
  rename(`Assumed r` = r, `ANCOVA-type SMD` = d, Variance = v) |>
  kable(digits = 2, align = "ccc", caption = "Attari 2006, ANCOVA-type SMD (nortriptyline vs fluoxetine, > 0 favours fluoxetine) by assumed correlation r.")


## -----------------------------------------------------------------------------
#| label: fragility
# fragility_index() takes the events and sample sizes of two arms (e1/n1, e2/n2) and returns the
# number of patients whose outcome must change for Fisher's exact P to reach alpha (NA if P is
# already >= alpha). It measures how much a "significant" result rests on a handful of patients.
fragility_index <- function(e1, n1, e2, n2, alpha = 0.05) {
  p <- \(a, c) fisher.test(matrix(c(a, n1 - a, c, n2 - c), 2))$p.value
  if (p(e1, e2) >= alpha) return(NA_integer_)
  k <- 0
  while (p(e1, e2) < alpha) { if (e1 / n1 < e2 / n2) e1 <- e1 + 1 else e2 <- e2 + 1; k <- k + 1 }
  k
}
tibble::tibble(`Responders, fluoxetine` = "10/20", `Responders, nortriptyline` = "2/20",
               `Fisher's exact P` = sprintf("%.3f", fisher.test(matrix(c(10, 10, 2, 18), 2))$p.value),
               `Fragility index` = fragility_index(10, 20, 2, 20)) |>
  kable(align = "cccc", caption = "Attari 2006, response at week 8 and its fragility index.")


## -----------------------------------------------------------------------------
#| label: tbl-nma-sens
#| tbl-cap: "Zhou et al. NMA, with Attari 2006 as published, corrected and excluded (frequentist arm-level NMA). SMD vs pill placebo."
ad2 <- arm_data(filter(arms, study != "Attari 2006"), "Pill-PBO"); f2 <- nma_freq(ad2)
ad3 <- ad1; a <- anc_attari(0.5)
ad3$y[ad3$arm == "Attari 2006 Fluoxetine"] <- 0
ad3$y[ad3$arm == "Attari 2006 Nortriptyline"] <- a[["d"]]
ad3$v[ad3$study == "Attari 2006"] <- a[["v"]] / 2; ad3$se <- sqrt(ad3$v)
f3 <- nma_freq(ad3)
sens <- list(`All trials (as published)` = list(f = f1, ad = ad1), `Attari corrected (ANCOVA)` = list(f = f3, ad = ad3),
             `Attari excluded` = list(f = f2, ad = ad2))
# imap_dfr() (purrr) applies the function to each element of the list and its name, binding the rows
sens_tab <- imap_dfr(sens, \(s, nm) {
  e <- nma_effects(s$f, s$ad); g <- \(t) with(filter(e, treat == t), fmt_ci(est, lo, hi))
  ef <- filter(e, treat == "Fluoxetine")
  tibble::tibble(Analysis = nm, `Fluoxetine (95% CI)` = g("Fluoxetine"),
                 `Fluoxetine, 95% prediction interval` = sprintf("%.2f to %.2f", ef$pi_lo, ef$pi_hi),
                 `Nortriptyline (95% CI)` = g("Nortriptyline"), τ = sprintf("%.2f", nma_tau(s$f)),
                 p = node_split(s$ad, s$f, "Fluoxetine", "Pill-PBO")$p, pi_hi = ef$pi_hi)
})
sens_tab |> mutate(`Inconsistency P` = fmt_p(p)) |> select(-p, -pi_hi) |> kable(align = "lccccc")


## -----------------------------------------------------------------------------
#| label: tbl-nma-probs
#| tbl-cap: "Bayesian NMA, fluoxetine vs pill placebo, with the posterior probabilities that the SMD is below 0 (any benefit) and below −0.35 (a clinically important benefit)."
lab <- c(zhou_full = "All trials (as published)", zhou_anc = "Attari corrected (ANCOVA)", zhou_noatt = "Attari excluded")
draws |> group_by(fit) |>
  summarise(`SMD (95% CrI)` = fmt_ci(median(b_trtFluoxetine), quantile(b_trtFluoxetine, 0.025), quantile(b_trtFluoxetine, 0.975)),
            `P(SMD < 0)` = sprintf("%.3f", mean(b_trtFluoxetine < 0)),
            `P(SMD < −0.35)` = sprintf("%.2f", mean(b_trtFluoxetine < -0.35))) |>
  mutate(fit = lab[fit]) |> rename(Analysis = fit) |>
  arrange(match(Analysis, lab)) |> kable(align = "lccc")


## -----------------------------------------------------------------------------
#| label: tbl-zhou-sucra
#| tbl-cap: "SUCRA and 95% rank intervals (among 32 treatments, 1 = best) for the eight antidepressants and fluoxetine + CBT in the Bayesian NMA, with the posterior median SMD vs pill placebo."
# sucra() takes a data frame of posterior draws (columns b_trt...) and returns, for every treatment,
# its SUCRA, the 2.5th to 97.5th percentiles of its rank and its posterior median SMD, so that the
# ranking's uncertainty and the size of the effect behind it are both visible.
# rank() gives rank 1 to the lowest (most negative, most favourable) SMD in each draw.
sucra <- function(d) {
  m <- as.matrix(select(d, starts_with("b_trt"))); colnames(m) <- sub("^b_trt", "", colnames(m))
  m <- cbind(PillPBO = 0, m); rk <- t(apply(m, 1, rank))
  tibble::tibble(trt = colnames(m), SUCRA = (ncol(m) - colMeans(rk)) / (ncol(m) - 1),
                 rank_ci = apply(rk, 2, \(r) sprintf("%d to %d", as.integer(quantile(r, 0.025)), as.integer(quantile(r, 0.975)))),
                 smd = apply(m, 2, median))
}
drugs <- c("FluoxetineCBT", "Fluoxetine", "Duloxetine", "Venlafaxine", "Mirtazapine", "Sertraline", "Paroxetine", "Escitalopram", "Citalopram")
su_all <- sucra(d_full); su_no <- sucra(filter(draws, fit == "zhou_noatt"))
su_tab <- left_join(su_all |> rename(`SMD, all trials` = smd, `SUCRA, all trials` = SUCRA, `Rank, 95% interval (all trials)` = rank_ci),
                    su_no |> select(trt, `SMD, Attari excluded` = smd, `SUCRA, Attari excluded` = SUCRA), by = "trt") |>
  filter(trt %in% drugs) |> arrange(desc(`SUCRA, all trials`)) |> rename(Treatment = trt)
fl <- filter(su_tab, Treatment == "Fluoxetine"); fc <- filter(su_tab, Treatment == "FluoxetineCBT")   # rows quoted below
kable(su_tab, digits = 2)


## -----------------------------------------------------------------------------
#| label: tbl-lyus
#| tbl-cap: "Fluoxetine vs placebo in three NMAs, with and without Attari 2006, re-analysed with the arm-level NMA of this chapter, beside the published estimate (95% CrI for the Lancet NMAs, 95% CI for Cochrane)."
cip <- read_csv("data/ch18/cipriani_arms.csv", show_col_types = FALSE)
het <- read_csv("data/ch18/hetrick_arms.csv", show_col_types = FALSE)
cip_arms <- filter(cip, !is.na(mean)) |> select(study, treat, mean, sd, n)
adc1 <- arm_data(cip_arms, "Placebo"); fc1 <- nma_freq(adc1)
adc2 <- arm_data(filter(cip_arms, study != "Attari 2006"), "Placebo"); fc2 <- nma_freq(adc2)
adh  <- arm_data(het, "Placebo"); fh <- nma_freq(adh)
lyus_tab <- tibble::tribble(~NMA, ~Analysis, ~Published, ~fit, ~ad,
  "Cipriani 2016", "All trials",            "-0.51 (-0.99 to -0.03)", fc1, adc1,
  "Cipriani 2016", "Attari excluded",       "not published",          fc2, adc2,
  "Zhou 2020",     "All trials",            "-0.51 (-0.84 to -0.18)", f1,  ad1,
  "Zhou 2020",     "Attari excluded",       "not published",          f2,  ad2,
  "Hetrick 2021",  "No Attari (by design)", "-0.20 (-0.28 to -0.11)", fh,  adh) |>
  mutate(est = map2_dbl(fit, ad, \(f, a) filter(nma_effects(f, a), treat == "Fluoxetine")$est),
         `Re-analysis, SMD (95% CI)` = map2_chr(fit, ad, fx),
         `Inconsistency P (fluoxetine vs placebo)` = map2_chr(fit, ad, \(f, a) {
           ref <- levels(a$trt)[1]; fmt_p(node_split(a, f, "Fluoxetine", ref)$p) }))
lyus_tab |> select(-fit, -ad, -est) |> rename(`Published SMD` = Published) |> kable(align = "llccc")
no_att <- filter(lyus_tab, Analysis != "All trials")$est     # the three estimates without Attari 2006


## -----------------------------------------------------------------------------
#| label: response
resp <- cip |>
  filter(.by = study, all(c("Fluoxetine", "Placebo") %in% treat)) |>
  filter(treat %in% c("Fluoxetine", "Placebo"), !is.na(responders)) |>
  reframe(.by = study, ai = responders[treat == "Fluoxetine"], n1i = responders_n[treat == "Fluoxetine"],
          ci = responders[treat == "Placebo"], n2i = responders_n[treat == "Placebo"])
rr <- rma(measure = "RR", ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = resp, method = "REML", test = "knha")
rr_pr <- predict(rr, transf = exp)
# print(rr)   # full model summary on the log scale
tibble::tibble(Trials = rr$k, `Risk ratio of response (95% CI)` = fmt_ci(rr_pr$pred, rr_pr$ci.lb, rr_pr$ci.ub),
               `95% prediction interval` = sprintf("%.2f to %.2f", rr_pr$pi.lb, rr_pr$pi.ub), `τ (log RR scale)` = sprintf("%.2f", sqrt(rr$tau2))) |>
  kable(align = "cccc", caption = "Response, fluoxetine vs placebo, direct evidence from the placebo-controlled trials (RR > 1 favours fluoxetine).")

