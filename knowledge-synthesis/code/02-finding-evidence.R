# R code for chapter: 02-finding-evidence.qmd
# From 'Knowledge Synthesis in Health Research' (J.M. Brophy).
# Run from the book's folder so that data/ is found.
# Lines starting with '## ' are not run by default (e.g. live database queries).

## -----------------------------------------------------------------------------
#| label: setup-ch02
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
  library(xml2)
  library(stringr)
  library(kableExtra)
})


## flowchart TD
##   A["Records from databases<br/>CENTRAL = 841<br/>MEDLINE = 1923<br/>Embase = 2417"] --> B
##   A2["Other sources<br/>Registers = 142<br/>Grey literature = 37"] --> B
##   B["After deduplication<br/>n = 3961"] --> C
##   C["Titles and abstracts screened<br/>n = 3961"] --> D
##   C --> E["Excluded<br/>n = 3541"]
##   D["Full texts assessed<br/>n = 420"] --> F
##   D --> G["Excluded, with reasons<br/>Wrong population: 189<br/>Wrong intervention: 97<br/>Wrong outcome: 62<br/>Duplicate study: 30<br/>n = 378"]
##   F["Studies included in the review<br/>n = 42"] --> H
##   H["Studies included in the meta-analysis<br/>n = 38"]

## -----------------------------------------------------------------------------
#| label: prisma2020
#| eval: false
# library(PRISMA2020)
# 
# # Start from the package's template and overwrite the counts
# csv_file   <- system.file("extdata", "PRISMA.csv", package = "PRISMA2020")
# flow_input <- read.csv(csv_file)
# set_n <- function(df, field, n) { df$n[df$data == field] <- n; df }
# 
# flow_input <- flow_input |>
#   set_n("database_results",         4823) |>
#   set_n("register_results",          142) |>
#   set_n("duplicates",               1004) |>
#   set_n("records_screened",         3961) |>
#   set_n("records_excluded",         3541) |>
#   set_n("dbr_sought_reports",        420) |>
#   set_n("dbr_notretrieved_reports",    0) |>
#   set_n("dbr_assessed",              420) |>
#   set_n("dbr_excluded",              378) |>
#   set_n("new_studies",                42) |>
#   set_n("new_reports",                42) |>
#   set_n("total_studies",              42) |>
#   set_n("total_reports",              42) |>
#   set_n("total_studies_ma",           38) |>
#   set_n("total_reports_ma",           38)
# 
# flow_data <- PRISMA_data(flow_input)
# PRISMA_flowdiagram(flow_data,
#                    interactive   = TRUE,
#                    previous      = FALSE,   # not an update of an earlier review
#                    other         = FALSE,   # no separate "other methods" arm
#                    meta_analysis = TRUE)    # show the meta-analysis box


## -----------------------------------------------------------------------------
#| label: kappa-hand
reviewer1 <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
reviewer2 <- c(1, 0, 1, 0, 0, 1, 0, 1, 1, 1)

p_o <- mean(reviewer1 == reviewer2)                  # observed agreement
p_e <- mean(reviewer1) * mean(reviewer2) +           # both include by chance
       (1 - mean(reviewer1)) * (1 - mean(reviewer2)) # both exclude by chance
kappa <- (p_o - p_e) / (1 - p_e)
round(c(observed = p_o, chance = p_e, kappa = kappa), 2)


## -----------------------------------------------------------------------------
#| label: kappa-irr
#| eval: !expr requireNamespace("irr", quietly = TRUE)
irr::kappa2(cbind(reviewer1, reviewer2))


## -----------------------------------------------------------------------------
#| label: rentrez-steps
#| eval: false
# library(rentrez)
# library(xml2)
# 
# query <- '("heart failure"[MeSH Terms] OR "atrial fibrillation"[MeSH Terms])
#           AND "randomized controlled trial"[Publication Type]
#           AND "humans"[MeSH Terms]
#           AND (2022/01/01:2024/12/31[PDAT])'
# 
# # 1. Count the matching records (retmax = 0 returns the count only)
# res <- entrez_search(db = "pubmed", term = query, retmax = 0)
# res$count               # total number of records matching the query
# res$QueryTranslation    # the query as PubMed actually interpreted it
# 
# # 2. Retrieve the PMIDs
# pmids <- entrez_search(db = "pubmed", term = query,
#                        retmax = 500, sort = "pub date")$ids
# 
# # 3. Fetch the records as XML (at most 200 per request)
# xml_raw <- entrez_fetch(db = "pubmed", id = pmids[1:50],
#                         rettype = "xml", parsed = FALSE)
# records <- xml_find_all(read_xml(xml_raw), ".//PubmedArticle")
# length(records)


## -----------------------------------------------------------------------------
#| label: parse-functions
# Extract the text of the first node matching an XPath, or NA if absent
extract_text <- function(node, xpath) {
  result <- xml_find_first(node, xpath)
  if (inherits(result, "xml_missing")) return(NA_character_)
  xml_text(result)
}

# One PubMed record -> one row
parse_article <- function(node) {
  year <- extract_text(node, ".//PubDate/Year")
  if (is.na(year)) year <- extract_text(node, ".//PubDate/MedlineDate")
  data.frame(
    PMID          = extract_text(node, ".//PMID"),
    Title         = extract_text(node, ".//ArticleTitle"),
    Journal       = extract_text(node, ".//Journal/Title"),
    JournalAbbrev = extract_text(node, ".//Journal/ISOAbbreviation"),
    Year          = year,
    Abstract      = paste(xml_text(xml_find_all(node, ".//Abstract/AbstractText")),
                          collapse = " "),
    stringsAsFactors = FALSE
  )
}


## -----------------------------------------------------------------------------
#| label: fetch-rcts
# Assemble a PubMed query from its parts
build_query <- function(mesh_terms, start, end, journals = NULL) {
  pop_clause <- paste0("(", paste(sprintf('"%s"[MeSH Terms]', mesh_terms),
                                  collapse = " OR "), ")")
  journal_clause <- if (is.null(journals)) "" else
    paste0(" AND (", paste(sprintf('"%s"[TA]', journals), collapse = " OR "), ")")
  paste0(
    pop_clause, journal_clause,
    ' AND "randomized controlled trial"[Publication Type]',
    ' AND "humans"[MeSH Terms]',
    sprintf(" AND (%s:%s[PDAT])", start, end),
    ' NOT ("case reports"[Publication Type] OR "letter"[Publication Type])'
  )
}

# Write a one-line record of what was searched, when, and how much was found
write_search_log <- function(query, count, n_fetched, log_csv) {
  log <- data.frame(database  = "MEDLINE (PubMed, via rentrez)",
                    date      = as.character(Sys.Date()),
                    query     = query,
                    count     = count,       # what PubMed reported
                    n_fetched = n_fetched)   # what we actually downloaded
  write.csv(log, log_csv, row.names = FALSE)
  invisible(log)
}

fetch_rcts <- function(mesh_terms, start, end, journals = NULL,
                       retmax = 5000, out_csv = NULL) {
  # 1. Build the query
  query <- build_query(mesh_terms, start, end, journals)

  # 2. Count the records, then retrieve the PMIDs
  res <- rentrez::entrez_search(db = "pubmed", term = query, retmax = 0)
  ids <- rentrez::entrez_search(db = "pubmed", term = query,
                                retmax = min(res$count, retmax),
                                sort = "pub date")$ids

  # 3. Fetch and parse in batches of 200
  batches <- split(ids, ceiling(seq_along(ids) / 200))
  results <- lapply(batches, function(batch) {
    xml_raw <- rentrez::entrez_fetch(db = "pubmed", id = batch,
                                     rettype = "xml", parsed = FALSE)
    Sys.sleep(0.34)                       # at most 3 requests per second
    recs <- xml_find_all(read_xml(xml_raw), ".//PubmedArticle")
    do.call(rbind, lapply(recs, parse_article))
  })
  df <- do.call(rbind, results)

  # 4. Save the records and the search log (data/x.csv -> data/x_log.csv)
  if (!is.null(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    write.csv(df, out_csv, row.names = FALSE)
    write_search_log(query, res$count, nrow(df),
                     sub("\\.csv$", "_log.csv", out_csv))
  }
  df
}


## -----------------------------------------------------------------------------
#| label: run-search
# Rerun the search only if either saved file is missing
if (!file.exists("data/cv_rcts_demo.csv") ||
    !file.exists("data/cv_rcts_demo_log.csv")) {
  cv_rcts <- fetch_rcts(
    mesh_terms = c("heart failure", "atrial fibrillation",
                   "coronary artery disease", "hypertension", "stroke"),
    journals   = c("N Engl J Med", "Lancet", "JAMA", "BMJ",
                   "JAMA Cardiol", "Circulation"),
    start      = "2023/01/01",
    end        = "2024/12/31",
    out_csv    = "data/cv_rcts_demo.csv")
}
cv_rcts <- read.csv("data/cv_rcts_demo.csv", stringsAsFactors = FALSE)
nrow(cv_rcts)


## -----------------------------------------------------------------------------
#| label: search-log
search_log <- read.csv("data/cv_rcts_demo_log.csv", stringsAsFactors = FALSE)
search_log |>
  select(database, date, count, n_fetched) |>
  kable(col.names = c("Database", "Date searched", "Records reported", "Records downloaded"))


## -----------------------------------------------------------------------------
#| label: tbl-cv-rcts
#| tbl-cap: "The first four records retrieved."
cv_rcts |>
  select(PMID, Title, JournalAbbrev, Year) |>
  head(4) |>
  mutate(Title = str_trunc(Title, 70)) |>
  kable(col.names = c("PMID", "Title", "Journal", "Year"))


## -----------------------------------------------------------------------------
#| label: fig-cv-rcts
#| fig-cap: "Randomised trials retrieved, by journal and year."
#| fig-width: 7
#| fig-height: 4
cv_rcts |>
  count(JournalAbbrev, Year) |>
  ggplot(aes(x = factor(Year), y = n, fill = JournalAbbrev)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Year", y = "Number of trials", fill = NULL) +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: epmc
if (!file.exists("data/epmc_hf_trials.csv")) {
  epmc_hf <- europepmc::epmc_search(
    query  = 'MESH:"Heart Failure" AND PUB_TYPE:"Clinical Trial" AND FIRST_PDATE:[2022 TO 2024]',
    limit  = 500,
    output = "parsed")
  write.csv(epmc_hf, "data/epmc_hf_trials.csv", row.names = FALSE)
}
epmc_hf <- read.csv("data/epmc_hf_trials.csv", stringsAsFactors = FALSE)
epmc_hf |>
  select(title, journalTitle, pubYear, pmid) |>
  head(3) |>
  mutate(title = str_trunc(title, 70)) |>
  kable(col.names = c("Title", "Journal", "Year", "PMID"))


## -----------------------------------------------------------------------------
#| label: count-medline
medline_n <- nrow(cv_rcts)        # records downloaded = records entering screening
if (medline_n < search_log$count) {
  warning("Fewer records downloaded than PubMed reported: check retmax")
}
medline_n


## -----------------------------------------------------------------------------
#| label: count-exports
#| eval: false
# library(synthesisr)
# 
# # All export files for each database (several files if the export was split)
# central_files <- list.files("data/raw", pattern = "^central_.*\\.ris$", full.names = TRUE)
# embase_files  <- list.files("data/raw", pattern = "^embase_.*\\.ris$",  full.names = TRUE)
# 
# # Read them into data frames, one row per record
# central_refs <- read_refs(central_files)
# embase_refs  <- read_refs(embase_files)
# central_n <- nrow(central_refs)
# embase_n  <- nrow(embase_refs)
# 
# # The same count without any package: one "TY  - " line per record
# count_ris <- function(files) {
#   sum(vapply(files, function(f) sum(grepl("^TY  - ", readLines(f, warn = FALSE))),
#              numeric(1)))
# }
# count_ris(central_files)


## -----------------------------------------------------------------------------
#| label: counts
# Placeholders for sources searched by hand (in a real review, from the
# export files, as in the count-exports chunk above)
central_n   <- 841
embase_n    <- 2417
registers_n <- 142
greylit_n   <- 37

# Placeholders for the screening results
n_duplicates <- 1004                        # removed by deduplication
passed_ta_df <- data.frame(id = 1:420)      # passed title/abstract screening
included_df  <- data.frame(id = 1:42,       # included after full-text review
                           in_meta_analysis = c(rep(TRUE, 38), rep(FALSE, 4)))
ft_reasons   <- c("Wrong population"   = 189,   # reasons for full-text exclusion
                  "Wrong intervention" = 97,
                  "Wrong outcome"      = 62,
                  "Duplicate study"    = 30)

# One object holding every number in the flow diagram
counts <- list(central = central_n, medline = medline_n, embase = embase_n,
               registers = registers_n, greylit = greylit_n)
counts$identified  <- central_n + medline_n + embase_n + registers_n + greylit_n
counts$duplicates  <- n_duplicates
counts$screened    <- counts$identified - n_duplicates
counts$full_text   <- nrow(passed_ta_df)
counts$ta_excluded <- counts$screened - counts$full_text
counts$included    <- nrow(included_df)
counts$ft_excluded <- counts$full_text - counts$included
counts$meta        <- sum(included_df$in_meta_analysis)

# Internal consistency check: exclusion reasons must add up
stopifnot(sum(ft_reasons) == counts$ft_excluded)
str(counts)


## -----------------------------------------------------------------------------
#| label: prisma-mermaid-auto
#| output: asis
library(glue)

# Exclusion reasons, one per line inside the box
reasons <- paste(glue("{names(ft_reasons)}: {ft_reasons}"), collapse = "<br/>")

mermaid_code <- glue('
flowchart TD
  A["Records from databases<br/>CENTRAL = {counts$central}<br/>MEDLINE = {counts$medline}<br/>Embase = {counts$embase}"] --> B
  A2["Other sources<br/>Registers = {counts$registers}<br/>Grey literature = {counts$greylit}"] --> B
  B["Records identified: n = {counts$identified}<br/>Duplicates removed: n = {counts$duplicates}"] --> C
  C["Titles and abstracts screened<br/>n = {counts$screened}"] --> D
  C --> E["Excluded<br/>n = {counts$ta_excluded}"]
  D["Full texts assessed<br/>n = {counts$full_text}"] --> F
  D --> G["Excluded, with reasons<br/>{reasons}<br/>n = {counts$ft_excluded}"]
  F["Studies included in the review<br/>n = {counts$included}"] --> H
  H["Studies included in the meta-analysis<br/>n = {counts$meta}"]
')

cat("```{mermaid}", mermaid_code, "```", sep = "\n")


## -----------------------------------------------------------------------------
#| label: fig-prisma2020-auto
#| fig-cap: "The official PRISMA 2020 flow diagram, drawn from the `counts` object."
#| out-width: "100%"
#| out-height: "850px"
library(PRISMA2020)

set_n <- function(df, field, n) { df$n[df$data == field] <- n; df }
csv_file <- system.file("extdata", "PRISMA.csv", package = "PRISMA2020")

flow_input <- read.csv(csv_file) |>
  set_n("database_results",  counts$central + counts$medline + counts$embase) |>
  set_n("register_results",  counts$registers) |>
  set_n("duplicates",        counts$duplicates) |>
  set_n("records_screened",  counts$screened) |>
  set_n("records_excluded",  counts$ta_excluded) |>
  set_n("dbr_sought_reports",       counts$full_text) |>
  set_n("dbr_notretrieved_reports", 0) |>
  set_n("dbr_assessed",      counts$full_text) |>
  set_n("dbr_excluded",      counts$ft_excluded) |>
  set_n("new_studies",       counts$included) |>
  set_n("new_reports",       counts$included) |>
  set_n("total_studies",     counts$included) |>
  set_n("total_reports",     counts$included) |>
  set_n("total_studies_ma",  counts$meta) |>
  set_n("total_reports_ma",  counts$meta)

# Grey literature is folded into the screened total here; PRISMA 2020 can
# show it in its own "other methods" arm with other = TRUE
PRISMA_flowdiagram(PRISMA_data(flow_input),
                   interactive = TRUE, previous = FALSE,
                   other = FALSE, meta_analysis = TRUE)


## -----------------------------------------------------------------------------
#| label: update-search
#| eval: false
# last_run <- as.Date("2024-12-01")
# today    <- Sys.Date()
# new_results <- fetch_rcts(
#   mesh_terms = "heart failure",
#   start      = format(last_run, "%Y/%m/%d"),
#   end        = format(today, "%Y/%m/%d"),
#   out_csv    = paste0("data/update_", today, ".csv"))
# cat(nrow(new_results), "new articles since", format(last_run), "\n")

