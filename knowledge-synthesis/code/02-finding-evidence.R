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


## -----------------------------------------------------------------------------
#| label: sens-prec-toy
# Hypothetical search: numbers chosen for illustration only
n_relevant_all       <- 50     # all relevant trials that exist
n_retrieved          <- 2000   # everything the search returned
n_relevant_retrieved <- 45     # relevant trials among the retrieved records

sensitivity <- n_relevant_retrieved / n_relevant_all
precision   <- n_relevant_retrieved / n_retrieved

kable(data.frame(Measure = c("Sensitivity", "Precision"),
                 Calculation = c("45 / 50", "45 / 2000"),
                 Value = sprintf("%.2f%%", 100 * c(sensitivity, precision))),
      caption = "Sensitivity and precision of a hypothetical search.")


## -----------------------------------------------------------------------------
#| label: dedup-toy
toy_refs <- data.frame(
  database = c("MEDLINE", "Embase", "Embase", "CENTRAL"),
  doi      = c("10.1000/a1", "10.1000/a1", "10.1000/b2", "10.1000/c3"),
  title    = c("Trial A", "Trial A.", "Trial B", "Trial C"))

toy_refs$duplicate <- duplicated(tolower(toy_refs$doi))  # TRUE for 2nd and later copies
kable(toy_refs, col.names = c("Database", "DOI", "Title", "Duplicate?"),
      caption = "Four toy records, one of them a duplicate.")
# sum(toy_refs$duplicate)   # number of duplicates removed, quoted below


## flowchart TD
##   A["Records from databases<br/>CENTRAL = 841<br/>MEDLINE = 1528<br/>Embase = 2417"] --> B
##   A2["Other sources<br/>Registers = 142<br/>Grey literature = 37"] --> B
##   B["Duplicates removed = 1004<br/>After deduplication<br/>n = 3961"] --> C
##   C["Titles and abstracts screened<br/>n = 3961"] --> D
##   C --> E["Excluded<br/>n = 3541"]
##   D["Full texts assessed<br/>n = 420"] --> F
##   D --> G["Excluded, with reasons<br/>Wrong population = 189<br/>Wrong intervention = 97<br/>Wrong outcome = 62<br/>Duplicate study = 30<br/>n = 378"]
##   F["Studies included in the review<br/>n = 42"] --> H
##   H["Studies included in the meta-analysis<br/>n = 38"]

## -----------------------------------------------------------------------------
#| label: prisma2020
#| eval: false
# library(PRISMA2020)   # official PRISMA 2020 flow diagrams
# 
# # Start from the package's template and overwrite the counts
# csv_file   <- system.file("extdata", "PRISMA.csv", package = "PRISMA2020")
# flow_input <- read.csv(csv_file)
# 
# # set_n() takes the template data frame, the name of one box (field) and a
# # count n, and returns the data frame with that box's count replaced.
# # It lets the counts be set one readable line at a time.
# set_n <- function(df, field, n) { df$n[df$data == field] <- n; df }
# 
# flow_input <- flow_input |>
#   set_n("database_results",         4823) |>   # 841 + 1528 + 2417 + 37 grey lit.
#   set_n("register_results",          142) |>
#   set_n("duplicates",               1004) |>
#   set_n("records_screened",         3961) |>   # 4823 + 142 - 1004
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
# flow_data <- PRISMA_data(flow_input)      # template -> list the plot function reads
# PRISMA_flowdiagram(flow_data,
#                    interactive   = TRUE,    # clickable boxes, see the text below
#                    previous      = FALSE,   # not an update of an earlier review
#                    other         = FALSE,   # no separate "other methods" arm, so the
#                                             # 37 grey-literature records sit in the database box
#                    meta_analysis = TRUE)    # show the meta-analysis box


## -----------------------------------------------------------------------------
#| label: kappa-hand
reviewer1 <- c(1, 0, 1, 1, 0, 1, 0, 0, 1, 1)
reviewer2 <- c(1, 0, 1, 0, 0, 1, 0, 1, 1, 1)

# 2 x 2 table of decisions: rows reviewer 1, columns reviewer 2
tab <- table(factor(reviewer1, 1:0, c("Include", "Exclude")),
             factor(reviewer2, 1:0, c("Include", "Exclude")))
kable(as.data.frame.matrix(tab),
      caption = "Decisions of the two reviewers (rows reviewer 1, columns reviewer 2).")

p_o <- mean(reviewer1 == reviewer2)                  # observed agreement
p_e <- mean(reviewer1) * mean(reviewer2) +           # both include by chance
       (1 - mean(reviewer1)) * (1 - mean(reviewer2)) # both exclude by chance
kappa <- (p_o - p_e) / (1 - p_e)

kable(data.frame(Quantity = c("Observed agreement, P_o", "Chance agreement, P_e", "Cohen's kappa"),
                 Value = round(c(p_o, p_e, kappa), 2)),
      caption = "Cohen's kappa calculated by hand.")


## -----------------------------------------------------------------------------
#| label: kappa-irr
#| eval: !expr requireNamespace("irr", quietly = TRUE)
irr::kappa2(cbind(reviewer1, reviewer2))   # Cohen's kappa for two raters


## -----------------------------------------------------------------------------
#| label: kappa-prevalence
# cohen_kappa() takes two 0/1 vectors of screening decisions (same records,
# same order) and returns observed agreement, chance agreement and kappa.
# It packages the hand calculation above so it can be reused.
cohen_kappa <- function(r1, r2) {
  p_o <- mean(r1 == r2)
  p_e <- mean(r1) * mean(r2) + (1 - mean(r1)) * (1 - mean(r2))
  c(p_o = p_o, p_e = p_e, kappa = (p_o - p_e) / (1 - p_e))
}

# Rare inclusions: 100 records, each reviewer includes 3, both include record 1
rare1 <- rep(0, 100); rare1[c(1, 2, 3)] <- 1
rare2 <- rep(0, 100); rare2[c(1, 4, 5)] <- 1

k_small <- cohen_kappa(reviewer1, reviewer2)
k_rare  <- cohen_kappa(rare1, rare2)

kable(data.frame(Example = c("10 records, 60% included", "100 records, 3% included"),
                 `Observed agreement` = round(c(k_small["p_o"], k_rare["p_o"]), 2),
                 `Chance agreement`   = round(c(k_small["p_e"], k_rare["p_e"]), 2),
                 Kappa                = round(c(k_small["kappa"], k_rare["kappa"]), 2),
                 check.names = FALSE),
      caption = "Cohen's kappa when inclusions are common and when they are rare.")


## -----------------------------------------------------------------------------
#| label: rentrez-steps
#| eval: false
# library(rentrez)   # R interface to NCBI's Entrez (PubMed) API
# library(xml2)      # read and query XML documents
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
# # 2. Retrieve the PMIDs (up to 500, newest first)
# pmids <- entrez_search(db = "pubmed", term = query,
#                        retmax = 500, sort = "pub date")$ids
# 
# # 3. Fetch the first 50 records as XML text (at most 200 per request)
# xml_raw <- entrez_fetch(db = "pubmed", id = pmids[1:50],
#                         rettype = "xml", parsed = FALSE)
# records <- xml_find_all(read_xml(xml_raw),     # read_xml() parses the text,
#                         ".//PubmedArticle")    # xml_find_all() picks out each article
# length(records)         # 50, one element per article


## -----------------------------------------------------------------------------
#| label: parse-functions
# extract_text() takes one XML node and an XPath, and returns the text of
# the first matching element as a character string, or NA if there is none.
# It is needed because many records lack some fields (an abstract, a year),
# and xml2 would otherwise return an empty "xml_missing" object.
extract_text <- function(node, xpath) {
  result <- xml_find_first(node, xpath)        # xml2: first match, or xml_missing
  if (inherits(result, "xml_missing")) return(NA_character_)
  xml_text(result)                             # xml2: the text between the tags
}

# parse_article() takes one <PubmedArticle> node and returns a one-row data
# frame (PMID, title, journal, abbreviation, year, abstract). It turns the
# nested XML into the rectangular data that R summarises and screens.
parse_article <- function(node) {
  year <- extract_text(node, ".//PubDate/Year")
  if (is.na(year)) year <- extract_text(node, ".//PubDate/MedlineDate")  # e.g. "2024 Jan-Feb"
  data.frame(
    PMID          = extract_text(node, ".//PMID"),
    Title         = extract_text(node, ".//ArticleTitle"),
    Journal       = extract_text(node, ".//Journal/Title"),
    JournalAbbrev = extract_text(node, ".//Journal/ISOAbbreviation"),
    Year          = year,
    Abstract      = paste(xml_text(xml_find_all(node, ".//Abstract/AbstractText")),
                          collapse = " "),     # structured abstracts have several parts
    stringsAsFactors = FALSE
  )
}


## -----------------------------------------------------------------------------
#| label: parse-toy
toy_xml <- '
<PubmedArticleSet>
  <PubmedArticle><MedlineCitation>
    <PMID>11111111</PMID>
    <Article>
      <Journal><JournalIssue><PubDate><Year>2024</Year></PubDate></JournalIssue>
        <Title>Toy Journal of Medicine</Title><ISOAbbreviation>Toy J Med</ISOAbbreviation></Journal>
      <ArticleTitle>A toy randomised trial.</ArticleTitle>
      <Abstract><AbstractText>Background part.</AbstractText>
                <AbstractText>Results part.</AbstractText></Abstract>
    </Article></MedlineCitation></PubmedArticle>
  <PubmedArticle><MedlineCitation>
    <PMID>22222222</PMID>
    <Article>
      <Journal><JournalIssue><PubDate><MedlineDate>2023 Nov-Dec</MedlineDate></PubDate></JournalIssue>
        <Title>Another Toy Journal</Title><ISOAbbreviation>Another Toy J</ISOAbbreviation></Journal>
      <ArticleTitle>A trial without an abstract.</ArticleTitle>
    </Article></MedlineCitation></PubmedArticle>
</PubmedArticleSet>'

toy_records <- xml_find_all(read_xml(toy_xml), ".//PubmedArticle")
extract_text(toy_records[[2]], ".//PubDate/Year")   # NA: the second record has no Year

toy_df <- do.call(rbind, lapply(toy_records, parse_article))   # one row per record
kable(toy_df, caption = "The two toy records after parse_article().")


## -----------------------------------------------------------------------------
#| label: split-toy
toy_ids <- c("a", "b", "c", "d", "e")
split(toy_ids, ceiling(seq_along(toy_ids) / 2))   # batches 1, 2 and 3


## -----------------------------------------------------------------------------
#| label: fetch-rcts
# build_query() takes a vector of MeSH terms, start and end dates
# ("YYYY/MM/DD") and optional journal abbreviations, and returns one PubMed
# query string restricted to randomised trials in humans. Building the
# query in code means the same rules are applied every time it is changed.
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

# write_search_log() takes the query, the count PubMed reported, the number
# of records downloaded and a file name, writes a one-row CSV with today's
# date, and returns that row invisibly. It is the permanent record of the
# search that the flow diagram reads later.
write_search_log <- function(query, count, n_fetched, log_csv) {
  log <- data.frame(database  = "MEDLINE (PubMed, via rentrez)",
                    date      = as.character(Sys.Date()),
                    query     = query,
                    count     = count,       # what PubMed reported
                    n_fetched = n_fetched)   # what we actually downloaded
  write.csv(log, log_csv, row.names = FALSE)
  invisible(log)
}

# fetch_rcts() takes the same arguments as build_query(), a maximum number
# of records (retmax) and an optional output file. It runs the live PubMed
# search and returns a data frame with one row per article, saving the
# records and their search log if out_csv is given. It needs network access.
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
#| label: build-query-demo
demo_query <- build_query(
  mesh_terms = c("heart failure", "atrial fibrillation",
                 "coronary artery disease", "hypertension", "stroke"),
  journals   = c("N Engl J Med", "Lancet", "JAMA", "BMJ",
                 "JAMA Cardiol", "Circulation"),
  start      = "2023/01/01",
  end        = "2024/12/31")
cat(str_wrap(demo_query, width = 70))   # stringr::str_wrap() breaks the long string into lines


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
# nrow(cv_rcts)   # number of saved records, shown in the search log table below


## -----------------------------------------------------------------------------
#| label: search-log
search_log <- read.csv("data/cv_rcts_demo_log.csv", stringsAsFactors = FALSE)
search_log |>
  select(database, date, count, n_fetched) |>
  kable(col.names = c("Database", "Date searched", "Records reported by PubMed",
                      "Records downloaded"),
        caption = "The saved search log.")
# identical(search_log$query, demo_query)   # TRUE: the logged query is the one built above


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
#| fig-cap: "Randomised trials retrieved by the saved search, by journal and year of the print issue."
#| fig-width: 7
#| fig-height: 4
cv_rcts |>
  count(JournalAbbrev, Year) |>
  ggplot(aes(x = factor(Year), y = n, fill = JournalAbbrev)) +
  geom_col(position = "dodge") +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Year of print issue", y = "Number of trials", fill = NULL) +
  theme(legend.position = "bottom")


## -----------------------------------------------------------------------------
#| label: epmc
if (!file.exists("data/epmc_hf_trials.csv")) {
  # europepmc::epmc_search() sends the query to Europe PMC and returns a
  # data frame with one row per record (at most `limit` rows)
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
  kable(col.names = c("Title", "Journal", "Year", "PMID"),
        caption = "The first three records of the saved Europe PMC search.")


## -----------------------------------------------------------------------------
#| label: epmc-summary
epmc_check <- data.frame(
  Check = c("Records in the saved file",
            "Trial or review protocols",
            "Title mentions heart failure",
            "Not from PubMed/MEDLINE (e.g. preprints)"),
  Records = c(nrow(epmc_hf),
              sum(grepl("protocol", epmc_hf$pubType, ignore.case = TRUE)),
              sum(grepl("heart failure", epmc_hf$title, ignore.case = TRUE)),
              sum(epmc_hf$source != "MED")))
kable(epmc_check, caption = "What the saved Europe PMC search contains.")


## -----------------------------------------------------------------------------
#| label: epmc-check-live
#| eval: false
# q_epmc <- 'MESH:"Heart Failure" AND PUB_TYPE:"Clinical Trial" AND FIRST_PDATE:[2022 TO 2024]'
# n_hits <- europepmc::epmc_hits(q_epmc)   # number of matching records, no download
# n_hits                                   # compare with nrow() of what is saved


## -----------------------------------------------------------------------------
#| label: count-medline
medline_n <- nrow(cv_rcts)        # records downloaded = records entering screening
if (medline_n != search_log$count) {
  warning("Records downloaded differ from the count PubMed reported: check retmax")
}
# medline_n   # the MEDLINE count used in the flow diagram, quoted below


## -----------------------------------------------------------------------------
#| label: count-ris-demo
# count_ris() takes a vector of RIS file paths and returns the total number
# of records in them, counted as lines starting "TY  - ". It gives a
# package-free check of the number of records exported from a database.
count_ris <- function(files) {
  # "^" anchors the pattern at the start of a line; the two spaces are part
  # of the RIS format, so "TY  - " must be matched exactly
  sum(vapply(files, function(f) sum(grepl("^TY  - ", readLines(f, warn = FALSE))),
             numeric(1)))
}

# A two-record RIS file, invented for illustration
toy_ris <- tempfile(fileext = ".ris")
writeLines(c("TY  - JOUR", "TI  - A first toy trial", "PY  - 2024", "ER  - ",
             "TY  - JOUR", "TI  - A second toy trial", "PY  - 2023", "ER  - "),
           toy_ris)
count_ris(toy_ris)   # 2 records


## -----------------------------------------------------------------------------
#| label: count-exports
#| eval: false
# library(synthesisr)   # read, combine and deduplicate bibliographic files
# 
# # All export files for each database (several files if the export was split)
# central_files <- list.files("data/raw", pattern = "^central_.*\\.ris$", full.names = TRUE)
# embase_files  <- list.files("data/raw", pattern = "^embase_.*\\.ris$",  full.names = TRUE)
# 
# # read_refs() (synthesisr) reads RIS or BibTeX files, one row per record
# central_refs <- read_refs(central_files)
# embase_refs  <- read_refs(embase_files)
# central_n <- nrow(central_refs)
# embase_n  <- nrow(embase_refs)
# 
# # The same count without any package, using count_ris() defined above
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

# Show every count with its source
kable(data.frame(
  Stage  = c("CENTRAL", "MEDLINE", "Embase", "Registers", "Grey literature",
             "Records identified", "Duplicates removed", "Titles and abstracts screened",
             "Excluded at title and abstract", "Full texts assessed",
             "Excluded at full text", "Included in the review", "Included in the meta-analysis"),
  n      = unlist(counts[c("central", "medline", "embase", "registers", "greylit",
                           "identified", "duplicates", "screened", "ta_excluded",
                           "full_text", "ft_excluded", "included", "meta")]),
  Source = c("placeholder", "saved PubMed search", "placeholder", "placeholder",
             "placeholder", "sum of the five sources", "placeholder",
             "identified minus duplicates", "screened minus full texts",
             "placeholder (rows of passed_ta_df)", "full texts minus included",
             "placeholder (rows of included_df)", "placeholder (in_meta_analysis)")),
  row.names = FALSE, caption = "Every number in the flow diagram, from the counts object.")


## -----------------------------------------------------------------------------
#| label: prisma-mermaid-auto
#| output: asis
library(glue)   # glue(): paste strings with {expressions} filled in

# Exclusion reasons, one per line inside the box
reasons <- paste(glue("{names(ft_reasons)} = {ft_reasons}"), collapse = "<br/>")

mermaid_code <- glue('
flowchart TD
  A["Records from databases<br/>CENTRAL = {counts$central}<br/>MEDLINE = {counts$medline}<br/>Embase = {counts$embase}"] --> B
  A2["Other sources<br/>Registers = {counts$registers}<br/>Grey literature = {counts$greylit}"] --> B
  B["Records identified, n = {counts$identified}<br/>Duplicates removed, n = {counts$duplicates}"] --> C
  C["Titles and abstracts screened<br/>n = {counts$screened}"] --> D
  C --> E["Excluded<br/>n = {counts$ta_excluded}"]
  D["Full texts assessed<br/>n = {counts$full_text}"] --> F
  D --> G["Excluded, with reasons<br/>{reasons}<br/>n = {counts$ft_excluded}"]
  F["Studies included in the review<br/>n = {counts$included}"] --> H
  H["Studies included in the meta-analysis<br/>n = {counts$meta}"]
')

cat("```{mermaid}", mermaid_code, "```", sep = "\n")


## -----------------------------------------------------------------------------
#| label: prisma-compare
prisma_boxes <- data.frame(
  Box = c("Records from databases (incl. grey literature)", "Records from registers",
          "Duplicates removed", "Records screened", "Records excluded",
          "Full-text reports assessed", "Reports excluded",
          "Studies included in the review", "Studies in the meta-analysis"),
  `Hand-typed (fig-prisma2020)` = c(4823, 142, 1004, 3961, 3541, 420, 378, 42, 38),
  `From counts (fig-prisma2020-auto)` = c(
    counts$central + counts$medline + counts$embase + counts$greylit,
    counts$registers, counts$duplicates, counts$screened, counts$ta_excluded,
    counts$full_text, counts$ft_excluded, counts$included, counts$meta),
  check.names = FALSE)
prisma_boxes$Differs <- ifelse(prisma_boxes[[2]] != prisma_boxes[[3]], "yes", "")
kable(prisma_boxes, caption = "Counts in the two PRISMA 2020 diagrams.")


## -----------------------------------------------------------------------------
#| label: fig-prisma2020-auto
#| fig-cap: "The official PRISMA 2020 flow diagram, drawn from the `counts` object."
#| out-width: "100%"
#| out-height: "850px"
library(PRISMA2020)

# set_n() replaces the count of one box of the template, as in @sec-search-prisma
set_n <- function(df, field, n) { df$n[df$data == field] <- n; df }
csv_file <- system.file("extdata", "PRISMA.csv", package = "PRISMA2020")

flow_input <- read.csv(csv_file) |>
  set_n("database_results",  counts$central + counts$medline + counts$embase +
                             counts$greylit) |>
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

# Grey literature is added to the database box here, as in @fig-prisma2020,
# so that the boxes add up. PRISMA 2020 can show it in its own
# "other methods" arm with other = TRUE
PRISMA_flowdiagram(PRISMA_data(flow_input),
                   interactive = TRUE, previous = FALSE,
                   other = FALSE, meta_analysis = TRUE)


## -----------------------------------------------------------------------------
#| label: update-search
#| eval: false
# last_end <- as.Date("2024-12-31")           # end of the saved search's [PDAT] range
# start    <- last_end - 30                    # one month of overlap
# today    <- Sys.Date()
# new_results <- fetch_rcts(
#   mesh_terms = c("heart failure", "atrial fibrillation",
#                  "coronary artery disease", "hypertension", "stroke"),
#   journals   = c("N Engl J Med", "Lancet", "JAMA", "BMJ",
#                  "JAMA Cardiol", "Circulation"),
#   start      = format(start, "%Y/%m/%d"),    # PubMed's YYYY/MM/DD format
#   end        = format(today, "%Y/%m/%d"),
#   out_csv    = paste0("data/update_", today, ".csv"))
# new_results <- new_results[!new_results$PMID %in% cv_rcts$PMID, ]  # drop records already held
# cat(nrow(new_results), "new articles published after", format(last_end), "\n")

