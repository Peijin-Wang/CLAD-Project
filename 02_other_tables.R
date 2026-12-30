# CLAD Project Aim 2
# Table 1. Baseline characteristics by cohort and baseline definition
#
# 2026-4-3

rm(list=ls())

library(stats)
library(utils)
library(knitr)
library(kableExtra)

setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

# Read data
ctot_baseline <- read.csv("../data/ctot/baseline_deidentify.csv", stringsAsFactors = FALSE)
ltog_baseline <- read.csv("../data/ltog/baseline_deidentify_ltog.csv", stringsAsFactors = FALSE)
ctot_ideal <- readRDS("data/ctot_ideal.rds")
ltog_ideal <- readRDS("data/ltog_ideal.rds")
ctot_pract1 <- readRDS("data/ctot_pract1.rds")
ltog_pract1 <- readRDS("data/ltog_pract1.rds")

# Prepare cohorts
prepare_group <- function(x, demographics, study) {
  idx <- match(x$de_subjid, demographics$de_subjid)
  d <- demographics[idx, ]

  if (study == "ltog") {
    d$SEX <- ifelse(d$SEX == 1, "F", "M")
    d$LUNGDIS2 <- c("cystic fibrosis", "obstructive/COPD", "pulm vasc/IPAH",
                    "restrictive/IPF", "others")[d$LUNGDIS]
  }
  d$fev <- x$fev1_0 / 1000
  d$fvc <- x$fvc_0 / 1000
  d
}

groups <- list("Ideal CTOT-20" = prepare_group(ctot_ideal, ctot_baseline, "ctot"),
               "Ideal LTOG" = prepare_group(ltog_ideal, ltog_baseline, "ltog"),
               "Practical baseline CTOT-20" = prepare_group(ctot_pract1, ctot_baseline, "ctot"),
               "Practical baseline LTOG" = prepare_group(ltog_pract1, ltog_baseline, "ltog"))

mean_sd <- function(x, digits = 1) sprintf("%.*f (%.*f)", digits, mean(x, na.rm = TRUE), digits, sd(x, na.rm = TRUE))
n_pct <- function(x) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))

summarize_group <- function(d) {
  c("Age at transplant (years)" = mean_sd(d$AGETRP),
    "Female, n (%)" = n_pct(d$SEX == "F"),
    "Native lung disease, n (%)" = "",
    "  Cystic fibrosis" = n_pct(d$LUNGDIS2 == "cystic fibrosis"),
    "  Obstructive/COPD" = n_pct(d$LUNGDIS2 == "obstructive/COPD"),
    "  Pulmonary vascular/IPAH" = n_pct(d$LUNGDIS2 == "pulm vasc/IPAH"),
    "  Restrictive/IPF" = n_pct(d$LUNGDIS2 == "restrictive/IPF"),
    "  Other" = n_pct(d$LUNGDIS2 == "others"),
    "Baseline BMI (kg/m^2)" = mean_sd(d$BMIB),
    "Baseline FEV1 (L)" = mean_sd(d$fev, digits = 2),
    "Baseline FVC (L)" = mean_sd(d$fvc, digits = 2),
    "Baseline FEV1/FVC (%)" = mean_sd(100 * d$fev / d$fvc))
}

values <- sapply(groups, summarize_group)
colnames(values) <- sprintf("%s (N=%d)", names(groups), vapply(groups, nrow, integer(1)))
table1 <- data.frame(Variable = rownames(values), values, row.names = NULL, check.names = FALSE)
cat("Table 1. Baseline characteristics, mean (SD) or n (%)\n")
print(table1, row.names = FALSE, right = FALSE)

# Overleaf output (requires booktabs and graphicx)
indent <- which(startsWith(table1$Variable, "  "))
table1$Variable <- trimws(table1$Variable)
headers <- sprintf("%s (N=%d)", rep(c("CTOT-20", "LTOG"), 2), vapply(groups, nrow, integer(1)))

latex <- kable(table1, format = "latex", booktabs = TRUE, row.names = FALSE,
               col.names = c("Variable", headers), align = "lcccc",
               caption = "Baseline characteristics of CTOT-20 and LTOG patients by baseline definition",
               label = "clad-baseline") |>
  add_header_above(c(" " = 1, "Ideal baseline" = 2, "Practical baseline" = 2)) |>
  add_indent(indent) |>
  footnote(general = "Values are mean (SD) or n (%).",
           general_title = "", footnote_as_chunk = TRUE) |>
  kable_styling(latex_options = "scale_down", position = "center")

latex


# EC Summary Statistics ####
read_summary <- function(file, label) {
  r  <- readRDS(file)
  dt <- r$dt_ec
  mu <- r$mu_ec; sdv <- r$sd_ec
  n1 <- sum(dt$ec_id == 1)
  n2 <- sum(dt$ec_id == 2)
  s1 <- dt %>% filter(ec_id == 1) %>% summarise(m = mean(y, na.rm = TRUE), s = sd(y, na.rm = TRUE))
  s2 <- dt %>% filter(ec_id == 2) %>% summarise(m = mean(y, na.rm = TRUE), s = sd(y, na.rm = TRUE))
  mu_ec_mean <- mean(as.numeric(mu), na.rm = TRUE)
  sd_ec_mean <- mean(as.numeric(sdv), na.rm = TRUE)
  tibble(
    Baseline = label,
    n1 = n1,
    `id=1 mean (sd)` = sprintf("%.3f (%.3f)", s1$m, s1$s),
    n2 = n2,
    `id=2 mean (sd)` = sprintf("%.3f (%.3f)", s2$m, s2$s),
    n  = n1 + n2,
    `mu_ec (sd_ec)`  = sprintf("%.3f (%.3f)", mu_ec_mean, sd_ec_mean)
  )
}

dir_base <- "ec_results"
tbl <- bind_rows(
  read_summary(file.path(dir_base, "ec_results_ideal.rds"),  "Ideal"),
  read_summary(file.path(dir_base, "ec_results_pract1.rds"), "Pract1"),
  read_summary(file.path(dir_base, "ec_results_pract2.rds"), "Pract2")
)

# --- Generate LaTeX table ---
tbl %>%
  kable(format = "latex", booktabs = TRUE)