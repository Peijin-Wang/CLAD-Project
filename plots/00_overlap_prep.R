# CLAD Project Aim 2
# visualization: overlap preparations
#
# 2026-4-3

rm(list = ls())
library(dplyr)
library(tidyr)
library(tibble)
library(forcats)
library(ggplot2)
library(RColorBrewer)
library(ggsci)
library(latex2exp)
library(overlapping)

setwd("/Users/wangpeijin/Desktop/RA/CLAD/simulation/20260403")

# Ideal Baseline ####
# (1) build overlap data frame ####
# for parameter illustration plots
cut_breaks <- c(-Inf, 0.75, 0.8, Inf)
cut_labels <- c("Severe: < 0.75", "Moderate: 0.75–0.8", "Mild: ≥ 0.8")

# empirical EC data
ec_results <- readRDS(paste0("ec_results/ec_results_ideal.rds"))
dt_ec <- ec_results$dt_ec
mu_ec <- ec_results$mu_ec
sd_ec <- ec_results$sd_ec

d_mu_values <- c(0, c(0.05, 0.1, 0.15, 0.2), -c(0.05, 0.1, 0.15, 0.2))
d_sd_values <- c(0.8, 1, 1.2)
ec_y <- dt_ec$y

# overlap via 'overlapping' using empirical EC sample and simulated CC
ovl_overlapping <- function(ec_y, m_cc, s_cc, n = 20000) {
  x_cc <- rnorm(n, mean = m_cc, sd = s_cc)
  overlap(x = list(EC = ec_y, CC = x_cc), nbins = 1024, plot = FALSE)$OV
}

# compute overlap and categorize (cutoffs 0.75, 0.8)
set.seed(1)
ovl_df <- tidyr::crossing(d_mu_values, d_sd_values) %>%
  rename(d_mu = d_mu_values, d_sd = d_sd_values) %>%
  mutate(mu_cc = mean(ec_y) + d_mu, sd_cc = sd(ec_y) * d_sd) %>%
  rowwise() %>%
  mutate(ovl = ovl_overlapping(ec_y, mu_cc, sd_cc)) %>%
  ungroup() %>%
  mutate(cat = cut(ovl, breaks = cut_breaks, labels = cut_labels, right = FALSE))

saveRDS(ovl_df, file = "plots/overlap_rds/ovl_df.rds")

# (2) build background rectangles from ovl_df ####
# for simulation plots

# helper: compute per-cell x-bounds even if d_mu spacing is uneven
make_bg_rects <- function(ovl_df) {
  dm <- sort(unique(ovl_df$d_mu))
  if (length(dm) == 1L) {
    # single column: give it a small width
    dx <- 1
    bounds <- tibble(d_mu = dm, xmin = dm - dx/2, xmax = dm + dx/2)
  } else {
    # half-intervals to left/right (robust to nonuniform spacing)
    diffs <- diff(dm)
    left_half  <- c(diffs[1], diffs) / 2
    right_half <- c(diffs, tail(diffs, 1)) / 2
    bounds <- tibble(d_mu = dm,
                     xmin = dm - left_half,
                     xmax = dm + right_half)
  }
  ovl_df %>%
    select(d_mu, d_sd, cat) %>%
    distinct() %>%
    left_join(bounds, by = "d_mu")
}

bg_rects <- make_bg_rects(ovl_df)
# 1) Ensure we have clean categories (no NA)
bg_rects <- bg_rects %>%
  mutate(cat = fct_explicit_na(cat, na_level = "Unknown"))


# 2) Repeat bg_rects for each B level in your summary
B_levels <- c(1,2,3)
bg_rects <- tidyr::crossing(bg_rects, tibble(B = B_levels))
bg_rects$B <- factor(bg_rects$B, labels = c("1:1", "2:1", "3:1"))
bg_rects$d_sd <- factor(bg_rects$d_sd)
saveRDS(bg_rects, file = "plots/overlap_rds/bg_rects.rds")



# Practical 1 Baseline ####
# (1) build overlap data frame ####
# for parameter illustration plots
cut_breaks <- c(-Inf, 0.75, 0.8, Inf)
cut_labels <- c("Severe: < 0.75", "Moderate: 0.75–0.8", "Mild: ≥ 0.8")

# empirical EC data
ec_results <- readRDS(paste0("ec_results/ec_results_pract1.rds"))
dt_ec <- ec_results$dt_ec
mu_ec <- ec_results$mu_ec
sd_ec <- ec_results$sd_ec

d_mu_values <- c(0, c(0.05, 0.1, 0.15, 0.2), -c(0.05, 0.1, 0.15, 0.2))
d_sd_values <- 1
ec_y <- dt_ec$y

# overlap via 'overlapping' using empirical EC sample and simulated CC
ovl_overlapping <- function(ec_y, m_cc, s_cc, n = 20000) {
  x_cc <- rnorm(n, mean = m_cc, sd = s_cc)
  overlap(x = list(EC = ec_y, CC = x_cc), nbins = 1024, plot = FALSE)$OV
}

# compute overlap and categorize (cutoffs 0.75, 0.8)
set.seed(1)
ovl_df <- tidyr::crossing(d_mu_values, d_sd_values) %>%
  rename(d_mu = d_mu_values, d_sd = d_sd_values) %>%
  mutate(mu_cc = mean(ec_y) + d_mu, sd_cc = sd(ec_y) * d_sd) %>%
  rowwise() %>%
  mutate(ovl = ovl_overlapping(ec_y, mu_cc, sd_cc)) %>%
  ungroup() %>%
  mutate(cat = cut(ovl, breaks = cut_breaks, labels = cut_labels, right = FALSE))

saveRDS(ovl_df, file = "plots/overlap_rds/ovl_df_pract1.rds")

# (2) build background rectangles from ovl_df ####
# for simulation plots

# helper: compute per-cell x-bounds even if d_mu spacing is uneven
make_bg_rects <- function(ovl_df) {
  dm <- sort(unique(ovl_df$d_mu))
  if (length(dm) == 1L) {
    # single column: give it a small width
    dx <- 1
    bounds <- tibble(d_mu = dm, xmin = dm - dx/2, xmax = dm + dx/2)
  } else {
    # half-intervals to left/right (robust to nonuniform spacing)
    diffs <- diff(dm)
    left_half  <- c(diffs[1], diffs) / 2
    right_half <- c(diffs, tail(diffs, 1)) / 2
    bounds <- tibble(d_mu = dm,
                     xmin = dm - left_half,
                     xmax = dm + right_half)
  }
  ovl_df %>%
    select(d_mu, d_sd, cat) %>%
    distinct() %>%
    left_join(bounds, by = "d_mu")
}

bg_rects <- make_bg_rects(ovl_df)
# 1) Ensure we have clean categories (no NA)
bg_rects <- bg_rects %>%
  mutate(cat = fct_explicit_na(cat, na_level = "Unknown"))


# 2) Repeat bg_rects for each B level in your summary
B_levels <- c(1,2,3)
bg_rects <- tidyr::crossing(bg_rects, tibble(B = B_levels))
bg_rects$B <- factor(bg_rects$B, labels = c("1:1", "2:1", "3:1"))
bg_rects$d_sd <- factor(bg_rects$d_sd)
saveRDS(bg_rects, file = "plots/overlap_rds/bg_rects_pract1.rds")
