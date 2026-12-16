# Purpose: A function to perform a simple normalization (re-scaling) of age proportions and abundances so that
#   age proportions sum to 1 and age abundances sum to N for each "group". 
#
# Author: Mike Ackerman
# 
# Created Date: January 31, 2025
#   Last Modified:
# 
# Notes: 
normalizeAges <- function(df) {
  df %>%
    # normalize age proportions to sum to 1
    mutate(
      mean = if_else(
        startsWith(param, "p_age"),
        mean / sum(mean[startsWith(param, "p_age")], na.rm = TRUE),
        mean
      ),
      median = if_else(
        startsWith(param, "p_age"),
        median / sum(median[startsWith(param, "p_age")], na.rm = TRUE),
        median
      )
    ) %>%
    # extract total abundance point estimates
    mutate(
      N_mean = mean[param == "N"],
      N_median = median[param == "N"]
    ) %>%
    # normalize age-specific abundances to total abundance
    mutate(
      mean = if_else(
        startsWith(param, "N_age"),
        mean / sum(mean[startsWith(param, "N_age")], na.rm = TRUE) * N_mean,
        mean
      ),
      median = if_else(
        startsWith(param, "N_age"),
        median / sum(median[startsWith(param, "N_age")], na.rm = TRUE) * N_median,
        median
      )
    ) %>%
    # remove intermediate variables
    select(-N_mean, -N_median)
} # End normalizeAges()
