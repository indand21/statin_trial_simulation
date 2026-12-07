# Combine the per-process files written by analysis_r1_component_sensitivity.R
# when it is split with QSP_R1_CHUNK, and write the two result tables.
#
# Usage: Rscript R/analysis_r1_component_merge.R

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

merge_files <- function(pattern, target) {
  files <- list.files("outputs/r1_logs", pattern = pattern, full.names = TRUE)
  stopifnot("no component-sensitivity chunk files found" = length(files) > 0)
  out <- bind_rows(lapply(files, read_csv, show_col_types = FALSE))
  write_csv(out, target)
  out
}

rk <- merge_files("^component_ranking_.*\\.csv$", "outputs/r1_component_ranking.csv")
se <- merge_files("^component_selected_.*\\.csv$", "outputs/r1_component_selected.csv")
cat(sprintf(
  "%d changes, %d ranking rows, %d selected-configuration rows\n",
  length(unique(rk$perturbation)), nrow(rk), nrow(se)
))
