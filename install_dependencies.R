# Install CRAN dependencies for statin_trial_simulation.
# Usage: Rscript install_dependencies.R

pkgs <- c("deSolve", "dplyr", "ggplot2", "lhs", "patchwork", "readr", "tidyr")
new <- pkgs[!(pkgs %in% rownames(installed.packages()))]

if (length(new) == 0L) {
  message("All dependencies already installed: ", paste(pkgs, collapse = ", "))
} else {
  message("Installing: ", paste(new, collapse = ", "))
  install.packages(new, repos = "https://cloud.r-project.org")
}

# Report versions for the record.
for (p in pkgs) {
  message(sprintf("  %-10s %s", p, as.character(packageVersion(p))))
}
