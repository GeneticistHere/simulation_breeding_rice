# =============================================================================
# 00_install_packages.R
# Install the R packages required to run the rice speed-breeding + GS simulation.
# Run this once before full_simulation.R.
# =============================================================================

required <- c(
  "AlphaSimR",   # core breeding-program simulation engine
  "foreach",     # parallel loop over replicates
  "doParallel",  # parallel backend for foreach
  "parallel"     # base cluster utilities (usually bundled with R)
)

installed <- rownames(installed.packages())
to_install <- setdiff(required, installed)

if (length(to_install) > 0) {
  message("Installing: ", paste(to_install, collapse = ", "))
  install.packages(to_install, repos = "https://cloud.r-project.org")
} else {
  message("All required packages are already installed.")
}

# Optional: packages used for post-processing / figures (not in the original
# simulation script, but useful to reproduce Figures 2-5 from the output table).
optional <- c("ggplot2", "dplyr", "tidyr", "patchwork")
to_install_opt <- setdiff(optional, rownames(installed.packages()))
if (length(to_install_opt) > 0) {
  message("Installing optional plotting packages: ",
          paste(to_install_opt, collapse = ", "))
  install.packages(to_install_opt, repos = "https://cloud.r-project.org")
}

# Verify
invisible(lapply(required, function(p) {
  ok <- requireNamespace(p, quietly = TRUE)
  message(sprintf("%-12s %s", p, if (ok) "OK" else "MISSING"))
}))
