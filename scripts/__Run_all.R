# scripts/__Run_all.R
# Runs all scripts in order (00, 01, 02, ...) and stops at the first error.
# Run from the project root (open Analysis_allometry.Rproj first).
# Script 01 queries TNRS online: set run_01 <- FALSE to use the files in data/clean.

run_01 <- TRUE

scripts <- sort(list.files("scripts", pattern = "\\.R$", full.names = TRUE))
scripts <- scripts[!grepl("Run_all", basename(scripts))]
if (!run_01) scripts <- scripts[!grepl("^01_", basename(scripts))]

for (s in scripts) {
  cat("\n=== Running", s, "===\n")
  tryCatch(
    source(s, echo = FALSE),
    error = function(e) stop("FAILED in ", s, ": ", conditionMessage(e))
  )
}
cat("\nAll scripts completed successfully.\n")
