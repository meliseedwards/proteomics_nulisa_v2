# Compare every CSV under two results folders (e.g. before and after a refactor).
# Usage: Rscript tools/compare_results.R <baseline_dir> <new_dir> [tolerance]
# Numbers are compared with a relative tolerance (default 1e-10), so differences
# in the last floating-point digits are not reported.

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
old_dir <- args[1]; new_dir <- args[2]
tol <- if (length(args) >= 3) as.numeric(args[3]) else 1e-10

rel <- function(d) sort(list.files(d, pattern = "\\.csv$", recursive = TRUE))
old_files <- rel(old_dir); new_files <- rel(new_dir)

status <- character(0)
for (f in union(old_files, new_files)) {
  if (!f %in% new_files) { status[f] <- "only in baseline"; next }
  if (!f %in% old_files) { status[f] <- "only in new";      next }
  a <- read.csv(file.path(old_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  b <- read.csv(file.path(new_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  res <- all.equal(a, b, tolerance = tol, check.attributes = FALSE)
  status[f] <- if (isTRUE(res)) "same" else paste("DIFFERS:", paste(head(res, 3), collapse = "; "))
}

cat(sprintf("%d CSVs | same: %d | differ: %d | only in baseline: %d | only in new: %d\n",
            length(status), sum(status == "same"), sum(startsWith(status, "DIFFERS")),
            sum(status == "only in baseline"), sum(status == "only in new")))
diffs <- status[status != "same"]
if (length(diffs) > 0) {
  cat(paste0("  ", names(diffs), ": ", diffs, "\n"), sep = "")
  quit(status = 1)
}
