# Compare every CSV under two results folders (e.g. before and after a refactor).
# Usage: Rscript tools/compare_results.R <baseline_dir> <new_dir> [tolerance] [path_map.csv]
# Numbers are compared with a relative tolerance (default 1e-10), so differences
# in the last floating-point digits are not reported.
#
# path_map.csv (optional): use when the two runs save files in different folders.
# It renames baseline paths to where the same file sits in the new run, so the
# pairs can be matched. Two columns, `old` and `new`; each row is a find-and-replace
# on the baseline path (`old` is a regular expression; \1 in `new` reuses the part
# matched in parentheses). An empty `new` leaves matching files out. Example row:
#   old: ^results_(.+)_v2_filter_none/01_load_filter/
#   new: preprocessing/\1/load_filter/
#   turns results_p118_v2_filter_none/01_load_filter/x.csv
#   into  preprocessing/p118/load_filter/x.csv
# To skip a setting, pass "" (e.g. "" for the default tolerance).

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
old_dir <- args[1]; new_dir <- args[2]
tol <- if (length(args) >= 3 && nzchar(args[3])) as.numeric(args[3]) else 1e-10
path_map <- if (length(args) >= 4) read.csv(args[4], stringsAsFactors = FALSE, na.strings = character(0)) else NULL

rel <- function(d) sort(list.files(d, pattern = "\\.csv$", recursive = TRUE))
old_files <- rel(old_dir); new_files <- rel(new_dir)

# baseline path -> path to look for in the new folder (NA = not compared)
to_new <- setNames(old_files, old_files)
if (!is.null(path_map)) {
  for (i in seq_len(nrow(path_map))) {
    hit <- !is.na(to_new) & grepl(path_map$old[i], names(to_new))
    to_new[hit] <- if (nzchar(path_map$new[i])) sub(path_map$old[i], path_map$new[i], names(to_new)[hit]) else NA
  }
  cat("Path map:", sum(to_new != names(to_new), na.rm = TRUE), "baseline files mapped,",
      sum(is.na(to_new)), "dropped\n")
  to_new <- to_new[!is.na(to_new)]
}

status <- character(0)
for (f in names(to_new)) {
  g <- to_new[[f]]
  if (!g %in% new_files) { status[f] <- "only in baseline"; next }
  a <- read.csv(file.path(old_dir, f), stringsAsFactors = FALSE, check.names = FALSE)
  b <- read.csv(file.path(new_dir, g), stringsAsFactors = FALSE, check.names = FALSE)
  res <- all.equal(a, b, tolerance = tol, check.attributes = FALSE)
  status[f] <- if (isTRUE(res)) "same" else paste("DIFFERS:", paste(head(res, 3), collapse = "; "))
}
for (g in setdiff(new_files, to_new)) status[g] <- "only in new"

cat(sprintf("%d CSVs | same: %d | differ: %d | only in baseline: %d | only in new: %d\n",
            length(status), sum(status == "same"), sum(startsWith(status, "DIFFERS")),
            sum(status == "only in baseline"), sum(status == "only in new")))
diffs <- status[status != "same"]
if (length(diffs) > 0) {
  cat(paste0("  ", names(diffs), ": ", diffs, "\n"), sep = "")
  quit(status = 1)
}
