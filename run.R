args <- commandArgs(trailingOnly = TRUE)
if (identical(args, "--help")) {
  cat("Usage: Rscript --vanilla run.R [--output-dir NEW_DIRECTORY]\n")
  quit(status = 0)
}
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
stopifnot(length(file_arg) == 1L)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
if (length(args) == 0L) {
  target <- file.path(script_dir, "results", "reference")
} else if (length(args) == 2L && args[1] == "--output-dir" && nzchar(args[2])) {
  target <- args[2]
} else {
  stop("Use --help or --output-dir NEW_DIRECTORY; --publish is not accepted.")
}
if (file.exists(target)) stop("Output directory already exists; choose a new path.")
dir.create(target, recursive = TRUE)
target <- normalizePath(target)
previous_dir <- getwd()
setwd(target)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
sys.source(file.path(script_dir, "simulation_audit.R"), envir = .GlobalEnv)
sys.source(file.path(script_dir, "validate_finite_time.R"), envir = .GlobalEnv)
sys.source(file.path(script_dir, "validate_survival.R"), envir = .GlobalEnv)
writeLines(capture.output(sessionInfo()), "simulation_audit_output/session_info.txt")
cat("Completed reproduction, finite-time and independent survival validation in:\n", target, "\n")
setwd(previous_dir)
