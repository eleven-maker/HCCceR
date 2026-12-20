# Run from the repository root using the revised window-1.0 network
# and its matching network_inputs.rds. See README.md for the input files.
source("run_primary.R")

run_case_study <- function(input = "data", output = "results") {
    run_primary(input, output, "import_network")
    run_primary(input, output, "degree")
    invisible(output)
}

if (sys.nframe() == 0L && !interactive()) {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args)) args <- c("data", "results")
    if (length(args) != 2L) stop("Usage: Rscript Case_study.R [<input-directory> <output-directory>]")
    run_case_study(args[1L], args[2L])
}
