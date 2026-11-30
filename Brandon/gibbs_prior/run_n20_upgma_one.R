# Fit four 20-tip A-matrix VI runs to the same simulated data.
# Each run has one chain initialized at the UPGMA tree; RNNI still moves it.
# Run with Rscript from any working directory:
#   Rscript run_n20_upgma_one.R --list
#   Rscript run_n20_upgma_one.R --all
#   Rscript run_n20_upgma_one.R 0p1
# Completed runs are skipped; a partial output folder is never overwritten.

beta_values <- c(`0p01` = 0.01, `0p1` = 0.1, `0p5` = 0.5, `1` = 1)
run_names <- paste0("n20_initbeta_", names(beta_values), "_upgma_one")
args <- commandArgs(trailingOnly = TRUE)

if (identical(args, "--list")) {
  print(data.frame(beta = unname(beta_values), output = run_names), row.names = FALSE)
  quit(save = "no")
}
if (identical(args, "--all")) args <- names(beta_values)
if (!length(args) || anyDuplicated(args) || any(!args %in% names(beta_values))) {
  stop("Supply --all, --list, or one or more beta tags: ",
       paste(names(beta_values), collapse = ", "))
}

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this wrapper with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
log_root <- file.path(script_dir, "logs", "VB_master_A")
data_file <- file.path(log_root, "n20_shared_data.rds")

selected_names <- paste0("n20_initbeta_", args, "_upgma_one")
selected_dirs <- file.path(log_root, selected_names)
complete <- file.exists(file.path(selected_dirs, "result.rds"))
partial <- dir.exists(selected_dirs) & !complete
if (any(partial)) {
  stop("Partial output folder exists; inspect it before rerunning: ",
       paste(selected_dirs[partial], collapse = ", "))
}
if (all(complete)) {
  cat("All selected runs already have result.rds; nothing to do.\n")
  quit(save = "no")
}

source(file.path(script_dir, "VB_master_A.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylodyn)
  library(phyclust)
  library(phangorn)
  library(phylotools)
  library(fmatrix)
})

new_data <- !file.exists(data_file)
if (!new_data) {
  data20 <- readRDS(data_file)
  cat("Using saved shared data: ", data_file, "\n", sep = "")
} else {
  dir.create(log_root, recursive = TRUE, showWarnings = FALSE)
  set.seed(42L)
  simulated <- phylodyn:::generate_true_M_and_data(
    num_tips = 20L, rate = 0.01, seq_len = 1000L
  )
  intervals <- ape::coalescent.intervals(simulated$M_true_tree)$interval.length
  data20 <- list(sequences = simulated$sequences,
                 true_tree = simulated$M_true_tree,
                 coal_times = cumsum(intervals))
}

taxa <- names(data20$sequences)
if (length(taxa) != 20L || anyNA(taxa) || anyDuplicated(taxa) ||
    is.null(data20$true_tree) ||
    !setequal(taxa, data20$true_tree$tip.label) ||
    length(data20$coal_times) != 19L ||
    any(!is.finite(data20$coal_times)) || any(data20$coal_times <= 0) ||
    is.unsorted(data20$coal_times, strictly = TRUE)) {
  stop("The shared 20-tip dataset is incomplete or invalid: ", data_file)
}
if (new_data) {
  saveRDS(data20, data_file)
  cat("Saved shared data: ", data_file, "\n", sep = "")
}

for (k in seq_along(args)) {
  if (complete[k]) {
    cat("Skipping completed run: ", selected_names[k], "\n", sep = "")
    next
  }
  cat("Fitting ", selected_names[k], " with one UPGMA-started chain\n", sep = "")
  fit <- run_VB_master_A(
    num_tips = 20L,
    rate = 0.01,
    step_size = 0.1,
    num_samps = 400L,
    num_unif_samples = 10000L,
    num_grad_desc_steps = 5000L,
    take_every = 20L,
    burnin = 1000L,
    num_chains = 1L,
    beta_init = unname(beta_values[args[k]]),
    init_method = "upgma",
    seed = 42L,
    sequences = data20$sequences,
    coal_times = data20$coal_times,
    true_tree = data20$true_tree,
    experiment_name = selected_names[k],
    make_plots = FALSE
  )
  rm(fit)
  gc(verbose = FALSE)
}
