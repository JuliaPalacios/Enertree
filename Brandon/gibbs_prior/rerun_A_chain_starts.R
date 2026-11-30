# Refit existing A-matrix experiments using their saved sequences and times.
# Run from any working directory with Rscript:
#   Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" --list
#   Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" n10_initbeta_1
#   Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" --all
#   Rscript "Brandon/gibbs_prior/rerun_A_chain_starts.R" --mode=original_two n10_initbeta_1
#
# upgma_one: one chain initialized at the saved UPGMA A matrix.
# original_two: repeat the original behavior (UPGMA plus a uniform draw).
# Existing fits have the _original_two suffix; repeats get _original_two_repeat.
# Each run writes a new folder. Existing fits are never overwritten.

args <- commandArgs(trailingOnly = TRUE)
mode_arg <- grep("^--mode=", args, value = TRUE)
if (length(mode_arg) > 1L) stop("Give --mode only once.")
mode <- if (length(mode_arg)) sub("^--mode=", "", mode_arg) else "upgma_one"
if (!mode %in% c("upgma_one", "original_two")) {
  stop("Mode must be upgma_one or original_two.")
}
args <- args[!startsWith(args, "--mode=")]

# Ordered by priority for checking the chain-initialization hypothesis.
experiment_ids <- c(
  "n10_initbeta_1",
  "n10_initbeta_0p01",
  "n10_initbeta_0p5",
  "n6_initbeta_1",
  "n6_initbeta_0p5",
  "n6_initbeta_0p01",
  "n6_initbeta_0p1"
)

if (identical(args, "--list")) {
  print(data.frame(priority = seq_along(experiment_ids),
                   source = paste0(experiment_ids, "_original_two"),
                   output = paste0(experiment_ids,
                                   if (mode == "upgma_one") "_upgma_one" else "_original_two_repeat"),
                   row.names = NULL), row.names = FALSE)
  quit(save = "no")
}
if (identical(args, "--all")) args <- experiment_ids
if (!length(args) || anyDuplicated(args) || any(!args %in% experiment_ids)) {
  stop("Supply one or more listed experiment IDs, --all, or --list.")
}

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this wrapper with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
log_root <- file.path(script_dir, "logs", "VB_master_A")
source(file.path(script_dir, "VB_master_A.R"))
suppressPackageStartupMessages({
  library(ape)
  library(phylodyn)
  library(phangorn)
})

# Check every selected input and output before starting an expensive refit.
source_files <- file.path(log_root, paste0(args, "_original_two"), "result.rds")
output_names <- paste0(args,
                       if (mode == "upgma_one") "_upgma_one" else "_original_two_repeat")
output_dirs <- file.path(log_root, output_names)
if (any(!file.exists(source_files))) {
  stop("Missing source result: ", paste(source_files[!file.exists(source_files)], collapse = ", "))
}
if (any(file.exists(output_dirs))) {
  stop("Output folder already exists: ", paste(output_dirs[file.exists(output_dirs)], collapse = ", "))
}

for (k in seq_along(args)) {
  previous <- readRDS(source_files[k])
  config <- previous$config
  if (!identical(config$init_method, "upgma") || is.null(previous$A0) ||
      is.null(previous$sequences) || is.null(previous$coal_times)) {
    stop("Source fit lacks a saved UPGMA start or data: ", args[k])
  }

  one_chain <- identical(mode, "upgma_one")
  num_chains <- if (one_chain) 1L else config$num_chains
  if (!one_chain && num_chains != 2L) stop("Expected two chains in source: ", args[k])

  # Keep the original total of 400 MCMC draws per gradient iteration.
  # With one chain, it produces all 400; with two, each produces 200.
  num_samps <- as.integer(config$num_samps_per_chain * config$num_chains / num_chains)
  if (num_samps * num_chains != config$num_samps_per_chain * config$num_chains) {
    stop("Cannot preserve the original draw count for ", args[k])
  }

  # Fail before fitting if the current packages rebuild a different start.
  rebuilt_tree <- phangorn::upgma(phangorn::dist.hamming(previous$sequences))
  rebuilt_tree <- phylodyn:::update_time(rebuilt_tree, previous$coal_times)
  rebuilt_A0 <- vb_A_from_tree(rebuilt_tree, names(previous$sequences))
  if (!identical(rebuilt_A0, previous$A0)) {
    stop("Rebuilt UPGMA A matrix differs from the saved one for ", args[k])
  }

  cat("Refitting ", args[k], " -> ", output_names[k], " (", mode, ")\n", sep = "")
  fit <- run_VB_master_A(
    num_tips = config$num_tips,
    rate = config$rate,
    step_size = config$step_size,
    num_samps = num_samps,
    num_unif_samples = config$num_unif_samples,
    num_grad_desc_steps = config$num_grad_desc_steps,
    take_every = config$take_every,
    burnin = config$burnin,
    num_chains = num_chains,
    beta_init = config$beta_init,
    init_method = "upgma",
    seed = config$seed,
    sequences = previous$sequences,
    coal_times = previous$coal_times,
    true_tree = previous$true_tree,
    experiment_name = output_names[k],
    make_plots = FALSE
  )
  rm(fit, previous, rebuilt_tree, rebuilt_A0)
  gc(verbose = FALSE)
}
