# Summarize the four completed 20-tip VI fits and create shared BEAST XMLs.
# Run from any directory: Rscript "Brandon/gibbs_prior/A matrix analysis/prepare_n20_beast_xml.R"
# The expensive VI export is handled separately by export_final_A_samples.R.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
analysis_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
gibbs_dir <- dirname(analysis_dir)
log_root <- file.path(gibbs_dir, "logs", "VB_master_A")
ids <- paste0("n20_initbeta_", c("0p01", "0p1", "0p5", "1"), "_upgma_one")
result_paths <- file.path(log_root, ids, "result.rds")
if (any(!file.exists(result_paths))) {
  stop("Missing completed fit: ", paste(result_paths[!file.exists(result_paths)], collapse = ", "))
}

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(xml2)
})
fits <- lapply(result_paths, readRDS)
reference <- fits[[1L]]
for (k in seq_along(fits)) {
  fit <- fits[[k]]
  if (fit$config$num_tips != 20L || fit$config$num_chains != 1L ||
      fit$config$init_method != "upgma" ||
      !identical(fit$sequences, reference$sequences) ||
      !identical(fit$coal_times, reference$coal_times) ||
      !identical(fit$A0, reference$A0) ||
      !identical(fit$initial_tree, reference$initial_tree) ||
      !identical(fit$config$rate, reference$config$rate) ||
      !identical(fit$true_tree, reference$true_tree)) {
    stop("The 20-tip fits do not share one BEAST target and starting tree: ", ids[k])
  }
}

score_tree <- function(tree, fit) {
  as.numeric(phangorn::pml(
    tree, fit$sequences, bf = rep(0.25, 4L),
    Q = c(1, 2, 1, 1, 2, 1), rate = fit$config$rate
  )$logLik)
}
summary_rows <- lapply(seq_along(fits), function(k) {
  fit <- fits[[k]]
  d <- fit$diagnostics
  export_path <- file.path(analysis_dir, "outputs", ids[k], "export_summary.rds")
  if (!file.exists(export_path)) stop("Missing VI tree export: ", export_path)
  export <- readRDS(export_path)
  if (!identical(normalizePath(export$source_result, mustWork = TRUE),
                 normalizePath(result_paths[k], mustWork = TRUE))) {
    stop("The VI tree export belongs to a different fit: ", ids[k])
  }
  data.frame(
    experiment_id = ids[k], beta_init = fit$config$beta_init,
    iterations = fit$config$num_grad_desc_steps,
    elapsed_seconds = fit$config$elapsed_seconds,
    elapsed_hours = fit$config$elapsed_seconds / 3600,
    exported_tree_draws = export$n_samples,
    distinct_exported_A_matrices = export$unique_A_matrices,
    export_acceptance = unname(export$acceptance_rate[1L]),
    initial_tree_log_likelihood = score_tree(fit$initial_tree, fit),
    vi_mode_log_likelihood = score_tree(fit$estimated_tree, fit),
    final_mean_log_likelihood = tail(fit$history$mean_log_likelihood, 1L),
    final_acceptance = d$acceptance,
    final_min_likelihood_ess = d$min_likelihood_ess,
    final_reference_ess = d$reference_ess,
    final_expected_differing_A_entries = 2 * d$A_variance,
    estimated_elbo_diagnostic = d$elbo_mc
  )
})
summary <- do.call(rbind, summary_rows)
summary_dir <- file.path(analysis_dir, "plots", "n20_fit_summary")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
summary_path <- file.path(summary_dir, "fit_summary.csv")
utils::write.csv(summary, summary_path, row.names = FALSE)
cat("Wrote fit summary: ", summary_path, "\n", sep = "")

trace_path <- file.path(summary_dir, "fit_traces.png")
colors <- c("#5C4B8A", "#D16343", "#1585A6", "#2D7558")
trace_specs <- list(
  list(column = "mean_log_likelihood", title = "Mean sequence log likelihood",
       ylab = "Log likelihood", log_y = FALSE),
  list(column = "acceptance", title = "RNNI acceptance",
       ylab = "Fraction accepted", log_y = FALSE),
  list(column = "min_likelihood_ess", title = "Minimum likelihood ESS",
       ylab = "ESS of 400 draws", log_y = FALSE),
  list(column = "reference_ess", title = "Uniform-reference ESS",
       ylab = "ESS of 10,000 draws", log_y = TRUE)
)
grDevices::png(trace_path, width = 1800L, height = 1200L, res = 160L)
old_par <- graphics::par(mfrow = c(2L, 2L), mar = c(4.5, 5, 3, 1))
for (spec in trace_specs) {
  values <- unlist(lapply(fits, function(fit) fit$history[[spec$column]]),
                   use.names = FALSE)
  values <- values[is.finite(values) & (!spec$log_y | values > 0)]
  if (spec$column == "mean_log_likelihood") {
    values <- c(values, summary$initial_tree_log_likelihood[1L])
  }
  graphics::plot(NA, xlim = c(1L, 5000L), ylim = range(values),
                 xlab = "VI iteration", ylab = spec$ylab, main = spec$title,
                 log = if (spec$log_y) "y" else "")
  for (k in seq_along(fits)) {
    graphics::lines(fits[[k]]$history$iteration,
                    fits[[k]]$history[[spec$column]], col = colors[k], lwd = 1.2)
  }
  if (spec$column == "mean_log_likelihood") {
    graphics::abline(h = summary$initial_tree_log_likelihood[1L],
                     col = "#333333", lty = 2L, lwd = 1.5)
    graphics::text(5000L, summary$initial_tree_log_likelihood[1L],
                   labels = "UPGMA start", pos = 2L, cex = 0.75)
    graphics::legend("bottomright", legend = paste0("initial beta = ",
                     vapply(fits, function(fit) fit$config$beta_init, numeric(1L))),
                     col = colors, lty = 1L, lwd = 2L, bty = "n", cex = 0.8)
  }
}
graphics::par(old_par)
invisible(grDevices::dev.off())
cat("Wrote fit traces: ", trace_path, "\n", sep = "")

# Beta only changes the VI initialization. One BEAST model and data set serves
# all four comparisons; distinct XMLs allow a 10x or 100x run without collisions.
reference_dir <- file.path(analysis_dir, "beast_references", "n20_shared")
dir.create(reference_dir, recursive = TRUE, showWarnings = FALSE)
fasta_path <- file.path(analysis_dir, "outputs", ids[1L], "sequences.fasta")
if (!file.exists(fasta_path)) {
  stop("Export the first 20-tip fit before creating the BEAST XML: ", fasta_path)
}
fasta <- ape::read.FASTA(fasta_path)
labels <- names(fasta)
if (length(labels) != 20L || !setequal(labels, names(reference$sequences))) {
  stop("The 20-tip FASTA and saved fit have different taxon labels.")
}
saved <- ape::as.DNAbin(reference$sequences)
if (!identical(unname(as.matrix(fasta[sort(labels)])),
               unname(saved[sort(labels), , drop = FALSE]))) {
  stop("The exported FASTA does not match the saved fit's sequences.")
}
fasta_copy <- file.path(reference_dir, "sequences.fasta")
same_file <- function(first, second) {
  first_size <- file.info(first)$size
  second_size <- file.info(second)$size
  identical(first_size, second_size) &&
    identical(readBin(first, "raw", first_size),
              readBin(second, "raw", second_size))
}
if (file.exists(fasta_copy) && !same_file(fasta_copy, fasta_path)) {
  stop("A different shared FASTA already exists: ", fasta_copy)
}
if (!file.exists(fasta_copy)) invisible(file.copy(fasta_path, fasta_copy))
true_tree_path <- file.path(reference_dir, "true_tree.newick")
if (!file.exists(true_tree_path)) ape::write.tree(reference$true_tree, file = true_tree_path)

template <- file.path(analysis_dir, "outputs", "n10_initbeta_0p5_original_two",
                      "beast_matched_A.xml")
if (!file.exists(template)) stop("Missing matched BEAST XML template: ", template)
newick <- ape::write.tree(reference$initial_tree, digits = 15L)
characters <- as.character(fasta)
options <- list(`10x` = list(chain_length = 100000000, log_every = 10000),
                `100x` = list(chain_length = 1000000000, log_every = 100000))
for (option_name in names(options)) {
  option <- options[[option_name]]
  doc <- xml2::read_xml(template)
  xml2::xml_remove(xml2::xml_find_all(doc, ".//comment()"))
  data_node <- xml2::xml_find_first(doc, ".//data[@id='sequences']")
  xml2::xml_remove(xml2::xml_find_all(data_node, "./sequence"))
  for (taxon in labels) {
    xml2::xml_add_child(data_node, "sequence", id = paste0("seq_", taxon),
                        spec = "Sequence", taxon = taxon, totalcount = "4",
                        value = toupper(paste0(characters[[taxon]], collapse = "")))
  }
  tree_node <- xml2::xml_find_first(doc, ".//tree[@id='tree']")
  xml2::xml_set_attr(tree_node, "newick", newick)
  xml2::xml_set_text(xml2::xml_find_first(doc, ".//parameter[@id='clockRate']"),
                     as.character(reference$config$rate))
  xml2::xml_set_attr(xml2::xml_find_first(doc, ".//run[@id='mcmc']"),
                     "chainLength", format(option$chain_length, scientific = FALSE))
  xml2::xml_set_attr(xml2::xml_find_first(doc, ".//state[@id='state']"),
                     "storeEvery", format(option$log_every * 5, scientific = FALSE))
  for (logger in xml2::xml_find_all(doc, ".//logger")) {
    xml2::xml_set_attr(logger, "logEvery", format(option$log_every, scientific = FALSE))
  }
  xml_path <- file.path(reference_dir, paste0("beast_n20_", option_name, ".xml"))
  if (file.exists(xml_path)) {
    expected <- tempfile(fileext = ".xml")
    xml2::write_xml(doc, expected)
    matches <- same_file(xml_path, expected)
    unlink(expected)
    if (!matches) stop("Existing BEAST XML differs; inspect before replacing: ", xml_path)
    cat("Verified existing BEAST XML: ", xml_path, "\n", sep = "")
  } else {
    xml2::write_xml(doc, xml_path)
    cat("Wrote BEAST XML: ", xml_path, "\n", sep = "")
  }
}

cat("Total saved VI fitting time: ",
    round(sum(summary$elapsed_seconds) / 3600, 3), " hours\n", sep = "")
