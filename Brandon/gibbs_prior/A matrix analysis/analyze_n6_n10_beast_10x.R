# Compare the completed shared 10x BEAST chains with every exported n=6 or
# n=10 VI sample. Run from any directory with Rscript.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
analysis_dir <- dirname(normalizePath(script_file, mustWork = TRUE))

helpers <- new.env(parent = globalenv())
source(file.path(analysis_dir, "compare_tree_samples.R"), local = helpers)
source(file.path(analysis_dir, "plot_beast_four_panel.R"), local = helpers)
export_helpers <- new.env(parent = globalenv())
source(file.path(analysis_dir, "export_final_A_samples.R"), local = export_helpers)

rows <- list()
chain_rows <- list()
for (n in c(6L, 10L)) {
  beast_dir <- file.path(analysis_dir, "beast_references", paste0("n", n, "_shared"))
  beast_path <- file.path(beast_dir, paste0("beast_n", n, "_10x-tree.trees"))
  beast_log <- file.path(beast_dir, paste0("beast_n", n, "_10x.log"))
  true_path <- file.path(beast_dir, "true_tree.newick")
  beast_fasta <- file.path(beast_dir, "sequences.fasta")
  if (!all(file.exists(c(beast_path, beast_log, true_path, beast_fasta)))) {
    stop("Incomplete 10x BEAST reference for n=", n)
  }
  trace <- utils::read.table(beast_log, header = TRUE, comment.char = "#",
                             check.names = FALSE)
  if (!identical(as.numeric(trace$Sample), seq(0, 100000000, by = 10000))) {
    stop("BEAST trace has missing or unexpected states for n=", n)
  }
  tree_lines <- readLines(beast_path, warn = FALSE)
  if (sum(grepl("^[[:space:]]*tree STATE_", tree_lines)) != nrow(trace)) {
    stop("BEAST tree and trace counts differ for n=", n)
  }
  beast_trees <- ape::read.nexus(beast_path)
  labels <- sort(beast_trees[[1L]]$tip.label)
  keys <- vapply(beast_trees, function(tree) {
    A <- phylodyn:::gen_Amat(tree)
    paste(as.vector(A[, match(labels, tree$tip.label), drop = FALSE]),
          collapse = "")
  }, character(1L))
  half <- length(keys) %/% 2L
  first <- prop.table(table(keys[seq_len(half)]))
  second <- prop.table(table(keys[(half + 1L):length(keys)]))
  all_keys <- union(names(first), names(second))
  first_p <- as.numeric(first[all_keys]); first_p[is.na(first_p)] <- 0
  second_p <- as.numeric(second[all_keys]); second_p[is.na(second_p)] <- 0
  chain_rows[[length(chain_rows) + 1L]] <- data.frame(
    n_tips = n, n_logged_trees = length(keys),
    distinct_ranked_histories = length(unique(keys)),
    mode_frequency = max(table(keys)) / length(keys),
    first_vs_second_half_total_variation = sum(abs(first_p - second_p)) / 2,
    sequence_log_likelihood_ess = as.numeric(coda::effectiveSize(
      trace[["treeLikelihood.sequences"]])),
    additional_burnin_trees = 0L)
  rm(beast_trees, tree_lines, keys)
  fit_dirs <- list.dirs(file.path(dirname(analysis_dir), "logs", "VB_master_A"),
                        full.names = TRUE, recursive = FALSE)
  fit_dirs <- fit_dirs[grepl(paste0("^n", n, "_initbeta_"), basename(fit_dirs)) &
                         file.exists(file.path(fit_dirs, "result.rds"))]
  for (fit_dir in sort(fit_dirs)) {
    id <- basename(fit_dir)
    exported <- file.path(analysis_dir, "outputs", id, "sampled_trees.newick")
    if (!file.exists(exported)) {
      cat("Exporting 10,000 final-weight VI trees for ", id, "\n", sep = "")
      export_helpers$export_final_A_samples(id)
    }
  }
  export_dirs <- list.dirs(file.path(analysis_dir, "outputs"),
                           full.names = TRUE, recursive = FALSE)
  export_dirs <- export_dirs[
    grepl(paste0("^n", n, "_initbeta_"), basename(export_dirs)) &
      file.exists(file.path(export_dirs, "sampled_trees.newick")) &
      file.exists(file.path(export_dirs, "sample_manifest.csv"))]
  for (output_dir in sort(export_dirs)) {
    id <- basename(output_dir)
    if (!helpers$same_alignment(file.path(output_dir, "sequences.fasta"),
                                beast_fasta)) {
      stop("BEAST and VI alignments differ for ", id)
    }
    plot_dir <- file.path(analysis_dir, "plots", id, "beast_10x")
    output_names <- c(
      "tree_summary.csv", "ess_summary.csv", "clade_ess.csv",
      "rooted_rf_vs_beast_rf_distance_histogram.png",
      "rooted_rf_vs_beast_cherry_histogram.png", "ess_per_draw.png",
      "beast_four_panel.png", "beast_four_panel_summary.csv",
      "beast_clade_support.csv", "beast_top_ranked_genealogies.csv",
      "top_genealogy_diagnostics.csv", "top_genealogy_distances.csv",
      "top_genealogy_distances.png", "top_genealogy_table.png")
    outputs <- file.path(plot_dir, output_names)
    inputs <- c(beast_path, true_path,
                file.path(output_dir, c("sampled_trees.newick", "sequences.fasta",
                                        "sample_manifest.csv")))
    fresh <- all(file.exists(outputs)) &&
      min(file.info(outputs)$mtime) >= max(file.info(inputs)$mtime)
    if (!fresh) {
      cat("\nComparing ", id, " with the n=", n, " 10x BEAST chain\n", sep = "")
      helpers$compare_tree_samples(id, beast_path = beast_path,
                                   true_path = true_path, plots_dir = plot_dir)
      helpers$plot_beast_four_panel(id, beast_path = beast_path,
                                    plots_dir = plot_dir)
    } else {
      cat("Using current 10x comparison for ", id, "\n", sep = "")
    }
    panel <- utils::read.csv(file.path(plot_dir, "beast_four_panel_summary.csv"))
    ess <- utils::read.csv(file.path(plot_dir, "ess_summary.csv"))
    beast_ess <- ess[ess$sample == "BEAST", , drop = FALSE]
    rows[[length(rows) + 1L]] <- data.frame(
      experiment_id = id,
      n_tips = n,
      beta_init = readRDS(file.path(dirname(analysis_dir), "logs", "VB_master_A",
                                    id, "result.rds"))$config$beta_init,
      chain_start = if (grepl("_upgma_one$", id)) "UPGMA only" else "Original two",
      n_beast = panel$n_beast,
      n_a_vi = panel$n_a_vi,
      beast_distinct_histories = panel$beast_distinct_histories,
      a_vi_distinct_histories = panel$a_vi_distinct_histories,
      shared_observed_histories = panel$shared_observed_histories,
      beast_mode_rooted_rf_to_true = panel$beast_mode_rooted_rf_to_true,
      a_vi_mode_rooted_rf_to_true = panel$a_vi_mode_rooted_rf_to_true,
      modal_rooted_rf = panel$modal_rooted_rf,
      modal_differing_A_entries = panel$modal_differing_A_entries,
      beast_mode_log_sequence_likelihood = panel$beast_mode_log_sequence_likelihood,
      a_vi_mode_log_sequence_likelihood = panel$a_vi_mode_log_sequence_likelihood,
      clade_mae = panel$clade_mae,
      beast_rf_ess = beast_ess$rf_ess,
      beast_min_clade_ess = beast_ess$min_clade_ess,
      beast_source = file.path("beast_references", paste0("n", n, "_shared"),
                               basename(beast_path)),
      additional_beast_burnin_trees = 0L
    )
  }
}
if (!length(rows)) stop("No exported six- or ten-tip VI samples found.")
summary <- do.call(rbind, rows)
summary_dir <- file.path(analysis_dir, "plots", "n6_n10_beast_10x_summary")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
summary_path <- file.path(summary_dir, "comparison_summary.csv")
utils::write.csv(summary, summary_path, row.names = FALSE)
cat("\nWrote cross-experiment summary: ", summary_path, "\n", sep = "")
chain_path <- file.path(summary_dir, "beast_chain_diagnostics.csv")
utils::write.csv(do.call(rbind, chain_rows), chain_path, row.names = FALSE)
cat("Wrote BEAST chain diagnostics: ", chain_path, "\n", sep = "")

for (spec in list(
  list(column = "clade_mae", label = "Mean absolute clade-frequency error",
       file = "clade_mae_by_beta.png"),
  list(column = "modal_rooted_rf", label = "Rooted RF between sample modes",
       file = "modal_rf_by_beta.png"))) {
  figure <- ggplot2::ggplot(summary, ggplot2::aes(
    x = beta_init, y = .data[[spec$column]], color = chain_start,
    group = chain_start)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::facet_wrap(~n_tips, labeller = ggplot2::label_both,
                        scales = "free_y") +
    ggplot2::scale_x_log10(breaks = c(0.01, 0.1, 0.5, 1)) +
    ggplot2::labs(x = "Initial beta", y = spec$label,
                  color = "VI chain start") +
    ggplot2::theme_minimal(base_size = 13)
  ggplot2::ggsave(file.path(summary_dir, spec$file), figure,
                  width = 10, height = 5, dpi = 220, bg = "white")
}
