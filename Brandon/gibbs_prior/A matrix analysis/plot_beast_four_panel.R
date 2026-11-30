# Four-panel comparison of the most common ranked trees in BEAST and A-matrix
# VI samples. A separate heatmap compares their top genealogies by rooted RF
# and rank-aware A-matrix entry differences.
#
# Rscript plot_beast_four_panel.R [EXPERIMENT_ID_OR_OUTPUT_DIR] [BEAST_TREES] [PLOTS_DIR]
# In RStudio, edit experiment_id below and run the whole file, or source it and
# call plot_beast_four_panel("EXPERIMENT_ID").

# Edit this for RStudio's Run button. A command-line ID takes precedence.
experiment_id <- "n10_initbeta_0p5_original_two"

plot_source <- tryCatch(sys.frame(1L)$ofile, error = function(e) NULL)
plot_console_run <- FALSE
if (is.null(plot_source)) {
  file_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(file_arg)) plot_source <- sub("^--file=", "", file_arg[1L])
}
if (!is.null(plot_source) && !file.exists(plot_source)) {
  plot_source <- gsub("~\\+~", " ", plot_source)
}
if (is.null(plot_source) || !file.exists(plot_source)) {
  candidates <- file.path(getwd(), c(
    "A matrix analysis/plot_beast_four_panel.R", "plot_beast_four_panel.R",
    "Brandon/gibbs_prior/A matrix analysis/plot_beast_four_panel.R"
  ))
  candidates <- candidates[file.exists(candidates)]
  if (!length(candidates)) {
    stop("Cannot find plot_beast_four_panel.R from working directory: ", getwd())
  }
  plot_source <- candidates[1L]
  plot_console_run <- TRUE
}
plot_analysis_dir <- dirname(normalizePath(plot_source, mustWork = TRUE))

# Reuse the BEAST discovery, NEXUS reader, and rooted-clade definitions of the
# existing comparison, without running that comparison or changing its outputs.
plot_helpers <- new.env(parent = globalenv())
source(file.path(plot_analysis_dir, "compare_tree_samples.R"), local = plot_helpers)

plot_A_matrix <- function(tree, labels) {
  if (!setequal(tree$tip.label, labels) || anyDuplicated(tree$tip.label) ||
      !ape::is.rooted(tree)) {
    stop("A tree has different taxon labels or is unrooted.")
  }
  A <- phylodyn:::gen_Amat(tree)
  A <- A[, match(labels, tree$tip.label), drop = FALSE]
  if (!identical(dim(A), c(length(labels) - 1L, length(labels))) ||
      !phylodyn:::a_matrix_valid(A)) {
    stop("A tree could not be represented as a valid ranked A matrix.")
  }
  A
}

plot_A_key <- function(A) paste(as.vector(A), collapse = "")

plot_clade_frequency <- function(trees) {
  clades <- unlist(lapply(trees, plot_helpers$tree_clades), use.names = FALSE)
  counts <- table(clades)
  stats::setNames(as.numeric(counts) / length(trees), names(counts))
}

plot_spread <- function(A_values) {
  mu <- colMeans(A_values)
  2 * sum(mu * (1 - mu))
}

plot_load_fit <- function(output_dir, export_fasta) {
  summary_path <- file.path(output_dir, "export_summary.rds")
  source_result <- if (file.exists(summary_path)) {
    readRDS(summary_path)$source_result
  } else NULL
  candidates <- unique(c(source_result,
    file.path(dirname(plot_analysis_dir), "logs", "VB_master_A",
              basename(output_dir), "result.rds")))
  candidates <- candidates[file.exists(candidates)]
  if (!length(candidates)) stop("Cannot find the saved VI fit for ", output_dir)
  fit <- readRDS(candidates[1L])
  if (!inherits(fit$sequences, "phyDat") ||
      !is.finite(fit$config$rate) || fit$config$rate <= 0) {
    stop("The saved fit lacks sequences or a valid substitution rate.")
  }
  exported <- ape::read.FASTA(export_fasta)
  saved <- ape::as.DNAbin(fit$sequences)
  labels <- sort(names(exported))
  if (!setequal(labels, rownames(saved)) ||
      !identical(unname(as.matrix(exported[labels])),
                 unname(as.matrix(saved[labels, , drop = FALSE])))) {
    stop("The fit's sequences do not match this experiment's FASTA file.")
  }
  fit
}

plot_sequence_loglik <- function(tree, sequences, rate) {
  as.numeric(phangorn::pml(tree, sequences, bf = rep(0.25, 4L),
                          Q = c(1, 2, 1, 1, 2, 1), rate = rate)$logLik)
}

plot_rooted_rf <- function(first, second) {
  as.numeric(phangorn::RF.dist(first, second, normalize = FALSE,
                              check.labels = TRUE, rooted = TRUE))
}

plot_top_bars <- function(data, title, color_order) {
  bars <- rbind(BEAST = data$beast_probability,
                "A-matrix VI" = data$a_vi_probability)
  barplot(bars, beside = TRUE, names.arg = data$rank,
          col = color_order, border = NA,
          ylim = c(0, max(bars) * 1.12),
          xlab = "Rank within this sample", ylab = "Frequency",
          main = title)
  legend("topright", legend = c("BEAST", "A-matrix VI"),
         fill = color_order, bty = "n", cex = 0.75)
}

plot_beast_four_panel <- function(experiment, beast_path = NULL,
                                  plots_dir = NULL, top_n = 5L) {
  if (length(experiment) != 1L || is.na(experiment) || !nzchar(experiment)) {
    stop("Pass one experiment ID or exported output directory.")
  }
  if (length(top_n) != 1L || is.na(top_n) || top_n < 1L ||
      top_n != as.integer(top_n)) {
    stop("top_n must be a positive integer.")
  }
  output_dir <- if (dir.exists(experiment)) experiment else
    file.path(plot_analysis_dir, "outputs", experiment)
  if (!dir.exists(output_dir)) stop("Cannot find experiment: ", output_dir)
  output_dir <- normalizePath(output_dir, mustWork = TRUE)
  if (is.null(beast_path)) beast_path <- plot_helpers$find_experiment_beast(output_dir)
  beast_path <- normalizePath(beast_path, mustWork = TRUE)
  a_path <- file.path(output_dir, "sampled_trees.newick")
  if (!file.exists(a_path)) a_path <- file.path(output_dir, "sampled_trees.trees")
  a_trees <- plot_helpers$read_tree_sample(a_path)
  beast_trees <- plot_helpers$read_tree_sample(beast_path)
  export_fasta <- file.path(output_dir, "sequences.fasta")
  labels <- names(ape::read.FASTA(export_fasta))
  if (!length(labels) || anyDuplicated(labels)) stop("Invalid FASTA taxon labels.")
  if (!setequal(a_trees[[1L]]$tip.label, labels)) stop("A trees and FASTA differ.")
  cat("Reading ", length(a_trees), " A-matrix and ", length(beast_trees),
      " BEAST trees for ", basename(output_dir), "\n", sep = "")

  # Use the exported matrices when available, checking their order against the
  # corresponding tree file. BEAST branch lengths determine coalescence rank.
  matrices_path <- file.path(output_dir, "sampled_A_matrices.rds")
  if (file.exists(matrices_path)) {
    a_matrices <- readRDS(matrices_path)
    if (!is.list(a_matrices) || length(a_matrices) != length(a_trees)) {
      stop("sampled_A_matrices.rds and A tree file have different lengths.")
    }
    if (any(vapply(a_matrices, function(A) {
      !is.matrix(A) || !identical(colnames(A), labels) ||
        !identical(dim(A), c(length(labels) - 1L, length(labels)))
    }, logical(1L)))) stop("Exported A matrices do not match FASTA labels.")
    check <- unique(c(seq_len(min(5L, length(a_trees))),
                      tail(seq_along(a_trees), min(5L, length(a_trees)))))
    for (i in check) {
      if (!identical(unname(a_matrices[[i]]),
                     unname(plot_A_matrix(a_trees[[i]], labels)))) {
        stop("Exported A matrix does not match A tree ", i, ".")
      }
    }
  } else {
    a_matrices <- lapply(a_trees, plot_A_matrix, labels = labels)
  }
  beast_matrices <- lapply(beast_trees, plot_A_matrix, labels = labels)
  a_values <- t(vapply(a_matrices, as.vector, numeric(length(a_matrices[[1L]]))))
  beast_values <- t(vapply(beast_matrices, as.vector,
                           numeric(length(beast_matrices[[1L]]))))
  a_keys <- vapply(a_matrices, plot_A_key, character(1L))
  beast_keys <- vapply(beast_matrices, plot_A_key, character(1L))
  beast_counts <- sort(table(beast_keys), decreasing = TRUE)
  a_counts <- sort(table(a_keys), decreasing = TRUE)
  shared_keys <- intersect(names(a_counts), names(beast_counts))
  beast_overlap_mass <- sum(beast_counts[shared_keys]) / length(beast_keys)
  a_overlap_mass <- sum(a_counts[shared_keys]) / length(a_keys)
  beast_top_keys <- names(head(beast_counts, top_n))
  a_top_keys <- names(head(a_counts, top_n))

  beast_clades <- plot_clade_frequency(beast_trees)
  a_clades <- plot_clade_frequency(a_trees)
  clade_names <- sort(unique(c(names(beast_clades), names(a_clades))))
  clade_data <- data.frame(
    clade = clade_names,
    beast = as.numeric(beast_clades[clade_names]),
    a_vi = as.numeric(a_clades[clade_names]))
  clade_data$beast[is.na(clade_data$beast)] <- 0
  clade_data$a_vi[is.na(clade_data$a_vi)] <- 0
  spread <- c(BEAST = plot_spread(beast_values),
              "A-matrix VI" = plot_spread(a_values))
  make_top_data <- function(keys, ranked_by) {
    b_count <- as.numeric(beast_counts[keys])
    a_count <- as.numeric(a_counts[keys])
    b_count[is.na(b_count)] <- 0
    a_count[is.na(a_count)] <- 0
    source_trees <- if (ranked_by == "BEAST") beast_trees else a_trees
    source_keys <- if (ranked_by == "BEAST") beast_keys else a_keys
    data.frame(
      ranked_by = ranked_by, rank = seq_along(keys), A_key = keys,
      beast_count = b_count, beast_probability = b_count / length(beast_keys),
      a_vi_count = a_count, a_vi_probability = a_count / length(a_keys),
      example_newick = vapply(keys, function(key) {
        ape::write.tree(source_trees[[match(key, source_keys)]])
      }, character(1L)))
  }
  top_beast <- make_top_data(beast_top_keys, "BEAST")
  top_a <- make_top_data(a_top_keys, "A-matrix VI")
  top_data <- rbind(top_a, top_beast)

  fit <- plot_load_fit(output_dir, export_fasta)
  true_path <- plot_helpers$find_true_tree(output_dir, export_fasta)
  true_tree <- ape::read.tree(true_path)
  if (!inherits(true_tree, "phylo") ||
      !setequal(true_tree$tip.label, labels) || !ape::is.rooted(true_tree)) {
    stop("The true tree must be one rooted tree with the FASTA taxon labels.")
  }
  true_A <- plot_A_matrix(true_tree, labels)
  true_loglik <- plot_sequence_loglik(true_tree, fit$sequences, fit$config$rate)
  top_source_trees <- lapply(seq_len(nrow(top_data)), function(i) {
    if (top_data$ranked_by[i] == "BEAST") {
      beast_trees[[match(top_data$A_key[i], beast_keys)]]
    } else {
      a_trees[[match(top_data$A_key[i], a_keys)]]
    }
  })
  top_source_matrices <- lapply(seq_len(nrow(top_data)), function(i) {
    if (top_data$ranked_by[i] == "BEAST") {
      beast_matrices[[match(top_data$A_key[i], beast_keys)]]
    } else {
      a_matrices[[match(top_data$A_key[i], a_keys)]]
    }
  })
  top_data$log_sequence_likelihood <- vapply(top_source_trees,
    plot_sequence_loglik, numeric(1L), sequences = fit$sequences,
    rate = fit$config$rate)
  top_data$log_likelihood_minus_true <-
    top_data$log_sequence_likelihood - true_loglik
  top_data$rooted_rf_to_true <- vapply(top_source_trees, plot_rooted_rf,
                                      numeric(1L), second = true_tree)
  top_data$differing_A_entries_to_true <- vapply(top_source_matrices,
    function(A) sum(A != true_A), integer(1L))

  # RF compares rooted topology. A-entry distance additionally detects
  # different coalescence ranks when the unranked topology is the same.
  distances <- expand.grid(beast_rank = seq_along(beast_top_keys),
                           a_vi_rank = seq_along(a_top_keys))
  distances$beast_A_key <- beast_top_keys[distances$beast_rank]
  distances$a_vi_A_key <- a_top_keys[distances$a_vi_rank]
  distances$rooted_rf <- vapply(seq_len(nrow(distances)), function(i) {
    b <- beast_trees[[match(distances$beast_A_key[i], beast_keys)]]
    a <- a_trees[[match(distances$a_vi_A_key[i], a_keys)]]
    plot_rooted_rf(b, a)
  }, numeric(1L))
  distances$differing_A_entries <- vapply(seq_len(nrow(distances)), function(i) {
    b <- beast_matrices[[match(distances$beast_A_key[i], beast_keys)]]
    a <- a_matrices[[match(distances$a_vi_A_key[i], a_keys)]]
    sum(b != a)
  }, integer(1L))
  modal_distance <- distances[distances$beast_rank == 1L &
                                distances$a_vi_rank == 1L, , drop = FALSE]
  top_data$rooted_rf_to_other_mode <- vapply(seq_len(nrow(top_data)), function(i) {
    if (top_data$ranked_by[i] == "BEAST") {
      distances$rooted_rf[distances$beast_rank == top_data$rank[i] &
                            distances$a_vi_rank == 1L]
    } else {
      distances$rooted_rf[distances$a_vi_rank == top_data$rank[i] &
                            distances$beast_rank == 1L]
    }
  }, numeric(1L))
  top_data$min_rooted_rf_to_other_top <- vapply(seq_len(nrow(top_data)), function(i) {
    if (top_data$ranked_by[i] == "BEAST") {
      min(distances$rooted_rf[distances$beast_rank == top_data$rank[i]])
    } else {
      min(distances$rooted_rf[distances$a_vi_rank == top_data$rank[i]])
    }
  }, numeric(1L))

  if (is.null(plots_dir)) {
    plots_dir <- file.path(plot_analysis_dir, "plots", basename(output_dir))
  }
  dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)
  plot_file <- file.path(plots_dir, "beast_four_panel.png")
  distance_file <- file.path(plots_dir, "top_genealogy_distances.png")
  summary <- data.frame(
    experiment_id = basename(output_dir), n_tips = length(labels),
    n_beast = length(beast_trees), n_a_vi = length(a_trees),
    top_n_beast = length(beast_top_keys), top_n_a_vi = length(a_top_keys),
    beast_distinct_histories = length(beast_counts),
    a_vi_distinct_histories = length(a_counts),
    shared_observed_histories = length(shared_keys),
    beast_mass_on_shared_histories = beast_overlap_mass,
    a_vi_mass_on_shared_histories = a_overlap_mass,
    modal_rooted_rf = modal_distance$rooted_rf,
    modal_differing_A_entries = modal_distance$differing_A_entries,
    true_tree_log_sequence_likelihood = true_loglik,
    beast_mode_log_sequence_likelihood =
      top_data$log_sequence_likelihood[top_data$ranked_by == "BEAST"][1L],
    a_vi_mode_log_sequence_likelihood =
      top_data$log_sequence_likelihood[top_data$ranked_by == "A-matrix VI"][1L],
    beast_mode_rooted_rf_to_true =
      top_data$rooted_rf_to_true[top_data$ranked_by == "BEAST"][1L],
    a_vi_mode_rooted_rf_to_true =
      top_data$rooted_rf_to_true[top_data$ranked_by == "A-matrix VI"][1L],
    beast_pairwise_A_difference = unname(spread[1L]),
    a_vi_pairwise_A_difference = unname(spread[2L]),
    clade_mae = mean(abs(clade_data$beast - clade_data$a_vi)))
  utils::write.csv(summary, file.path(plots_dir, "beast_four_panel_summary.csv"),
                   row.names = FALSE)
  utils::write.csv(clade_data, file.path(plots_dir, "beast_clade_support.csv"),
                   row.names = FALSE)
  utils::write.csv(top_data, file.path(plots_dir, "beast_top_ranked_genealogies.csv"),
                   row.names = FALSE)
  diagnostics <- top_data[, c("ranked_by", "rank", "A_key",
                              "beast_count", "beast_probability",
                              "a_vi_count", "a_vi_probability",
                              "log_sequence_likelihood",
                              "log_likelihood_minus_true",
                              "rooted_rf_to_true",
                              "differing_A_entries_to_true",
                              "rooted_rf_to_other_mode",
                              "min_rooted_rf_to_other_top")]
  utils::write.csv(diagnostics,
                   file.path(plots_dir, "top_genealogy_diagnostics.csv"),
                   row.names = FALSE)
  utils::write.csv(distances, file.path(plots_dir, "top_genealogy_distances.csv"),
                   row.names = FALSE)

  distance_long <- rbind(
    data.frame(distances[c("beast_rank", "a_vi_rank")],
               metric = "Rooted RF", value = distances$rooted_rf),
    data.frame(distances[c("beast_rank", "a_vi_rank")],
               metric = "Differing A entries", value = distances$differing_A_entries))
  distance_long$within_metric <- ave(distance_long$value, distance_long$metric,
                                     FUN = function(v) v / max(v))
  distance_plot <- ggplot2::ggplot(distance_long,
    ggplot2::aes(x = a_vi_rank, y = beast_rank, fill = within_metric)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = value), size = 5) +
    ggplot2::facet_wrap(~ metric, nrow = 1L) +
    ggplot2::scale_fill_gradient(low = "#f5f7f8", high = "#1681A1",
                                 guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(a_top_keys)) +
    ggplot2::scale_y_reverse(breaks = seq_along(beast_top_keys)) +
    ggplot2::labs(title = "Distances among the most frequent ranked genealogies",
                  subtitle = "Color scales within each metric; numbers are raw distances",
                  x = "A-matrix VI rank", y = "BEAST rank") +
    ggplot2::theme_minimal(base_size = 14)
  display_table <- data.frame(
    Sample = ifelse(top_data$ranked_by == "BEAST", "BEAST", "VI"),
    Rank = top_data$rank,
    Frequency = sprintf("%.4f", ifelse(top_data$ranked_by == "BEAST",
                                      top_data$beast_probability,
                                      top_data$a_vi_probability)),
    `Log likelihood` = sprintf("%.2f", top_data$log_sequence_likelihood),
    `RF to true` = top_data$rooted_rf_to_true,
    `RF to other sample mode` = top_data$rooted_rf_to_other_mode,
    check.names = FALSE)
  table_rows <- nrow(display_table)
  table_cells <- do.call(rbind, lapply(seq_along(display_table), function(j) {
    data.frame(x = j, y = rev(seq_len(table_rows)),
               label = as.character(display_table[[j]]))
  }))
  table_header <- data.frame(x = seq_along(display_table), y = table_rows + 1L,
                             label = names(display_table))
  row_background <- data.frame(y = seq_len(table_rows),
    fill = rep(c("#f4f7f8", "#ffffff"), length.out = table_rows))
  table_plot <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = row_background,
      ggplot2::aes(xmin = 0.5, xmax = ncol(display_table) + 0.5,
                   ymin = y - 0.5, ymax = y + 0.5),
      fill = row_background$fill) +
    ggplot2::geom_text(data = table_cells,
      ggplot2::aes(x = x, y = y, label = label), size = 4.3) +
    ggplot2::geom_text(data = table_header,
      ggplot2::aes(x = x, y = y, label = label),
      fontface = "bold", size = 4.3) +
    ggplot2::geom_hline(yintercept = table_rows / 2 + 0.5,
                        color = "#7f8c8d", linewidth = 0.6) +
    ggplot2::coord_cartesian(xlim = c(0.5, ncol(display_table) + 0.5),
                             ylim = c(0.5, table_rows + 1.5),
                             expand = FALSE) +
    ggplot2::labs(
      title = "Top trees: sequence fit and distance to the true tree",
      subtitle = "Other sample mode = that sample's most frequent tree") +
    ggplot2::theme_void(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 16),
      plot.subtitle = ggplot2::element_text(size = 12))
  table_file <- file.path(plots_dir, "top_genealogy_table.png")
  ggplot2::ggsave(table_file, plot = table_plot,
                  width = 12, height = 5.5, dpi = 300, bg = "white")
  grDevices::png(distance_file, width = 3600, height = 2800,
                 res = 300, bg = "white")
  tryCatch(gridExtra::grid.arrange(distance_plot, table_plot,
                                   ncol = 1L, heights = c(1.5, 1)),
           finally = grDevices::dev.off())

  grDevices::png(plot_file, width = 2400, height = 1650, res = 200)
  old_par <- par(mfrow = c(2L, 2L), mar = c(5.7, 5.3, 3.3, 1.2))
  tryCatch({
    plot_top_bars(top_a,
      paste0("Top ", nrow(top_a), " A-matrix VI genealogies"),
      c("#333333", "#1681A1"))

    par(pty = "s")
    plot(clade_data$beast, clade_data$a_vi, pch = 19,
         col = grDevices::adjustcolor("#1681A1", alpha.f = 0.68),
         xlim = c(0, 1), ylim = c(0, 1), asp = 1,
         xlab = "BEAST clade frequency", ylab = "A-matrix VI clade frequency",
         main = "Clade support")
    abline(0, 1, lty = 2L, col = "#555555")
    par(pty = "m")

    plot_top_bars(top_beast,
      paste0("Top ", nrow(top_beast), " BEAST genealogies"),
      c("#333333", "#1681A1"))

    barplot(spread, col = c("#333333", "#1681A1"), border = "#333333",
            ylim = c(0, max(spread) * 1.14),
            ylab = "Expected number of differing A entries",
            main = "Structural spread: two independent draws",
            cex.names = 0.85)
  }, finally = {
    par(old_par)
    grDevices::dev.off()
  })
  cat("Wrote ", plot_file, ", ", distance_file, ", ", table_file,
      ", and five companion CSV files.\n", sep = "")
  invisible(list(summary = summary, clades = clade_data, top = top_data,
                 diagnostics = diagnostics, distances = distances,
                 plot_file = plot_file,
                 distance_file = distance_file, table_file = table_file))
}

if (sys.nframe() == 0L || plot_console_run) {
  args <- if (plot_console_run) character() else commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L) {
    stop("Usage: Rscript plot_beast_four_panel.R [EXPERIMENT_ID_OR_OUTPUT_DIR] [BEAST_TREES] [PLOTS_DIR]")
  }
  selected <- if (length(args)) args[1L] else
    if (!is.null(experiment_id)) experiment_id else plot_helpers$default_experiment()
  plot_beast_four_panel(selected,
    beast_path = if (length(args) >= 2L) args[2L] else NULL,
    plots_dir = if (length(args) >= 3L) args[3L] else NULL)
}
