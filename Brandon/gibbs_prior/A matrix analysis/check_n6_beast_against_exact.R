# Check the completed six-tip 10x BEAST chain against the exactly enumerated
# fixed-times posterior. Run with Rscript from any directory.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
analysis_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
gibbs_dir <- dirname(analysis_dir)
source(file.path(gibbs_dir, "exact_compare_VB_master_A.R"))

fit_path <- file.path(gibbs_dir, "logs", "VB_master_A",
                      "n6_initbeta_0p01_original_two", "result.rds")
exact <- run_exact_compare_VB_master_A(fit_path, plot_file = NULL)
reference_fit <- readRDS(fit_path)
labels <- names(reference_fit$sequences)
exact_keys <- apply(exact$A_values, 1L, paste0, collapse = "")
if (anyDuplicated(exact_keys)) stop("Exact enumeration contains duplicate A matrices.")

beast_path <- file.path(analysis_dir, "beast_references", "n6_shared",
                        "beast_n6_10x-tree.trees")
trees <- ape::read.nexus(beast_path)
if (length(trees) != 10001L) stop("Expected 10,001 completed BEAST trees.")
beast_keys <- vapply(trees, function(tree) {
  A <- phylodyn:::gen_Amat(tree)
  paste0(as.vector(A[, match(labels, tree$tip.label), drop = FALSE]),
         collapse = "")
}, character(1L))
beast_counts <- table(factor(beast_keys, levels = exact_keys))
beast_prob <- as.numeric(beast_counts) / length(beast_keys)
if (sum(beast_prob) != 1) stop("A BEAST tree was absent from exact enumeration.")
posterior <- exact$posterior
results <- data.frame(
  n_tips = 6L, n_exact_histories = length(posterior),
  n_beast_trees = length(beast_keys),
  n_beast_histories = sum(beast_counts > 0L),
  total_variation_beast_to_exact = sum(abs(beast_prob - posterior)) / 2,
  kl_beast_to_exact = exact_A_kl(beast_prob, exact$logposterior),
  exact_mass_on_beast_observed_histories = sum(posterior[beast_counts > 0L]),
  additional_beast_burnin_trees = 0L)
output_dir <- file.path(analysis_dir, "plots", "n6_n10_beast_10x_summary")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
path <- file.path(output_dir, "n6_beast_vs_exact.csv")
utils::write.csv(results, path, row.names = FALSE)
print(results, row.names = FALSE, digits = 5)
cat("Wrote: ", path, "\n", sep = "")

# The exact posterior is shared by all eight six-tip fits, so their learned
# distributions can be evaluated without any additional tree sampling.
fit_dirs <- list.dirs(file.path(gibbs_dir, "logs", "VB_master_A"),
                      recursive = FALSE, full.names = TRUE)
fit_dirs <- fit_dirs[grepl("^n6_initbeta_", basename(fit_dirs)) &
                       file.exists(file.path(fit_dirs, "result.rds"))]
vi_rows <- lapply(sort(fit_dirs), function(fit_dir) {
  fit <- readRDS(file.path(fit_dir, "result.rds"))
  if (!identical(names(fit$sequences), labels) ||
      !identical(fit$sequences, reference_fit$sequences) ||
      !identical(fit$coal_times, reference_fit$coal_times)) {
    stop("Six-tip VI fit uses different data or times: ", fit_dir)
  }
  score <- as.numeric(exact$A_values %*% as.vector(fit$theta))
  q <- exp(score - exact_A_logsumexp(score))
  data.frame(experiment_id = basename(fit_dir),
             beta_init = fit$config$beta_init,
             total_variation_vi_to_exact = sum(abs(q - posterior)) / 2,
             kl_vi_to_exact = exact_A_kl(q, exact$logposterior))
})
vi_path <- file.path(output_dir, "n6_vi_vs_exact.csv")
vi_data <- do.call(rbind, vi_rows)
utils::write.csv(vi_data, vi_path, row.names = FALSE)
cat("Wrote: ", vi_path, "\n", sep = "")

vi_data$chain_start <- ifelse(grepl("_upgma_one$", vi_data$experiment_id),
                              "UPGMA only", "Original two")
figure <- ggplot2::ggplot(vi_data, ggplot2::aes(
  x = beta_init, y = total_variation_vi_to_exact,
  color = chain_start, group = chain_start)) +
  ggplot2::geom_hline(yintercept = results$total_variation_beast_to_exact,
                      linetype = "dashed", color = "#333333") +
  ggplot2::geom_line(linewidth = 0.8) +
  ggplot2::geom_point(size = 2.8) +
  ggplot2::scale_x_log10(breaks = c(0.01, 0.1, 0.5, 1)) +
  ggplot2::coord_cartesian(ylim = c(0, 1)) +
  ggplot2::labs(x = "Initial beta", y = "Total variation from exact posterior",
                color = "VI chain start",
                subtitle = "Dashed line: empirical BEAST sample versus exact posterior") +
  ggplot2::theme_minimal(base_size = 13)
figure_path <- file.path(output_dir, "n6_exact_total_variation_by_beta.png")
ggplot2::ggsave(figure_path, figure, width = 9, height = 5.5,
                dpi = 220, bg = "white")
cat("Wrote: ", figure_path, "\n", sep = "")
