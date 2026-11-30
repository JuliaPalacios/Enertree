# Create one 100-million-step BEAST reference for each shared six- and ten-tip
# data set. Run with Rscript from any working directory.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- sub("^--file=", "", file_arg)
if (!file.exists(script_file)) script_file <- gsub("~\\+~", " ", script_file)
analysis_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
log_root <- file.path(dirname(analysis_dir), "logs", "VB_master_A")

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(xml2)
})

same_file <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(FALSE)
  size <- file.info(a)$size
  identical(size, file.info(b)$size) &&
    identical(readBin(a, "raw", size), readBin(b, "raw", size))
}

copy_verified <- function(source, target) {
  if (!file.exists(source)) stop("Missing source file: ", source)
  if (file.exists(target)) {
    if (!same_file(source, target)) stop("Existing file differs: ", target)
  } else if (!file.copy(source, target)) {
    stop("Could not copy file to: ", target)
  }
}

for (n in c(6L, 10L)) {
  ids <- sort(list.files(log_root, pattern = paste0("^n", n, "_initbeta_")))
  paths <- file.path(log_root, ids, "result.rds")
  if (!length(ids) || any(!file.exists(paths))) stop("Missing saved ", n, "-tip fits.")
  fits <- lapply(paths, readRDS)
  ref <- fits[[1L]]
  for (k in seq_along(fits)) {
    fit <- fits[[k]]
    if (fit$config$num_tips != n ||
        !identical(fit$sequences, ref$sequences) ||
        !identical(fit$coal_times, ref$coal_times) ||
        !identical(fit$A0, ref$A0) ||
        !identical(fit$initial_tree, ref$initial_tree) ||
        !identical(fit$config$rate, ref$config$rate) ||
        !identical(fit$true_tree, ref$true_tree)) {
      stop("Different BEAST target or UPGMA start in: ", ids[k])
    }
  }

  source_id <- if (n == 6L) "n6_initbeta_0p01_original_two" else
    "n10_initbeta_0p5_original_two"
  source_dir <- file.path(analysis_dir, "outputs", source_id)
  template_path <- file.path(source_dir, "beast_matched_A.xml")
  fasta_path <- file.path(source_dir, "sequences.fasta")
  true_tree_path <- file.path(source_dir, "true_tree.newick")
  if (!all(file.exists(c(template_path, fasta_path, true_tree_path)))) {
    stop("Missing matched XML, FASTA, or true tree in: ", source_dir)
  }
  fasta <- ape::read.FASTA(fasta_path)
  if (!identical(unname(as.matrix(fasta[sort(names(fasta))])),
                 unname(ape::as.DNAbin(ref$sequences)[sort(names(fasta)), , drop = FALSE]))) {
    stop("FASTA differs from the saved fit: ", source_id)
  }

  doc <- xml2::read_xml(template_path)
  sequence_nodes <- xml2::xml_find_all(doc, ".//data[@id='sequences']/sequence")
  xml_sequences <- setNames(xml2::xml_attr(sequence_nodes, "value"),
                            xml2::xml_attr(sequence_nodes, "taxon"))
  fasta_sequences <- vapply(as.character(fasta), function(x) {
    toupper(paste0(x, collapse = ""))
  }, character(1L))
  if (!identical(xml_sequences[sort(names(xml_sequences))],
                 fasta_sequences[sort(names(fasta_sequences))])) {
    stop("XML alignment differs from FASTA: ", source_id)
  }
  xml_tree <- ape::read.tree(text = xml2::xml_attr(
    xml2::xml_find_first(doc, ".//tree[@id='tree']"), "newick"))
  labels <- sort(ref$initial_tree$tip.label)
  if (!identical(sort(xml_tree$tip.label), labels) ||
      !isTRUE(all.equal(ape::cophenetic.phylo(xml_tree)[labels, labels],
                        ape::cophenetic.phylo(ref$initial_tree)[labels, labels],
                        tolerance = 1e-7))) {
    stop("XML starting tree differs from saved UPGMA tree: ", source_id)
  }
  if (xml2::xml_attr(xml2::xml_find_first(doc, ".//run[@id='mcmc']"),
                     "chainLength") != "10000000") {
    stop("Expected a 10-million-step template: ", template_path)
  }

  # Ten times as many proposals, with ten times the logging interval.
  xml2::xml_remove(xml2::xml_find_all(doc, ".//comment()"))
  xml2::xml_set_attr(xml2::xml_find_first(doc, ".//run[@id='mcmc']"),
                     "chainLength", "100000000")
  xml2::xml_set_attr(xml2::xml_find_first(doc, ".//state[@id='state']"),
                     "storeEvery", "50000")
  for (logger in xml2::xml_find_all(doc, ".//logger")) {
    xml2::xml_set_attr(logger, "logEvery", "10000")
  }
  output_dir <- file.path(analysis_dir, "beast_references", paste0("n", n, "_shared"))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  copy_verified(fasta_path, file.path(output_dir, "sequences.fasta"))
  copy_verified(true_tree_path, file.path(output_dir, "true_tree.newick"))
  output_path <- file.path(output_dir, paste0("beast_n", n, "_10x.xml"))
  if (file.exists(output_path)) {
    candidate <- tempfile(fileext = ".xml")
    on.exit(unlink(candidate), add = TRUE)
    xml2::write_xml(doc, candidate)
    if (!same_file(output_path, candidate)) stop("Existing XML differs: ", output_path)
    unlink(candidate)
  } else {
    xml2::write_xml(doc, output_path)
  }
  cat("Verified ", length(ids), " shared n=", n, " fits; wrote ", output_path, "\n", sep = "")
}
