# Run with:
# Rscript verify_binary_fmatrix_encoding.R [n_tips] [output.tsv.gz]
# Defaults to n_tips = 8 and writes all inverse encodings beside this script.
# The enumeration uses the same row transitions as the fmatrix helper, but
# streams one matrix at a time instead of retaining 1,587,600 matrices in RAM.

args_full <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_full, value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- sub("^--file=", "", script_arg)
if (!file.exists(script_path)) script_path <- gsub("~\\+~", " ", script_path)
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
source(file.path(script_dir, "binary_fmatrix_encoding.R"))
source(file.path(script_dir, "..", "heterochronous_fmatrix_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
n_tips <- if (length(args) >= 1L) .check_n_tips(as.numeric(args[[1L]])) else 8L
output <- if (length(args) >= 2L) args[[2L]] else
  file.path(script_dir, paste0("binary_fmatrix_n", n_tips, "_encodings.tsv.gz"))

# Exhaust all raw strings at n = 5. This checks the forward rule at every bit
# assignment where exhaustive raw-string testing is inexpensive (2^15 = 32768).
check_all_small_strings <- function() {
  n <- 5L
  counts <- .encoding_counts(n)
  k <- sum(counts)
  helper_states <- enumerate_fixed_diagonal_fmats(
    fixed_isochronous_completion_diagonal(n)
  )
  helper_keys <- vapply(helper_states, function(x) matrix_key(x$F), character(1))
  generated_keys <- character(2^k)

  for (index in 0:(2^k - 1L)) {
    bits <- as.integer(intToBits(index))[seq_len(k)]
    f_bits <- bits[seq_len(counts[["F"]])]
    b_bits <- bits[counts[["F"]] + seq_len(counts[["B"]])]
    mat <- fmatrix_from_binary(n, f_bits, b_bits)
    generated_keys[index + 1L] <- matrix_key(mat)
    inverse <- binary_from_fmatrix(mat)
    if (!identical(mat, fmatrix_from_binary(n, inverse$f_bits, inverse$b_bits))) {
      stop("Small-string round trip failed at raw string ", index, ".")
    }
  }
  if (!setequal(generated_keys, helper_keys)) {
    stop("Raw strings and helper enumeration disagree at n = 5.")
  }
  cat("n=5: all", 2^k, "raw strings generate the",
      length(helper_keys), "valid helper matrices.\n")
}

# Directly adapt enumerate_fixed_diagonal_fmats() from the helper: D gives the
# allowed row cutoffs. The helper materializes every state; this depth-first
# version invokes visit() on each completed matrix and stores only one matrix.
visit_fixed_diagonal_fmats <- function(diagonal, visit) {
  m <- length(diagonal)
  mat <- matrix(0L, nrow = m, ncol = m)
  diag(mat) <- diagonal
  count <- 0L

  walk <- function(i) {
    if (i > m) {
      count <<- count + 1L
      visit(mat, count)
      return(invisible(NULL))
    }
    cols <- seq_len(i - 1L)
    previous_row <- mat[i - 1L, cols]
    D <- previous_d_counts(previous_row)
    for (cutoff in which(D > 0L)) {
      mat[i, cols] <<- previous_row - as.integer(cols >= cutoff)
      walk(i + 1L)
    }
    invisible(NULL)
  }

  walk(2L)
  count
}

check_all_small_strings()

diagonal <- fixed_isochronous_completion_diagonal(n_tips)
expected_count <- prod(as.double(diagonal)) / 2^(n_tips - 1L)

# Check raw strings at the requested size against the helper's independent
# row-cutoff rule. Exhausting all 2^57 raw strings at n = 8 is impractical.
set.seed(20261111L)
counts <- .encoding_counts(n_tips)
for (trial in seq_len(10000L)) {
  mat <- fmatrix_from_binary(
    n_tips,
    sample.int(2L, counts[["F"]], replace = TRUE) - 1L,
    sample.int(2L, counts[["B"]], replace = TRUE) - 1L
  )
  for (i in 2:nrow(mat)) {
    cols <- seq_len(i - 1L)
    previous_row <- mat[i - 1L, cols]
    delta <- previous_row - mat[i, cols]
    cutoff <- match(1L, delta)
    D <- previous_d_counts(previous_row)
    if (is.na(cutoff) || D[cutoff] <= 0L ||
        !identical(as.integer(delta), as.integer(cols >= cutoff))) {
      stop("Raw string trial ", trial, " violates the helper row-cutoff rule at row ", i, ".")
    }
  }
}
cat("n=", n_tips, ": 10,000 random raw strings obey the helper row rule.\n", sep = "")

connection <- gzfile(output, open = "wt", compression = 6L)
writeLines("matrix_index\tf_binary\tb_binary\tf_unique\tb_unique", connection)
buffer <- character(5000L)
buffer_n <- 0L
start <- proc.time()[["elapsed"]]

visit <- function(mat, index) {
  inverse <- binary_from_fmatrix(mat)
  rebuilt <- fmatrix_from_binary(n_tips, inverse$f_bits, inverse$b_bits)
  if (!identical(mat, rebuilt)) {
    stop("Round trip failed for enumerated matrix ", index, ".")
  }
  buffer_n <<- buffer_n + 1L
  buffer[[buffer_n]] <<- paste(index, inverse$f_bits, inverse$b_bits,
                              inverse$f_unique, inverse$b_unique, sep = "\t")
  if (buffer_n == length(buffer)) {
    writeLines(buffer, connection)
    buffer_n <<- 0L
  }
  if (index %% 100000L == 0L) {
    cat("Checked", format(index, big.mark = ","), "matrices in",
        round(proc.time()[["elapsed"]] - start, 1), "seconds\n")
    flush.console()
  }
}

cat("Streaming all ", format(expected_count, big.mark = ","),
    " n=", n_tips, " helper matrices...\n", sep = "")
count <- visit_fixed_diagonal_fmats(diagonal, visit)
if (buffer_n > 0L) writeLines(buffer[seq_len(buffer_n)], connection)
close(connection)
if (count != expected_count) {
  stop("Enumeration count ", count, " differs from expected ", expected_count, ".")
}
cat("PASS:", format(count, big.mark = ","),
    "matrices each have a reconstructing pair of binary strings.\n")
cat("Saved:", normalizePath(output), "\n")
