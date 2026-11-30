# Binary encoding of the fixed-diagonal, labeled F-matrix.
# The F block is called A in heterochronous_fmatrix_utils.R.
# Source this file to use fmatrix_from_binary() and binary_from_fmatrix().
# Example: mat <- fmatrix_from_binary(4, "0", "010100")
#          binary_from_fmatrix(mat)

.check_n_tips <- function(n_tips) {
  if (length(n_tips) != 1L || is.na(n_tips) || !is.numeric(n_tips) ||
      !is.finite(n_tips) || n_tips < 2L || n_tips != floor(n_tips)) {
    stop("n_tips must be one integer at least 2.")
  }
  as.integer(n_tips)
}

.read_bits <- function(bits, expected, label) {
  if (is.character(bits) && length(bits) == 1L) {
    bits <- strsplit(gsub("[[:space:],]", "", bits), "", fixed = TRUE)[[1L]]
  }
  if (length(bits) != expected || anyNA(bits) ||
      !all(as.character(bits) %in% c("0", "1"))) {
    stop(label, " must contain exactly ", expected, " binary digits (0 or 1).")
  }
  as.integer(bits)
}

.encoding_counts <- function(n_tips) {
  h <- n_tips - 1L
  c(F = (h - 1L) * (h - 2L) / 2L, B = h * (h - 1L))
}

.entry_bounds <- function(mat, diagonal, i, j) {
  a <- if (j == 1L) 0L else mat[i, j - 1L]
  b <- mat[i - 1L, j]
  c <- if (j == 1L) 0L else mat[i - 1L, j - 1L]
  lower <- max(a, b - 1L, a + b - c - 1L)
  upper <- min(b, a + b - c, diagonal[i - 1L] - 1L)
  c(lower = lower, upper = upper)
}

.fixed_fmatrix <- function(n_tips) {
  h <- n_tips - 1L
  m <- 2L * h
  diagonal <- c(seq.int(2L, n_tips), seq.int(n_tips - 1L, 1L))
  mat <- matrix(0L, nrow = m, ncol = m)
  diag(mat) <- diagonal
  for (i in 2:m) mat[i, i - 1L] <- diagonal[i - 1L] - 1L
  for (r in seq_len(h)) {
    mat[h + r, h + seq_len(r)] <- n_tips - r
    mat[h + r, h] <- n_tips - r
  }
  list(mat = mat, diagonal = diagonal)
}

# f_bits has (n-2)(n-3)/2 bits; b_bits has (n-1)(n-2) bits.
# Bits are read row by row within F, then row by row within B.
# A 0 selects the lower bound; a 1 selects the clipped upper bound.
# Both bits have the same effect when the bounds tie.
fmatrix_from_binary <- function(n_tips, f_bits, b_bits) {
  n_tips <- .check_n_tips(n_tips)
  counts <- .encoding_counts(n_tips)
  f_bits <- .read_bits(f_bits, counts[["F"]], "f_bits")
  b_bits <- .read_bits(b_bits, counts[["B"]], "b_bits")
  fixed <- .fixed_fmatrix(n_tips)
  mat <- fixed$mat
  diagonal <- fixed$diagonal
  h <- n_tips - 1L

  k <- 0L
  if (h >= 3L) for (i in 3:h) for (j in seq_len(i - 2L)) {
    k <- k + 1L
    bounds <- .entry_bounds(mat, diagonal, i, j)
    if (bounds[["lower"]] > bounds[["upper"]] ||
        bounds[["upper"]] - bounds[["lower"]] > 1L) {
      stop("Invalid bounds at F[", i, ",", j, "].")
    }
    mat[i, j] <- bounds[[f_bits[k] + 1L]]
  }

  k <- 0L
  if (h >= 2L) for (r in seq_len(h)) for (j in seq_len(h - 1L)) {
    k <- k + 1L
    i <- h + r
    bounds <- .entry_bounds(mat, diagonal, i, j)
    if (bounds[["lower"]] > bounds[["upper"]] ||
        bounds[["upper"]] - bounds[["lower"]] > 1L) {
      stop("Invalid bounds at B[", r, ",", j, "].")
    }
    mat[i, j] <- bounds[[b_bits[k] + 1L]]
  }
  mat
}

# Inverse of the construction on a valid fixed-diagonal F-matrix.
# Forced entries receive a representative raw bit 0 and a unique symbol "1/2".
binary_from_fmatrix <- function(mat) {
  if (!is.matrix(mat) || !is.numeric(mat) || nrow(mat) != ncol(mat) ||
      nrow(mat) %% 2L != 0L || anyNA(mat) ||
      any(!is.finite(mat)) || any(mat != floor(mat))) {
    stop("mat must be a square, even-dimensional integer-valued matrix.")
  }
  n_tips <- .check_n_tips(nrow(mat) / 2L + 1L)
  h <- n_tips - 1L
  fixed <- .fixed_fmatrix(n_tips)
  diagonal <- fixed$diagonal
  expected <- fixed$mat
  m <- nrow(mat)
  if (any(mat[upper.tri(mat)] != 0L) ||
      any(diag(mat) != diagonal) ||
      any(mat[cbind(2:m, 1:(m - 1L))] !=
          expected[cbind(2:m, 1:(m - 1L))]) ||
      any(mat[seq_len(h), h + seq_len(h), drop = FALSE] != 0L) ||
      any(mat[h + seq_len(h), h + seq_len(h), drop = FALSE] !=
          expected[h + seq_len(h), h + seq_len(h), drop = FALSE]) ||
      any(mat[h + seq_len(h), h] != expected[h + seq_len(h), h])) {
    stop("mat has a wrong fixed diagonal, subdiagonal, C block, B last column, or upper triangle.")
  }

  counts <- .encoding_counts(n_tips)
  f_bits <- integer(counts[["F"]])
  b_bits <- integer(counts[["B"]])
  f_unique <- character(counts[["F"]])
  b_unique <- character(counts[["B"]])

  read_entry <- function(i, j) {
    bounds <- .entry_bounds(mat, diagonal, i, j)
    value <- mat[i, j]
    if (bounds[["lower"]] > bounds[["upper"]] ||
        bounds[["upper"]] - bounds[["lower"]] > 1L ||
        !(value %in% bounds)) {
      stop("Invalid entry at row ", i, ", column ", j, ".")
    }
    if (bounds[["lower"]] == bounds[["upper"]]) {
      return(list(bit = 0L, unique = "1/2"))
    }
    bit <- as.integer(value == bounds[["upper"]])
    list(bit = bit, unique = as.character(bit))
  }

  k <- 0L
  if (h >= 3L) for (i in 3:h) for (j in seq_len(i - 2L)) {
    k <- k + 1L
    entry <- read_entry(i, j)
    f_bits[k] <- entry$bit
    f_unique[k] <- entry$unique
  }
  k <- 0L
  if (h >= 2L) for (r in seq_len(h)) for (j in seq_len(h - 1L)) {
    k <- k + 1L
    entry <- read_entry(h + r, j)
    b_bits[k] <- entry$bit
    b_unique[k] <- entry$unique
  }

  list(
    f_bits = paste0(f_bits, collapse = ""),
    b_bits = paste0(b_bits, collapse = ""),
    f_unique = paste(f_unique, collapse = ","),
    b_unique = paste(b_unique, collapse = ",")
  )
}
