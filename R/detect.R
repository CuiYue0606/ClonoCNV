# Check inputs

read_count_tsv <- function(path, raw = FALSE) {
  if (!nzchar(path) || file.access(path, mode = 4L) != 0L || dir.exists(path)) {
    stop("The count TSV must be a readable file: ", sQuote(path), call. = FALSE)
  }
  tbl <- utils::read.delim(path, check.names = FALSE, quote = "", comment.char = "",
    fileEncoding = "UTF-8")
  if (nrow(tbl) == 0L || ncol(tbl) < 4L ||
    !identical(names(tbl)[1:3], c("chr", "start", "end")) ||
    any(!nzchar(names(tbl))) || anyDuplicated(names(tbl))) {
    stop("Expected chr, start, end and uniquely named cell columns in ", sQuote(path),
      call. = FALSE)
  }

  coords <- tbl[, 1:3, drop = FALSE]
  if (anyNA(coords) || any(!nzchar(trimws(coords$chr))) ||
    !is.numeric(coords$start) || !is.numeric(coords$end) ||
    any(!is.finite(coords$start) | !is.finite(coords$end) |
      coords$start < 1 | coords$end < coords$start |
      coords$start != floor(coords$start) | coords$end != floor(coords$end))) {
    stop("Invalid bin coordinates in ", sQuote(path), call. = FALSE)
  }
  bin_keys <- paste(coords$chr, coords$start, coords$end, sep = "\t")
  if (anyDuplicated(bin_keys)) {
    stop("Duplicate bin coordinates in ", sQuote(path), call. = FALSE)
  }
  values <- tbl[, -(1:3), drop = FALSE]
  valid_values <- vapply(values, function(z) {
    is.numeric(z) && all(is.finite(z) & z >= 0) && (!raw || all(z == floor(z)))
  }, logical(1))
  if (!all(valid_values)) {
    stop(if (raw) "Raw read counts must be finite, nonnegative integers."
    else "Imputed read depths must be finite and nonnegative.", call. = FALSE)
  }
  return(list(coords = coords, bin_keys = bin_keys, values = values))
}

# Identify reference cells

find_normalcells <- function(data_impu, seed) {
  if (!is.null(seed)) set.seed(seed)
  ncells <- ncol(data_impu)
  cv <- vapply(data_impu,
    function(z) {stats::sd(z) / mean(z)},
    numeric(1))
  names(cv) <- colnames(data_impu)
  cv_simul <- stats::rnorm(ncells,
    mean = min(cv),
    sd = stats::sd(cv))
  names(cv_simul) <- paste0("simul", 1:length(cv_simul))
  cv <- c(cv_simul, cv)
  invisible(utils::capture.output(fit <- mixtools::normalmixEM(cv)))
  thr <- fit$mu[1] + 2 * fit$sigma[1]
  cv <- cv[!grepl('simul', names(cv))]
  thr <- min(thr, unname(stats::quantile(cv, probs = 0.01, na.rm = TRUE)))
  diploid <- names(cv[cv < thr])
  return(diploid)
}

estimate_reference_dispersion <- function(mu, y, sf, method) {
  k_upper <- c(stats::var(y / sf) / mean(y / sf), stats::var(y / sf) / mean(y / sf)^2, stats::var(y / sf))
  k_max <- k_upper[method]
  mle_res <- stats::optimize(calc_loglik, interval = c(0, k_max), mu = mu, y = y, sf = sf, method = method)
  k <- mle_res$minimum
  k_loglik <- mle_res$objective
  min_loglik <- -calc_loglik(k = 1e-05, mu = mu, y = y, sf = sf, method = method)
  mle_loglik <- -calc_loglik(k = k, mu = mu, y = y, sf = sf, method = method)
  max_loglik <- -calc_loglik(k = k_max, mu = mu, y = y, sf = sf, method = method)
  if (mle_loglik - min_loglik < 0.5) {
    if (mle_loglik - max_loglik > 10) {
      k_max <- stats::uniroot(function(x) calc_loglik(x, mu, y, sf, method) + mle_loglik - 10, c(1e-05, k_upper[method]))$root
    } else {
      k_max <- k_upper[method]
    }
    samp <- (exp((exp(stats::ppoints(100)) - 1) / 2) - 1) * k_max
    samp_loglik <- mapply(calc_loglik, k = samp, MoreArgs = list(mu = mu, y = y, sf = sf, method = method))
    samp_loglik_exp <- exp(-(samp_loglik - max(samp_loglik)))
    prop <- samp_loglik_exp / sum(samp_loglik_exp)
    k <- mean(sample(samp, 1000, replace = TRUE, prob = prop))
    k_loglik <- calc_loglik(k = k, mu = mu, y = y, sf = sf, method = method)
  }
  return(c(1 / k, k_loglik))
}
calc_loglik_vectorized <- function(k, mu, y, sf, method = 2) {
  if (method == 1) {
    term1 <- lgamma(y + mu / k)
    term2 <- lgamma(mu / k)
    term3 <- mu / k * log(1 / k)
    term4 <- (y + mu / k) * log(sf + 1 / k)
    return(-(term1 - term2 + term3 - term4))
  }
  if (method == 2) {
    term1 <- lgamma(y + 1 / k)
    term2 <- -1 * lgamma(1 / k)
    term3 <- 1 / k * log(1 / k)
    term4 <- -1 / k * log(mu)
    term5 <- -(y + 1 / k) * log(1 / (k * mu) + sf)
    return(-(term1 + term2 + term3 + term4 + term5))
  }
}

# Segment boundaries, gaps and nested intervals

check_nested <- function(mat, geno_intv) {
  mat_len <- nrow(mat)
  mat_width <- mat[, 2] - mat[, 1] + 1
  if (mat_len == 0) {
    is_nested <- 0
  } else if (mat_len == 1 &&
    mat[1, 1] == geno_intv[1] && mat[1, 2] == geno_intv[2]) {
    is_nested <- 0
  } else if (mat_len >= 2 && length(unique(mat[, 3])) == 1) {
    is_nested <- 0
  } else if (max(mat_width) <= 5) {
    is_nested <- 0
  } else if (mat_len == 1 &&
    (geno_intv[2] - geno_intv[1] - mat_width) == 1) {
    is_nested <- 0
  } else {
    is_nested <- 1
  }
  return(is_nested)
}
deal_boundaries <- function(mat, mat_orig, geno_intv) {
  st_min <- min(mat[, 1])
  ed_max <- max(mat[, 2])
  if (st_min > geno_intv[1]) {
    left_st <- geno_intv[1]
    left_ed <- st_min - 1
    if (left_ed == 1) {
      mat[which.min(mat[, 1]), 1] <- geno_intv[1]
    } else {
      left_overlap <- which(mat_orig[, 1] == left_st & mat_orig[, 2] == left_ed)
      if (length(left_overlap) > 0) {
        Z_temp <- mat_orig[left_overlap[1], 3]
        if (Z_temp < 0) {
          mat <- rbind(c(left_st, left_ed, 0), mat)
        } else {
          mat <- rbind(c(left_st, left_ed, 0), mat)
        }
      } else {
        mat <- rbind(c(left_st, left_ed, 0), mat)
      }
    }
  }
  if (ed_max < geno_intv[2]) {
    right_st <- ed_max + 1
    right_ed <- geno_intv[2]
    if (right_st == geno_intv[2]) {
      mat[which.max(mat[, 2]), 2] <- geno_intv[2]
    } else {
      right_overlap <- which(mat_orig[, 1] == right_st & mat_orig[, 2] == right_ed)
      if (length(right_overlap) > 0) {
        Z_temp <- mat_orig[right_overlap[1], 3]
        if (Z_temp < 0) {
          mat <- rbind(mat, c(right_st, right_ed, 0))
        } else {
          mat <- rbind(mat, c(right_st, right_ed, 0))
        }
      } else {
        mat <- rbind(mat, c(right_st, right_ed, 0))
      }
    }
  }
  return(mat)
}
adjust_reg_ranges <- function(mat, geno_intv, singlegap) {
  ord <- order(mat[, 1])
  mat_sort <- mat[ord, , drop = FALSE]
  gaps = mat_sort[-1, 1] - mat_sort[-nrow(mat_sort), 2] - 1
  if (singlegap) {
    mat_sort[-1, 1] <- mat_sort[-1, 1] - (gaps == 1)
  }
  if (any(gaps > 1)) {
    uncover <- matrix(nrow = nrow(mat_sort) - 1, ncol = ncol(mat_sort))
    uncover[, 1] <- mat_sort[seq_len(nrow(mat_sort) - 1), 2, drop = FALSE] + 1
    uncover[, 2] <- mat_sort[-1, 1, drop = FALSE] - 1
    uncover <- uncover[gaps > 1, , drop = FALSE]
  } else {
    uncover <- matrix(nrow = 0, ncol = ncol(mat_sort))
  }
  mat_all <- rbind(mat_sort[, 1:2, drop = FALSE], uncover[, 1:2, drop = FALSE])
  return(mat_all[order(mat_all[, 1]), , drop = FALSE])
}

# Scan candidate and nested intervals

detect_segments <- function(Y, geno_intv, baseline, theta, min_width) {
  if (geno_intv[2] - geno_intv[1] < 2) {
    return(list(i = NA, j = NA, Z = NA,
      calls = matrix(geno_intv, nrow = 1L),
      is_nested = 0))
  } else {
    num_bin <- nrow(Y)
    lmax <- num_bin - 1L

    i <- rep(seq_len(num_bin), each = lmax)
    j <- rep(seq_len(lmax), times = num_bin) + i
    keep_ij <- j <= num_bin
    i <- as.integer(i[keep_ij])
    j <- as.integer(j[keep_ij])

    Z <- numeric(length(i))
    bin_offset <- geno_intv[1] - 1L

    normal_cum <- c(0L, cumsum(baseline))
    C_normal_sum <- normal_cum[j + 1L] - normal_cum[i]
    L_normal_sum <- normal_cum[i]
    R_normal_sum <- normal_cum[num_bin + 1L] - normal_cum[j + 1L]

    tumor_cum <- apply(Y, 2, function(z) c(0L, cumsum(z)))

    for (samp in seq_len(ncol(Y))) {
      cum_samp <- tumor_cum[, samp]
      C_tumor_sum <- cum_samp[j + 1L] - cum_samp[i]
      L_tumor_sum <- cum_samp[i]
      R_tumor_sum <- cum_samp[num_bin + 1L] - cum_samp[j + 1L]

      C_ratio <- round(2 * (C_tumor_sum / C_normal_sum))
      L_ratio <- round(2 * (L_tumor_sum / L_normal_sum))
      L_ratio[is.na(L_ratio)] <- 2L
      R_ratio <- round(2 * (R_tumor_sum / R_normal_sum))
      R_ratio[is.na(R_ratio)] <- 2L

      lratio_L_h0 <- calc_loglik_vectorized(theta, L_normal_sum, L_tumor_sum, sf = 1)
      lratio_L_h1 <- calc_loglik_vectorized(theta, (L_ratio / 2) * L_normal_sum, L_tumor_sum, sf = 1)
      lratio_L <- lratio_L_h1 - lratio_L_h0
      lratio_L[which(is.na(lratio_L))] <- 0
      lratio_L[which(is.infinite(lratio_L))] <- 0
      lratio_R_h0 <- calc_loglik_vectorized(theta, R_normal_sum, R_tumor_sum, sf = 1)
      lratio_R_h1 <- calc_loglik_vectorized(theta, (R_ratio / 2) * R_normal_sum, R_tumor_sum, sf = 1)
      lratio_R <- lratio_R_h1 - lratio_R_h0
      lratio_R[which(is.na(lratio_R))] <- 0
      lratio_R[which(is.infinite(lratio_R))] <- 0
      lratio_C_h0 <- calc_loglik_vectorized(theta, C_normal_sum, C_tumor_sum, sf = 1)
      lratio_C_h1 <- calc_loglik_vectorized(theta, (C_ratio / 2) * C_normal_sum, C_tumor_sum, sf = 1)
      lratio_C <- lratio_C_h1 - lratio_C_h0
      lratio_C[which(is.na(lratio_C))] <- 0
      lratio_C[which(is.infinite(lratio_C))] <- 0
      lratio_total <- lratio_L + lratio_R + lratio_C

      Z <- Z + lratio_total
    }

    i <- i + bin_offset
    j <- j + bin_offset
    mat_all <- cbind(i, j, Z)
    sig_bins <- Z < 0
    sig_counts <- sum(sig_bins)

    if (sig_counts > 0) {
      sig_idx <- which(sig_bins)

      w_valid <- (j[sig_idx] - i[sig_idx] + 1) > 2L
      z_sig <- Z[sig_idx] < 0
      sig_idx2 <- sig_idx[w_valid & z_sig]

      if (length(sig_idx2) > 0) {
        ord <- order(Z[sig_idx2])
        sig_idx2 <- sig_idx2[ord]

        mat <- cbind(i[sig_idx2], j[sig_idx2], Z[sig_idx2])

        if (nrow(mat) >= 2) {
          s <- 1
          while (s <= nrow(mat)) {
            st <- mat[s, 1]
            ed <- mat[s, 2]
            s_overlap <- (mat[, 1] <= ed & mat[, 2] >= st)
            s_overlap[s] <- FALSE
            mat <- mat[!s_overlap, , drop = FALSE]
            s <- s + 1
          }
        }

        mat <- mat[mat[, 3] < 0, , drop = FALSE]
        if (min_width) {
          mat <- mat[(mat[, 2] - mat[, 1] + 1) >= 5, , drop = FALSE]
        }
        is_nested <- check_nested(mat, geno_intv)

        if (nrow(mat) > 0) {

          mat <- deal_boundaries(mat, mat_all, geno_intv)
        }

        if (nrow(mat) > 1) {

          mat <- adjust_reg_ranges(mat, geno_intv, singlegap = TRUE)
        }
        calls <- mat[, 1:2, drop = FALSE]
      } else {
        calls <- NULL
        is_nested <- 0
      }
    } else {
      calls <- NULL
      is_nested <- 0
    }

    return(list(i = i, j = j, Z = Z, calls = calls, is_nested = is_nested))
  }
}
search_nested <- function(Y, baseline, theta_normal, region, threshold) {
  nest_list <- mapply(function(start, end) {
    res <- detect_segments(Y[start:end, , drop = FALSE], c(start, end),
      baseline[start:end], theta_normal, min_width = TRUE)
    return(res)
  },
  region[, 1],
  region[, 2],
  SIMPLIFY = FALSE
  )
  return(nest_list)
}

#' Detect breakpoints and infer copy numbers
#'
#' Infer candidate copy-number breakpoints from imputed read depths and use
#' the matching raw counts to calibrate gain and loss signals. Write
#' absolute copy-number and log2 read depth ratio profiles.
#'
#' @param counts_file Path to the raw counts TSV.
#' @param imputed_file Path to the imputed read-depth TSV. Both inputs must
#'   contain the same bin coordinates, and every imputed cell must occur in
#'   the raw matrix.
#' @param bin_size Positive integer bin width used to construct the matrices, in base pairs.
#' @param output_dir Directory for results.
#' @param normal_cells Optional path to a single-column TSV with a `cell_id`
#'   header. If `NULL`, identify normal reference cells automatically.
#' @param smooth_three Enable three-segment smoothing.
#' @param smooth_ends Enable chromosome-end smoothing.
#' @param max_cn Maximum candidate copy number.
#'
#' @return Invisibly, a named character vector containing the paths to the
#'   four result TSVs and the parameter file.
#' @export
detect <- function(counts_file, imputed_file, bin_size, output_dir, normal_cells = NULL,
                   smooth_three = FALSE, smooth_ends = FALSE, max_cn = 10L) {
  raw_file <- file_path_argument(counts_file, "counts_file")
  imputed_file <- file_path_argument(imputed_file, "imputed_file")
  output_dir <- file_path_argument(output_dir, "output_dir")
  if (!nzchar(trimws(output_dir))) {
    stop("The output directory must be specified.", call. = FALSE)
  }
  normal_file <- if (!is.null(normal_cells)) file_path_argument(normal_cells, "normal_cells")
  bin_size <- positive_integer(bin_size, "Bin size (bp)")
  max_cn <- positive_integer(max_cn, "max_cn")
  logical_argument(smooth_three, "smooth_three")
  logical_argument(smooth_ends, "smooth_ends")
  withr::local_preserve_seed()

  # Align inputs

  imputed_input <- read_count_tsv(imputed_file)
  raw_input <- read_count_tsv(raw_file, raw = TRUE)
  ref_info <- imputed_input$coords
  same_chromosome <- ref_info$chr[-1L] == ref_info$chr[-nrow(ref_info)]
  if (anyDuplicated(rle(ref_info$chr)$values) ||
    any(same_chromosome & ref_info$start[-1L] <= ref_info$end[-nrow(ref_info)])) {
    stop("The imputed TSV must list nonoverlapping bins in order within each chromosome.", call. = FALSE)
  }
  raw_bin_order <- match(imputed_input$bin_keys, raw_input$bin_keys)
  if (length(raw_bin_order) != length(raw_input$bin_keys) || anyNA(raw_bin_order)) {
    stop("The imputed and raw TSVs must contain the same bin coordinates.", call. = FALSE)
  }
  counts_impu <- imputed_input$values
  rawcounts <- as.matrix(raw_input$values[raw_bin_order, , drop = FALSE])
  storage.mode(rawcounts) <- "double"
  rownames(rawcounts) <- NULL
  rm(imputed_input, raw_input, raw_bin_order)
  missing_raw_cells <- setdiff(colnames(counts_impu), colnames(rawcounts))
  if (length(missing_raw_cells) > 0L) {
    stop("Imputed cell IDs missing from the raw TSV: ",
      paste(sQuote(utils::head(missing_raw_cells)), collapse = ", "), call. = FALSE)
  }

  # Prepare the output directory and run settings

  if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create the output directory: ", sQuote(output_dir), call. = FALSE)
  }
  if (file.access(output_dir, mode = 2L) != 0L) {
    stop("The output directory must be writable: ", sQuote(output_dir), call. = FALSE)
  }
  refine_seg_length <- 40000000 / bin_size
  message("Loaded ", nrow(ref_info), " bins and ", ncol(counts_impu),
    " imputed cells (bin size: ", bin_size, " bp).")
  message("Three-segment smoothing: ", if (smooth_three) "on" else "off",
    ". Chromosome-end smoothing: ", if (smooth_ends) "on" else "off", ".")

  # Normal-cell selection

  set.seed(123)
  if (is.null(normal_file)) {
    if (!requireNamespace("mixtools", quietly = TRUE)) {
      stop("Install mixtools for automatic normal-cell identification, or supply --normal-cells.",
        call. = FALSE)
    }
    diploid <- tryCatch(find_normalcells(counts_impu, seed = 123), error = function(e) {
      stop("Automatic normal-cell identification failed: ", conditionMessage(e),
        ". Supply a normal-cell list with --normal-cells.", call. = FALSE)
    })
    if (length(diploid) == 0L) {
      stop("Automatic identification selected no normal cells. Supply --normal-cells.", call. = FALSE)
    }
    normal_cell_source <- "automatic"
  } else {
    if (!nzchar(normal_file) || file.access(normal_file, mode = 4L) != 0L || dir.exists(normal_file)) {
      stop("The normal-cell TSV must be a readable file: ", sQuote(normal_file), call. = FALSE)
    }
    normals <- utils::read.delim(normal_file, header = TRUE, colClasses = "character",
      check.names = FALSE, row.names = NULL, quote = "", comment.char = "",
      na.strings = character(), fileEncoding = "UTF-8-BOM")
    if (!identical(names(normals), "cell_id")) {
      stop("The normal-cell TSV must have a single column named cell_id.", call. = FALSE)
    }
    diploid <- trimws(normals$cell_id)
    if (length(diploid) == 0L || anyNA(diploid) || any(!nzchar(diploid)) || anyDuplicated(diploid)) {
      stop("The normal-cell TSV must contain unique, nonempty cell IDs.", call. = FALSE)
    }
    missing_normals <- setdiff(diploid, colnames(counts_impu))
    if (length(missing_normals) > 0L) {
      stop("Normal cell IDs missing from the imputed TSV: ",
        paste(sQuote(utils::head(missing_normals)), collapse = ", "), call. = FALSE)
    }
    normal_cell_source <- "supplied"
  }
  message("Normal cells selected (", normal_cell_source, "): ", length(diploid), ".")

  # Construct baseline and calculate overdispersion

  diploid_impu <- counts_impu[, diploid, drop = FALSE]
  baseline <- rowMeans(diploid_impu)
  theta_bins <- baseline > 0
  if (sum(theta_bins) < 2L) {
    stop("At least two bins with positive diploid baseline are needed to estimate dispersion.",
      call. = FALSE)
  }
  n_diploid <- length(diploid)
  r_res <- rep(NA, n_diploid)
  for (i in seq_len(n_diploid)) {
    y <- diploid_impu[theta_bins, i]
    if (stats::var(y) == 0) {
      stop("Cannot estimate dispersion for normal cell ", sQuote(diploid[i]),
        " because its read depth is constant.", call. = FALSE)
    }
    res <- estimate_reference_dispersion(baseline[theta_bins], y, sf = 1, method = 2)
    r = res[1]
    r_res[i] <- r
  }
  theta <- 1 / stats::median(r_res)
  if (!is.finite(theta) || theta <= 0) {
    stop("The estimated dispersion must be positive and finite.", call. = FALSE)
  }
  message("Diploid baseline constructed")

  # Initial breakpoint scan and segmentation

  baseline[baseline == 0] <- 1
  Y <- counts_impu
  Y <- as.matrix(Y)
  storage.mode(Y) <- "double"
  n_bin <- nrow(Y)
  stbin_flag <- 1
  geno_intv <- c(1, n_bin)
  chr_level <- unique(ref_info$chr)
  all_poolcall <- list()
  for (chromosome_idx in seq_along(chr_level)) {
    chr <- chr_level[chromosome_idx]
    chr_bins <- which(ref_info$chr == chr)
    chr_mask <- chr_bins >= geno_intv[1] & chr_bins <= geno_intv[2]
    chr_global_idx <- sort(chr_bins[chr_mask])
    n_chr_bins <- length(chr_global_idx)
    message("Scanning ", chr, " (", chromosome_idx, "/", length(chr_level),
      ", ", n_chr_bins, " bins).")
    Y_chr <- Y[chr_global_idx, , drop = FALSE]
    baseline_chr <- baseline[chr_global_idx]
    geno_intv_chr <- c(1, n_chr_bins)
    cs_scan_chr <- detect_segments(Y_chr, geno_intv_chr, baseline_chr, theta,
      min_width = FALSE)
    init_calls <- cs_scan_chr$calls
    i <- cs_scan_chr$i
    j <- cs_scan_chr$j
    Z <- cs_scan_chr$Z
    orig_mat <- cbind(i, j, Z)
    max_ns <- 0
    if (!is.null(init_calls) && nrow(init_calls) > 1) {
      idx_long <- which(init_calls[, 2] - init_calls[, 1] > refine_seg_length)

      if (FALSE) {
        cur_regs <- init_calls[idx_long, c(1, 2), drop = FALSE]
        num_ns <- 0
        keep_going <- 1
        while (!all(keep_going == 0) && num_ns <= max_ns) {
          nest_res <- search_nested(Y_chr, baseline_chr, theta, cur_regs, threshold = 1)
          keep_going <- vapply(seq_along(nest_res), function(idx) {
            z <- nest_res[[idx]]
            if (is.list(z) && !is.null(z$is_nested)) {
              return(z$is_nested)
            } else {
              return(0)
            }
          }, numeric(1))
          reg_list <- vector(mode = "list", length = length(keep_going))
          for (idx in seq_along(keep_going)) {
            if (keep_going[idx]) {
              if (!is.null(nest_res[[idx]]$calls)) {
                reg_list[[idx]] <- nest_res[[idx]]$calls[, c(1, 2), drop = FALSE]
              } else {
                reg_list[[idx]] <- matrix(cur_regs[idx, ], nrow = 1)
              }
            } else {
              reg_list[[idx]] <- matrix(cur_regs[idx, ], nrow = 1)
            }
          }
          new_regs <- do.call(rbind, reg_list)
          num_ns <- num_ns + 1
          cur_regs <- new_regs
        }
        new_mat <- rbind(new_regs[, 1:2, drop = FALSE],
          init_calls[which(init_calls[, 2] - init_calls[, 1] <= refine_seg_length), c(1:2), drop = FALSE])
      }
      else {
        cur_regs <- init_calls[, c(1, 2), drop = FALSE]
        num_ns <- 1
        new_mat <- init_calls[, c(1, 2), drop = FALSE]
      }
      new_Z <- rep(NA, nrow(new_mat))
      for (k in seq_len(nrow(new_mat))) {
        idx <- which(orig_mat[, 1] == new_mat[k, 1] &
          orig_mat[, 2] == new_mat[k, 2])
        if (length(idx) > 0) {
          new_Z[k] <- orig_mat[idx, 3]
        }
      }
      keep <- !is.na(new_Z)
      if (any(keep)) {
        refined_calls <- cbind(new_mat[keep, , drop = FALSE], new_Z[keep])
        ord <- order(refined_calls[, 3])
        refined_calls <- refined_calls[ord, , drop = FALSE]
        refined_calls <- refined_calls[refined_calls[, 3] < 0, , drop = FALSE]
        refined_calls <- round(refined_calls, digits = 3)
      } else {
        refined_calls <- matrix(data = c(geno_intv_chr, 0), nrow = 1, ncol = 3, byrow = TRUE)
      }
    } else {
      refined_calls <- matrix(data = c(geno_intv_chr, 0),
        nrow = 1, ncol = 3, byrow = TRUE)
    }
    kappa1 <- 1.0; kappa2 <- 1.5
    model_loglik <- rep(NA, times = nrow(refined_calls))
    model_mbic <- rep(NA, times = nrow(refined_calls))
    for (s in seq_len(nrow(refined_calls))) {
      bps <- sort(unique(c(as.vector(refined_calls[seq_len(s), c(1:2), drop = FALSE]), 1, nrow(Y_chr))))
      bps_num <- length(bps) - 2
      if (bps_num > 0) {
        seg_mean <- matrix(data = NA, nrow = bps_num + 1, ncol = ncol(Y_chr))
        cn_ratio <- matrix(data = NA, nrow = bps_num + 1, ncol = ncol(Y_chr))
        seg_mean[1, ] <- round(colMeans(Y_chr[1:bps[2], , drop = FALSE]))
        cn_ratio[1, ] <- round(2 * apply(Y_chr[1:bps[2], , drop = FALSE], 2, sum) /
          sum(baseline_chr[1:bps[2]]))
        for (r in seq_len(bps_num)) {
          seg_mean[r + 1, ] <- round(colMeans(Y_chr[(bps[r + 1] + 1):(bps[r + 2]), , drop = FALSE]))
          cn_ratio[r + 1, ] <- round(2 * apply(Y_chr[(bps[r + 1] + 1):(bps[r + 2]), , drop = FALSE], 2, sum) /
            sum(baseline_chr[(bps[r + 1] + 1):(bps[r + 2])]))
        }

        status_change <- apply(cn_ratio, 2, diff)
        status_change[status_change != 0] = 1
        total_carriers <- sum(status_change)
        carrier_freq <- total_carriers / (bps_num * ncol(Y_chr))
        seg_delta <- apply(seg_mean, 2, diff)
        seg_delta <- seg_delta * status_change
        if (is.null(dim(seg_delta))) {
          seg_delta <- matrix(data = seg_delta, ncol = ncol(Y_chr), nrow = 1)
        }
        seg_delta_max <- pmax(rowSums(seg_delta^2), 1)
        s_mat <- cbind(refined_calls[seq_len(s), 1, drop = FALSE], refined_calls[seq_len(s), 2, drop = FALSE])
        s_calls <- adjust_reg_ranges(s_mat, geno_intv_chr, singlegap = FALSE)
        lratio_r <- matrix(data = NA, nrow = nrow(s_calls), ncol = ncol(Y_chr))

        for (r in seq_len(nrow(s_calls))) {
          r_samp_sum <- colSums(Y_chr[s_calls[r, 1]:s_calls[r, 2], , drop = FALSE])
          r_norm_sum <- sum(baseline_chr[s_calls[r, 1]:s_calls[r, 2]])
          mu_h0 <- rep(r_norm_sum, length(r_samp_sum))
          r_ratio <- round(2 * (r_samp_sum / r_norm_sum))
          mu_h1 <- (r_ratio / 2) * r_norm_sum
          lratio_r_h0 <- calc_loglik_vectorized(theta, mu_h0, r_samp_sum, sf = 1)
          lratio_r_h1 <- calc_loglik_vectorized(theta, mu_h1, r_samp_sum, sf = 1)
          lratio_r[r, ] <- lratio_r_h1 - lratio_r_h0
          lratio_r[which(is.na(lratio_r))] <- 0
          lratio_r[which(is.infinite(lratio_r))] <- 0
        }
        model_loglik[s] <- -sum(lratio_r)

        # Modified BIC for the candidate segmentation
        term1 <- model_loglik[s]
        if (total_carriers == 0 || model_loglik[s] <= 0) {
          term2 <- -10 * bps_num
        } else {
          term2 <- -total_carriers / 2 * abs(log(2 * model_loglik[s] / total_carriers))
        }
        if (bps_num == 0 || bps_num >= nrow(Y_chr)) {
          term3 <- 0
        } else {
          term3 <- -(lgamma(bps_num + 1) + lgamma(nrow(Y_chr) - bps_num + 1) - lgamma(nrow(Y_chr) + 1)) * 0.5
        }
        term4 <- -total_carriers / 4
        term5 <- -0.5 * sum(log(pmax(seg_delta_max, 1e-10)))
        term6 <- -bps_num * (kappa1 - kappa2) * 0.05
        carrier_freq_final <- pmin(pmax(carrier_freq, 1e-6), 1 - 1e-6)
        term7 <- total_carriers * log(carrier_freq_final) + (ncol(Y_chr) * bps_num - total_carriers) * log(1 - carrier_freq_final)
        model_mbic[s] <- term1 + 1 * (term2 + term3 + term4 + term5 + term6 + term7)
      } else {
        model_mbic[s] <- 0
      }
    }
    model_mbic <- round(model_mbic, digits = 3)
    best_model_idx <- which.max(model_mbic)
    seg <- cbind(refined_calls, model_mbic)
    final_calls <- seg[1:best_model_idx, , drop = FALSE]
    final_calls <- deal_boundaries(final_calls[, 1:2, drop = FALSE], orig_mat, geno_intv_chr)
    poolcall_chr <- adjust_reg_ranges(final_calls[, 1:2, drop = FALSE], geno_intv_chr, singlegap = TRUE)

    poolcall_global <- poolcall_chr
    poolcall_global[, 1] <- chr_global_idx[poolcall_chr[, 1]]
    poolcall_global[, 2] <- chr_global_idx[poolcall_chr[, 2]]
    colnames(poolcall_global) <- c('st', 'end')
    all_poolcall[[chr]] <- poolcall_global
  }

  # Combine chromosome-level segmentations

  poolcall <- do.call(rbind, all_poolcall)
  poolcall <- poolcall[order(poolcall[, 1]), , drop = FALSE]
  colnames(poolcall) <- c("st", "end")
  rownames(poolcall) <- NULL
  poolcall_raw <- poolcall
  message("Initial segmentation complete: ", nrow(poolcall_raw), " segments.")

  # Estimate global noise for copy-number calibration

  bin_logratio_mat <- log2(sweep(pmax(Y, 0.001), MARGIN = 1, STATS = baseline, FUN = "/"))
  dimnames(bin_logratio_mat) <- dimnames(Y)
  seg_logratio_current <- t(
    vapply(
      seq_len(nrow(poolcall_raw)),
      function(i) {
        st_bin <- as.integer(poolcall_raw[i, "st"])
        ed_bin <- as.integer(poolcall_raw[i, "end"])
        apply(
          bin_logratio_mat[st_bin:ed_bin, , drop = FALSE],
          MARGIN = 2,
          FUN = stats::median,
          na.rm = TRUE
        )
      },
      FUN.VALUE = numeric(ncol(Y))
    )
  )
  colnames(seg_logratio_current) <- colnames(Y)
  rownames(seg_logratio_current) <- paste0(poolcall_raw[, "st"], "_", poolcall_raw[, "end"])
  bin_logratio_resid <- matrix(
    NA_real_,
    nrow = nrow(bin_logratio_mat),
    ncol = ncol(bin_logratio_mat),
    dimnames = dimnames(bin_logratio_mat)
  )
  for (i in seq_len(nrow(poolcall_raw))) {
    st_bin <- as.integer(poolcall_raw[i, "st"])
    ed_bin <- as.integer(poolcall_raw[i, "end"])
    idx_bin <- seq.int(st_bin, ed_bin)
    bin_logratio_resid[idx_bin, ] <- sweep(
      bin_logratio_mat[idx_bin, , drop = FALSE],
      MARGIN = 2,
      STATS = seg_logratio_current[i, ],
      FUN = "-"
    )
  }

  min_noise_bins <- 100L
  seg_len <- (poolcall_raw[, "end"] - poolcall_raw[, "st"] + 1L)
  long_seg <- which(seg_len >= min_noise_bins)
  if (length(long_seg) == 0L) {
    stop("Noise estimation for copy-number calibration requires at least one segment with ",
      min_noise_bins, " bins.", call. = FALSE)
  }
  long_seg_inner_bins <- lapply(
    long_seg,
    function(i) {
      st_bin <- as.integer(poolcall_raw[i, "st"])
      ed_bin <- as.integer(poolcall_raw[i, "end"])
      seq.int(st_bin + 1L, ed_bin - 1L)
    }
  )
  long_bin_idx <- unlist(long_seg_inner_bins, use.names = FALSE)
  long_resid <- bin_logratio_resid[long_bin_idx, , drop = FALSE]
  noise_sd <- apply(
    long_resid,
    MARGIN = 2,
    FUN = function(z) {
      z <- z[is.finite(z)]
      if (length(z) == 0L) {
        return(NA_real_)
      }
      stats::mad(z, center = stats::median(z), constant = 1.4826, na.rm = TRUE)
    }
  )
  names(noise_sd) <- colnames(Y)
  # Apply a lower bound to cell-level noise estimates.
  noise_sd <- pmax(noise_sd, 0.05)

  global_noise <- stats::median(noise_sd, na.rm = TRUE)

  # Set shared thresholds when either smoothing step is enabled.
  smoothing_enabled <- smooth_three || smooth_ends
  if (smoothing_enabled) {
    similar_cut <- global_noise
    strong_cut <- 3 * global_noise
    n_cells <- ncol(seg_logratio_current)
    chr_vec <- as.character(ref_info$chr)
  }

  # Optional three-segment smoothing

  if (smooth_three) {
    max_short_bins <- 40L
    max_strong_cells_similarity <- ceiling(0.1 * n_cells)
    min_support_cells_B <- ceiling(0.1 * n_cells)
    boundary_median_cut <- 2 * global_noise
    min_boundary_support_cells <- ceiling(0.1 * n_cells)
    segment_chr <- chr_vec[as.integer(poolcall_raw[, "st"])]
    smooth_list <- list()
    merge_log <- list()
    for (cc in unique(segment_chr)) {
      chr_idx <- which(segment_chr == cc)
      chr_idx <- chr_idx[order(poolcall_raw[chr_idx, "st"])]
      z <- poolcall_raw[chr_idx, c("st", "end"), drop = FALSE]
      # Use the segment signals in the same order as z.
      seg_signal <- seg_logratio_current[chr_idx, , drop = FALSE]
      iteration <- 0L
      repeat {
        m <- nrow(z)
        if (m < 3L) break
        candidates <- list()
        for (i in seq.int(2L, m - 1L)) {
          A <- i - 1L
          B <- i
          C <- i + 1L
          b_len <- (z[B, "end"] - z[B, "st"] + 1L)
          if (b_len > max_short_bins) next
          # Require contiguous segments within the chromosome.
          if (
            z[A, "end"] + 1L != z[B, "st"] || z[B, "end"] + 1L != z[C, "st"]
          ) {
            next
          }
          signal_A <- seg_signal[A, ]
          signal_B <- seg_signal[B, ]
          signal_C <- seg_signal[C, ]
          diff_AB <- abs(signal_A - signal_B)
          diff_BC <- abs(signal_B - signal_C)
          diff_AC <- abs(signal_A - signal_C)
          median_AB <- stats::median(diff_AB, na.rm = TRUE)
          median_BC <- stats::median(diff_BC, na.rm = TRUE)
          median_AC <- stats::median(diff_AC, na.rm = TRUE)
          strong_AB <- sum(is.finite(diff_AB) & diff_AB > strong_cut)
          strong_BC <- sum(is.finite(diff_BC) & diff_BC > strong_cut)
          strong_AC <- sum(is.finite(diff_AC) & diff_AC > strong_cut)
          similar_AC <- (
            is.finite(median_AC) && median_AC <= similar_cut &&
              strong_AC < max_strong_cells_similarity
          )
          # Check for consistent cellular support for a gain or loss in B.
          support_gain <- (signal_B - signal_A > strong_cut & signal_B - signal_C > strong_cut)
          support_loss <- (signal_A - signal_B > strong_cut & signal_C - signal_B > strong_cut)
          n_gain <- sum(support_gain, na.rm = TRUE)
          n_loss <- sum(support_loss, na.rm = TRUE)
          n_support_B <- max(n_gain, n_loss)
          # When the flanks are similar, preserve B if its signal is supported.
          if (similar_AC) {
            if (n_support_B < min_support_cells_B) {
              candidates[[length(candidates) + 1L]] <- list(
                action = "merge_ABC",
                a = A,
                b = C,
                middle_st = z[B, "st"],
                middle_end = z[B, "end"],
                middle_bins = b_len,
                support = n_support_B,
                distance = stats::median((diff_AB + diff_BC) / 2, na.rm = TRUE),
                median_AB = median_AB,
                median_BC = median_BC,
                median_AC = median_AC,
                strong_AB = strong_AB,
                strong_BC = strong_BC,
                strong_AC = strong_AC,
                n_gain = n_gain,
                n_loss = n_loss
              )
            }
            next
          }
          # When the flanks differ, consider merging B across a weak boundary.
          weak_AB <- (
            is.finite(median_AB) && median_AB <= boundary_median_cut &&
              strong_AB < min_boundary_support_cells
          )
          weak_BC <- (
            is.finite(median_BC) && median_BC <= boundary_median_cut &&
              strong_BC < min_boundary_support_cells
          )
          merge_left <- FALSE
          merge_right <- FALSE
          if (weak_AB && !weak_BC) {
            merge_left <- TRUE
          } else if (!weak_AB && weak_BC) {
            merge_right <- TRUE
          } else if (weak_AB && weak_BC) {
            if (median_AB < median_BC) {
              merge_left <- TRUE
            } else if (median_BC < median_AB) {
              merge_right <- TRUE
            } else if (strong_AB <= strong_BC) {
              # Break a contrast tie using the number of cells with strong differences.
              merge_left <- TRUE
            } else {
              merge_right <- TRUE
            }
          }
          if (merge_left) {
            candidates[[length(candidates) + 1L]] <- list(
              action = "merge_AB",
              a = A,
              b = B,
              middle_st = z[B, "st"],
              middle_end = z[B, "end"],
              middle_bins = b_len,
              support = strong_AB,
              distance = median_AB,
              median_AB = median_AB,
              median_BC = median_BC,
              median_AC = median_AC,
              strong_AB = strong_AB,
              strong_BC = strong_BC,
              strong_AC = strong_AC,
              n_gain = n_gain,
              n_loss = n_loss
            )
          } else if (merge_right) {
            candidates[[length(candidates) + 1L]] <- list(
              action = "merge_BC",
              a = B,
              b = C,
              middle_st = z[B, "st"],
              middle_end = z[B, "end"],
              middle_bins = b_len,
              support = strong_BC,
              distance = median_BC,
              median_AB = median_AB,
              median_BC = median_BC,
              median_AC = median_AC,
              strong_AB = strong_AB,
              strong_BC = strong_BC,
              strong_AC = strong_AC,
              n_gain = n_gain,
              n_loss = n_loss
            )
          }
        }
        if (length(candidates) == 0L) break
        # Prioritize less cellular support, then lower contrast.
        candidate_support <- vapply(candidates, function(x) x$support, numeric(1))
        candidate_distance <- vapply(candidates, function(x) x$distance, numeric(1))
        best_idx <- order(candidate_support, candidate_distance, na.last = TRUE)[1L]
        best <- candidates[[best_idx]]
        a <- best$a
        b <- best$b
        merged_st <- as.integer(z[a, "st"])
        merged_end <- as.integer(z[b, "end"])
        iteration <- iteration + 1L
        merge_log[[length(merge_log) + 1L]] <- data.frame(
          chr = cc,
          iteration = iteration,
          action = best$action,
          st = merged_st,
          end = merged_end,
          middle_st = best$middle_st,
          middle_end = best$middle_end,
          middle_bins = best$middle_bins,
          support_cells = best$support,
          gain_support = best$n_gain,
          loss_support = best$n_loss,
          median_distance = best$distance,
          median_AB = best$median_AB,
          median_BC = best$median_BC,
          median_AC = best$median_AC,
          strong_AB = best$strong_AB,
          strong_BC = best$strong_BC,
          strong_AC = best$strong_AC
        )
        z[a, "end"] <- merged_end
        # Recalculate the merged signal from the bin-level log ratios.
        seg_signal[a, ] <- apply(
          bin_logratio_mat[merged_st:merged_end, , drop = FALSE],
          MARGIN = 2,
          FUN = stats::median,
          na.rm = TRUE
        )
        remove_idx <- seq.int(a + 1L, b)
        z <- z[-remove_idx, , drop = FALSE]
        seg_signal <- seg_signal[-remove_idx, , drop = FALSE]
      }
      smooth_list[[cc]] <- z
    }
    poolcall_three_smooth <- do.call(rbind, smooth_list)
    colnames(poolcall_three_smooth) <- c("st", "end")
    rownames(poolcall_three_smooth) <- NULL
    if (length(merge_log) > 0L) {
      merge_log <- do.call(rbind, merge_log)
      rownames(merge_log) <- NULL
    } else {
      merge_log <- data.frame()
    }
    message("Three-segment smoothing complete: ", nrow(poolcall_raw), " -> ",
      nrow(poolcall_three_smooth), " segments.")
    poolcall <- poolcall_three_smooth
  } else {
    poolcall_three_smooth <- poolcall
    merge_log <- data.frame()
    message("Three-segment smoothing skipped. Use --smooth-three to enable it.")
  }

  # Optional chromosome-end smoothing

  if (smooth_ends) {
    max_edge_bins <- 40L
    max_strong_cells_edge <- ceiling(0.86 * n_cells)
    min_support_cells_edge <- ceiling(0.86 * n_cells)
    edge_segment_chr <- chr_vec[as.integer(poolcall[, "st"])]
    edge_smooth_list <- list()
    edge_merge_log <- list()
    for (cc in unique(edge_segment_chr)) {
      chr_idx <- which(edge_segment_chr == cc)
      chr_idx <- chr_idx[order(poolcall[chr_idx, "st"])]
      z <- poolcall[chr_idx, c("st", "end"), drop = FALSE]
      iteration <- 0L
      # Compute each segment's median log ratio per cell.
      seg_signal <- t(
        vapply(
          seq_len(nrow(z)),
          function(r) {
            st_bin <- as.integer(z[r, "st"])
            ed_bin <- as.integer(z[r, "end"])
            apply(
              bin_logratio_mat[st_bin:ed_bin, , drop = FALSE],
              MARGIN = 2,
              FUN = stats::median,
              na.rm = TRUE
            )
          },
          FUN.VALUE = numeric(ncol(bin_logratio_mat))
        )
      )
      colnames(seg_signal) <- colnames(bin_logratio_mat)
      repeat {
        m <- nrow(z)
        if (m < 2L) break
        candidates <- list()
        for (side in c("left", "right")) {
          if (side == "left") {
            E <- 1L
            N <- 2L
            a <- 1L
            b <- 2L
            action <- "merge_left_edge"
          } else {
            E <- m
            N <- m - 1L
            a <- m - 1L
            b <- m
            action <- "merge_right_edge"
          }
          edge_len <- (z[E, "end"] - z[E, "st"] + 1L)
          if (edge_len > max_edge_bins) next
          if (z[a, "end"] + 1L != z[b, "st"]) next
          signal_E <- seg_signal[E, ]
          signal_N <- seg_signal[N, ]
          diff_EN <- abs(signal_E - signal_N)
          median_EN <- stats::median(diff_EN, na.rm = TRUE)
          strong_EN <- sum(is.finite(diff_EN) & diff_EN > strong_cut)
          similar_EN <- (
            is.finite(median_EN) && median_EN <= similar_cut && strong_EN < max_strong_cells_edge
          )
          # Count cells supporting a gain or loss at the chromosome end.
          support_gain <- (signal_E - signal_N > strong_cut)
          support_loss <- (signal_N - signal_E > strong_cut)
          n_gain <- sum(support_gain, na.rm = TRUE)
          n_loss <- sum(support_loss, na.rm = TRUE)
          n_support_edge <- max(n_gain, n_loss)
          if (similar_EN) {
            merge_allowed <- TRUE
            merge_reason <- "similar_to_neighbor"
          } else if (
            n_support_edge < min_support_cells_edge
          ) {
            # Allow merging when directional support is below the threshold.
            merge_allowed <- TRUE
            merge_reason <- "insufficient_directional_support"
          } else {
            merge_allowed <- FALSE
            merge_reason <- "protected_edge"
          }
          if (!merge_allowed) next
          candidates[[length(candidates) + 1L]] <- list(
            action = action,
            reason = merge_reason,
            a = a,
            b = b,
            edge_st = z[E, "st"],
            edge_end = z[E, "end"],
            edge_bins = edge_len,
            neighbor_st = z[N, "st"],
            neighbor_end = z[N, "end"],
            support = n_support_edge,
            strong_cells = strong_EN,
            n_gain = n_gain,
            n_loss = n_loss,
            distance = median_EN
          )
        }
        if (length(candidates) == 0L) break
        # Prioritize less directional support, then lower contrast.
        candidate_support <- vapply(candidates, function(x) x$support, numeric(1))
        candidate_distance <- vapply(candidates, function(x) x$distance, numeric(1))
        best_idx <- order(candidate_support, candidate_distance, na.last = TRUE)[1L]
        best <- candidates[[best_idx]]
        a <- best$a
        b <- best$b
        merged_st <- as.integer(z[a, "st"])
        merged_end <- as.integer(z[b, "end"])
        iteration <- iteration + 1L
        edge_merge_log[[length(edge_merge_log) + 1L]] <- data.frame(
          chr = cc,
          iteration = iteration,
          action = best$action,
          reason = best$reason,
          merged_st = merged_st,
          merged_end = merged_end,
          edge_st = best$edge_st,
          edge_end = best$edge_end,
          edge_bins = best$edge_bins,
          neighbor_st = best$neighbor_st,
          neighbor_end = best$neighbor_end,
          support_cells = best$support,
          strong_cells = best$strong_cells,
          gain_support = best$n_gain,
          loss_support = best$n_loss,
          median_distance = best$distance
        )
        z[a, "end"] <- merged_end
        # Recalculate the merged signal from the bin-level log ratios.
        seg_signal[a, ] <- apply(
          bin_logratio_mat[merged_st:merged_end, , drop = FALSE],
          MARGIN = 2,
          FUN = stats::median,
          na.rm = TRUE
        )
        z <- z[-b, , drop = FALSE]
        seg_signal <- seg_signal[-b, , drop = FALSE]
      }
      edge_smooth_list[[cc]] <- z
    }
    poolcall_edge_smooth <- do.call(rbind, edge_smooth_list)
    poolcall_edge_smooth <- poolcall_edge_smooth[order(poolcall_edge_smooth[, "st"]), , drop = FALSE]
    colnames(poolcall_edge_smooth) <- c("st", "end")
    rownames(poolcall_edge_smooth) <- NULL
    if (length(edge_merge_log) > 0L) {
      edge_merge_log <- do.call(rbind, edge_merge_log)
      rownames(edge_merge_log) <- NULL
    } else {
      edge_merge_log <- data.frame()
    }
    message("Chromosome-end smoothing complete: ", nrow(poolcall), " -> ",
      nrow(poolcall_edge_smooth), " segments.")
    poolcall <- poolcall_edge_smooth
  } else {
    poolcall_edge_smooth <- poolcall
    edge_merge_log <- data.frame()
    message("Chromosome-end smoothing skipped. Use --smooth-ends to enable it.")
  }

  # Calibrate read-depth shifts for gains and losses
  message("Calibrating read-depth ratios for gains and losses.")
  Y_impu <- as.matrix(Y)
  storage.mode(Y_impu) <- "double"
  baseline_impu <- as.numeric(baseline[seq_len(nrow(Y_impu))])
  impu_cells <- colnames(Y_impu)
  Y_raw <- rawcounts[, impu_cells, drop = FALSE]
  used_bins <- sort(
    unique(
      unlist(
        lapply(
          seq_len(nrow(poolcall)),
          function(i) {
            seq.int(as.integer(poolcall[i, "st"]), as.integer(poolcall[i, "end"]))
          }
        ),
        use.names = FALSE
      )
    )
  )
  sf_raw_all <- calc_sf(rawcounts[used_bins, , drop = FALSE])$sf
  sf_raw <- sf_raw_all[impu_cells]
  if (any(!is.finite(sf_raw) | sf_raw <= 0)) {
    stop("Each imputed cell must have positive raw counts in the bins used for CN inference.",
      call. = FALSE)
  }
  diploid_raw_normalized <- sweep(
    rawcounts[, diploid, drop = FALSE],
    MARGIN = 2,
    STATS = sf_raw_all[diploid],
    FUN = "/"
  )
  baseline_raw <- rowMeans(diploid_raw_normalized, na.rm = TRUE)
  # Compute raw and imputed segment ratios for each cell.
  n_segments <- nrow(poolcall)
  n_cells <- ncol(Y_impu)
  seg_ratio_raw <- matrix(
    NA_real_,
    nrow = n_segments,
    ncol = n_cells,
    dimnames = list(NULL, impu_cells)
  )
  seg_ratio_impu <- matrix(
    NA_real_,
    nrow = n_segments,
    ncol = n_cells,
    dimnames = list(NULL, impu_cells)
  )
  segment_bins <- integer(n_segments)
  for (i in seq_len(n_segments)) {
    st_bin <- as.integer(poolcall[i, "st"])
    ed_bin <- as.integer(poolcall[i, "end"])
    idx_bin <- seq.int(st_bin, ed_bin)
    segment_bins[i] <- length(idx_bin)
    obs_raw <- colSums(Y_raw[idx_bin, , drop = FALSE])
    obs_impu <- colSums(Y_impu[idx_bin, , drop = FALSE])
    norm_raw <- sum(baseline_raw[idx_bin], na.rm = TRUE)
    norm_impu <- sum(baseline_impu[idx_bin], na.rm = TRUE)
    seg_ratio_raw[i, ] <- obs_raw / (sf_raw * norm_raw)
    seg_ratio_impu[i, ] <- obs_impu / norm_impu
  }
  ratio_pair <- data.frame(
    segment = rep(seq_len(n_segments), times = n_cells),
    cell = rep(impu_cells, each = n_segments),
    n_bins = rep(segment_bins, times = n_cells),
    ratio_raw = as.vector(seg_ratio_raw),
    ratio_impu = as.vector(seg_ratio_impu),
    stringsAsFactors = FALSE
  )
  ratio_pair$delta_raw <- (ratio_pair$ratio_raw - 1)
  ratio_pair$delta_impu <- (ratio_pair$ratio_impu - 1)
  ratio_pair$logratio_raw <- log2(pmax(ratio_pair$ratio_raw, 0.001))
  ratio_pair <- ratio_pair[
    is.finite(ratio_pair$delta_raw) & is.finite(ratio_pair$delta_impu) &
      is.finite(ratio_pair$logratio_raw),
    ,
    drop = FALSE
  ]
  # Select strong raw signals with concordant imputed shifts.
  shrink_cut <- 3 * global_noise
  gain_data <- ratio_pair[
    ratio_pair$logratio_raw > shrink_cut & ratio_pair$delta_impu > 0,
    ,
    drop = FALSE
  ]
  loss_data <- ratio_pair[
    ratio_pair$logratio_raw < -shrink_cut & ratio_pair$delta_impu < 0,
    ,
    drop = FALSE
  ]
  if (nrow(gain_data) < 20L) {
    stop("\u7528\u4e8e\u4f30\u8ba1gain\u6536\u7f29\u56e0\u5b50\u7684\u5f3a\u4fe1\u53f7\u70b9\u4e0d\u8db3")
  }
  if (nrow(loss_data) < 20L) {
    stop("\u7528\u4e8e\u4f30\u8ba1loss\u6536\u7f29\u56e0\u5b50\u7684\u5f3a\u4fe1\u53f7\u70b9\u4e0d\u8db3")
  }
  # Give each cell equal total weight in the regression.
  gain_points_per_cell <- table(gain_data$cell)
  loss_points_per_cell <- table(loss_data$cell)
  gain_data$cell_weight <- 1 / as.numeric(gain_points_per_cell[gain_data$cell])
  loss_data$cell_weight <- 1 / as.numeric(loss_points_per_cell[loss_data$cell])
  gain_data$cell_weight <- (gain_data$cell_weight / mean(gain_data$cell_weight))
  loss_data$cell_weight <- (loss_data$cell_weight / mean(loss_data$cell_weight))
  # Fit separate Huber regressions through the origin.
  fit_gain_final <- MASS::rlm(
    delta_impu ~ 0 + delta_raw,
    data = gain_data,
    weights = gain_data$cell_weight,
    wt.method = "case",
    psi = MASS::psi.huber,
    maxit = 100
  )
  fit_loss_final <- MASS::rlm(
    delta_impu ~ 0 + delta_raw,
    data = loss_data,
    weights = loss_data$cell_weight,
    wt.method = "case",
    psi = MASS::psi.huber,
    maxit = 100
  )
  shrink_gain_final <- unname(stats::coef(fit_gain_final)[["delta_raw"]])
  shrink_loss_final <- unname(stats::coef(fit_loss_final)[["delta_raw"]])
  shrink_summary <- data.frame(
    direction = c("gain", "loss"),
    n_points = c(nrow(gain_data), nrow(loss_data)),
    n_cells = c(length(unique(gain_data$cell)), length(unique(loss_data$cell))),
    shrink_factor = c(shrink_gain_final, shrink_loss_final)
  )
  message("Calibration slopes: gain ", signif(shrink_gain_final, 4), ", loss ",
    signif(shrink_loss_final, 4), ".")
  # Initialize matrices
  aneuploid <- colnames(Y_impu)
  bin_logratio_seg <- matrix(
    NA_real_,
    nrow = nrow(Y_impu),
    ncol = ncol(Y_impu),
    dimnames = list(rownames(Y_impu), aneuploid)
  )

  bin_cn_seg <- matrix(
    NA_integer_,
    nrow = nrow(Y_impu),
    ncol = ncol(Y_impu),
    dimnames = list(rownames(Y_impu), aneuploid)
  )

  seg_cn_values <- matrix(
    NA_integer_,
    nrow = nrow(poolcall),
    ncol = ncol(Y_impu),
    dimnames = list(NULL, aneuploid)
  )

  seg_logratio_mat <- matrix(
    NA_real_,
    nrow = nrow(poolcall),
    ncol = ncol(Y_impu),
    dimnames = list(NULL, aneuploid)
  )

  # Calibrate the expected ratios for candidate CN states

  cn_candidates <- seq_len(max_cn)
  candidate_shrink <- ifelse(
    cn_candidates > 2,
    shrink_gain_final,
    ifelse(cn_candidates < 2, shrink_loss_final, 1)
  )
  candidate_ratio <- 1 + (cn_candidates / 2 - 1) * candidate_shrink

  # Assign integer CN

  message("Inferring integer copy numbers for ", nrow(poolcall), " segments across ",
    ncol(Y_impu), " cells.")
  for (i in seq_len(nrow(poolcall))) {
    st_bin <- as.integer(poolcall[i, "st"])
    ed_bin <- as.integer(poolcall[i, "end"])
    current_segment_length <- ed_bin - st_bin + 1L
    obs_seg_sums <- colSums(Y_impu[st_bin:ed_bin, , drop = FALSE])
    norm_seg_sums <- sum(baseline_impu[st_bin:ed_bin])
    lik_matrix <- matrix(
      Inf,
      nrow = ncol(Y_impu),
      ncol = length(cn_candidates),
      dimnames = list(aneuploid, paste0("CN_", cn_candidates))
    )
    for (idx in seq_along(cn_candidates)) {
      mu_h_cn <- (candidate_ratio[idx] * norm_seg_sums)
      nll <- calc_loglik_vectorized(k = theta, mu = mu_h_cn, y = obs_seg_sums, sf = 1, method = 2)
      # Exclude invalid likelihoods from the minimum search.
      nll[!is.finite(nll)] <- Inf
      lik_matrix[, idx] <- nll
    }
    best_cn_idx <- apply(
      lik_matrix,
      MARGIN = 1,
      FUN = function(x) {
        if (!any(is.finite(x))) {
          return(NA_integer_)
        }
        which.min(x)
      }
    )
    seg_cn <- rep(NA_integer_, ncol(Y_impu))
    valid_cn <- !is.na(best_cn_idx)
    seg_cn[valid_cn] <- cn_candidates[best_cn_idx[valid_cn]]
    seg_ratio <- obs_seg_sums / norm_seg_sums
    seg_logratio <- log2(pmax(seg_ratio, 0.001))
    bin_logratio_seg[st_bin:ed_bin, ] <- matrix(
      rep(seg_logratio, each = current_segment_length),
      nrow = current_segment_length,
      ncol = ncol(Y_impu)
    )
    bin_cn_seg[st_bin:ed_bin, ] <- matrix(
      rep(seg_cn, each = current_segment_length),
      nrow = current_segment_length,
      ncol = ncol(Y_impu)
    )
    seg_cn_values[i, ] <- seg_cn
    seg_logratio_mat[i, ] <- seg_logratio
  }

  # Record smoothing settings

  smoothing_parameters <- list(
    three_enabled = smooth_three,
    ends_enabled = smooth_ends,
    min_noise_bins = min_noise_bins,
    noise_floor = 0.05,
    global_noise = global_noise,
    max_short_bins = if (smooth_three) max_short_bins else NA_integer_,
    similar_cut = if (smoothing_enabled) similar_cut else NA_real_,
    strong_cut = if (smoothing_enabled) strong_cut else NA_real_,
    max_strong_cells_similarity =
      if (smooth_three) max_strong_cells_similarity else NA_real_,
    min_support_cells_B =
      if (smooth_three) min_support_cells_B else NA_real_,
    boundary_median_cut =
      if (smooth_three) boundary_median_cut else NA_real_,
    min_boundary_support_cells =
      if (smooth_three) min_boundary_support_cells else NA_real_,
    max_edge_bins = if (smooth_ends) max_edge_bins else NA_integer_,
    max_strong_cells_edge =
      if (smooth_ends) max_strong_cells_edge else NA_real_,
    min_support_cells_edge =
      if (smooth_ends) min_support_cells_edge else NA_real_
  )

  # Record CN inference settings

  cn_parameters <- list(
    distribution = "NB2",
    likelihood_method = 2L,
    theta = theta,
    theta_scope = "global",
    imputation_sf = 1,
    cn_candidates = cn_candidates,
    shrink_noise_multiplier = 3,
    shrink_cut = 3 * global_noise,
    shrink_gain = shrink_gain_final,
    shrink_loss = shrink_loss_final,
    expected_imputed_ratio = stats::setNames(candidate_ratio, paste0("CN_", cn_candidates)),
    likelihood_direction =
      "negative log-likelihood; smaller is better",
    invalid_likelihood =
      "Inf"
  )

  # Prepare bin and segment coordinates for export

  start_bin <- as.integer(poolcall[, "st"])
  end_bin <- as.integer(poolcall[, "end"])
  segment_coords <- data.frame(
    chr = ref_info$chr[start_bin],
    start = ref_info$start[start_bin],
    end = ref_info$end[end_bin],
    start_bin = start_bin,
    end_bin = end_bin
  )
  # Keep cell IDs intact if they match a segment-coordinate column name.
  names(segment_coords) <- utils::tail(make.unique(c(aneuploid, names(segment_coords))), ncol(segment_coords))

  result_matrices <- list(
    bin_cn_mat = bin_cn_seg,
    seg_cn_mat = seg_cn_values,
    seg_logratio_mat = seg_logratio_mat,
    bin_logratio_mat = bin_logratio_seg
  )
  parameters <- list(
    bin_size = bin_size,
    refine_seg_length = refine_seg_length,
    normal_cell_source = normal_cell_source,
    diploid = diploid,
    smoothing_parameters = smoothing_parameters,
    cn_parameters = cn_parameters
  )

  # Write result tables and parameters

  input_name <- tools::file_path_sans_ext(basename(imputed_file))
  output_prefix <- paste0("BpDetect-", sub("^Imputed-", "", input_name))
  output_suffixes <- c(stats::setNames(paste0(names(result_matrices), ".tsv"), names(result_matrices)),
    parameters = "parameters.txt")
  output_files <- stats::setNames(file.path(output_dir, paste0(output_prefix, "-", output_suffixes)),
    names(output_suffixes))
  staging_dir <- file.path(output_dir, paste0(".", output_prefix, ".export"))
  if (!dir.create(staging_dir, showWarnings = FALSE)) {
    stop("Could not create the staging directory: ", sQuote(staging_dir), call. = FALSE)
  }
  keep_staging <- FALSE
  tryCatch({
    if (any(dir.exists(output_files))) {
      stop("An output path is already a directory: ", sQuote(output_files[dir.exists(output_files)][1L]),
        call. = FALSE)
    }
    staged_files <- stats::setNames(file.path(staging_dir, basename(output_files)), names(output_files))
    for (name in names(result_matrices)) {
      coords <- if (name %in% c("bin_cn_mat", "bin_logratio_mat")) ref_info else segment_coords
      utils::write.table(cbind(coords, result_matrices[[name]]), file = staged_files[[name]],
        sep = "\t", quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    }
    dput(parameters, file = staged_files[["parameters"]])

    # Prepare all files before publishing and keep the previous output available for rollback.
    existing <- file.exists(output_files)
    backup_files <- paste0(staged_files, ".bak")
    if (!all(file.copy(output_files[existing], backup_files[existing]))) {
      stop("Could not back up the existing result files.", call. = FALSE)
    }
    suspendInterrupts({
      published <- suppressWarnings(file.rename(staged_files, output_files))
      if (!all(published)) {
        restore <- published & existing
        remove <- published & !existing
        restored <- !any(restore) || all(file.rename(backup_files[restore], output_files[restore]))
        removed <- unlink(output_files[remove], expand = FALSE) == 0L
        if (!restored || !removed) {
          keep_staging <- TRUE
          stop("Could not restore previous results. Backup files are in ", sQuote(staging_dir), call. = FALSE)
        }
        stop("Could not write result files: ", paste(sQuote(output_files[!published]), collapse = ", "),
          call. = FALSE)
      }
    })
  }, finally = {
    if (!keep_staging) {
      unlink(staging_dir, recursive = TRUE, expand = FALSE)
    }
  })
  message("Saved four result TSVs and the parameter file to ", output_dir)

  invisible(output_files)
}
