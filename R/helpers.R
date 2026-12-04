positive_integer <- function(value, argument) {
  if (length(value) != 1L || !(is.character(value) || is.numeric(value))) {
    stop(argument, " must be a positive integer.", call. = FALSE)
  }
  value <- suppressWarnings(as.numeric(value))
  if (!is.finite(value) || value < 1 || value != floor(value) ||
      value > .Machine$integer.max) {
    stop(argument, " must be a positive integer.", call. = FALSE)
  }
  as.integer(value)
}

file_path_argument <- function(value, argument) {
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    stop(argument, " must be a single file or directory path.", call. = FALSE)
  }
  path.expand(value)
}

logical_argument <- function(value, argument) {
  if (!is.logical(value) || length(value) != 1L || is.na(value)) {
    stop(argument, " must be TRUE or FALSE.", call. = FALSE)
  }
}

calc_sf <- function(data) {
  # Rows are genomic bins and columns are cells.
  cell_sums <- colSums(data)
  sf <- cell_sums / mean(cell_sums)
  scale_sf <- 1
  return(list(sf = sf, scale_sf = scale_sf))
}
calc_loglik <- function(k, mu, y, sf, method) {
  n <- length(y)
  if (method == 1) {
    # NB1 variance is mu * (1 + k), with size mu / k.
    term1 <- sum(lgamma(y + mu / k))
    term2 <- -sum(lgamma(mu / k))
    term3 <- sum(mu / k * log(1 / k))
    term4 <- -sum((y + mu / k) * log(sf + 1 / k))
    return(-sum(term1, term2, term3, term4))
  }
  if (method == 2) {
    # NB2 variance is mu + k * mu^2, with size 1 / k.
    term1 <- sum(lgamma(y + 1 / k))
    term2 <- -n * lgamma(1 / k)
    term3 <- n / k * log(1 / k)
    term4 <- -sum(1 / k * log(mu))
    term5 <- -sum((y + 1 / k) * log(1 / (k * mu) + sf))
    return(-sum(term1, term2, term3, term4, term5))
  }
  if (method == 3) {
    # The variance on the count scale is mu * sf + k * sf^2.
    term1 <- sum(lgamma(y + mu^2 / k))
    term2 <- -sum(lgamma(mu^2 / k))
    term3 <- sum(mu^2 * log(mu) / k)
    term4 <- -sum(mu^2 * log(k) / k)
    term5 <- -sum((y + mu^2 / k) * log(mu / k + sf))
    return(-sum(term1, term2, term3, term4, term5))
  }
}
