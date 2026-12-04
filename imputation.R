##### Bayesian imputation of single-cell read counts #####
# Usage:
# Rscript imputation.R Readcount-SRR_list-hg19-200000bp.tsv results --workers 4
#
# Install the R packages with install.packages(c("RANN", "igraph", "glmnet")).
# The input and output TSVs both start with chr, start, end.
# The remaining columns contain raw counts in the input and imputed normalized
# read depths in the output.
# --k sets the neighborhood size for automatic clustering.
# --clusters supplies a TSV with cell_id and cluster columns.
# --workers specifies how many clusters can be imputed at the same time.

######## cluster #######################
find_cell_clusters <- function(counts, k){
  n_cells <- ncol(counts)
  if (n_cells == 1L) {
    return(1L)
  }

  # Euclidean nearest neighbors, excluding the query cell itself
  knn <- RANN::nn2(t(counts), k = k + 1L)$nn.idx
  idx <- matrix(0L, nrow = n_cells, ncol = k)
  for (i in seq_len(n_cells)) {
    neighbors <- knn[i, ]
    idx[i, ] <- head(neighbors[neighbors != i], k)
  }

  # Jaccard weights on the directed neighbor pairs
  i_all <- rep(seq_len(n_cells), each = k)
  j_all <- as.vector(t(idx))
  x_all <- numeric(length(i_all))
  for (i in seq_len(n_cells)) {
    i_neighbor <- idx[i, ]
    shared <- vapply(i_neighbor, function(j) sum(i_neighbor %in% idx[j, ]), integer(1))
    x_all[(i - 1L) * k + seq_len(k)] <- shared / (2 * k - shared)
  }
  keep <- x_all > 0
  if (!any(keep)) {
    return(seq_len(n_cells))
  }
  i_all <- i_all[keep]
  j_all <- j_all[keep]
  x_all <- x_all[keep]
  graph <- Matrix::sparseMatrix(
    i = c(i_all, j_all),
    j = c(j_all, i_all),
    x = c(x_all, x_all),
    dims = c(n_cells, n_cells),
    dimnames = list(colnames(counts), colnames(counts))
  )
  ig <- igraph::graph_from_adjacency_matrix(graph, mode = "undirected",
                                             weighted = TRUE, diag = FALSE,
                                             add.colnames = "name")
  leiden <- igraph::cluster_leiden(ig, objective_function = "modularity",
                                  resolution = 0.5, n_iterations = 5,
                                  weights = igraph::E(ig)$weight)
  return(unname(igraph::membership(leiden)[colnames(counts)]))
}

######## imputation #######################
calc_sf <- function(data){
  cell_sums <- colSums(data)
  sf <- cell_sums / mean(cell_sums)
  return(list(sf = sf, scale.sf = 1))
}

expr_predict <- function(x, y){
  if (length(y) < 10 || var(y) < 1e-10 || sum(y > 0) < 5 || ncol(x) < 2L) {
    return(list(rep(mean(y, na.rm = TRUE), length(y)), 0, 0, 0))
  }
  cv <- glmnet::cv.glmnet(x, y, family = "poisson", nfolds = 5, dfmax = min(300, ncol(x)),
                          maxit = 1e6, thresh = 1e-10)
  pred_matrix <- tryCatch({
    predict(cv, newx = x, s = "lambda.min", type = "response")
  }, error = function(e) matrix(0, nrow = length(y), ncol = 1))
  if (ncol(pred_matrix) == 0 || all(is.na(pred_matrix))) {
    predictions <- rep(mean(y, na.rm = TRUE), length(y))
  } else {
    predictions <- pmax(as.numeric(pred_matrix[, 1]), 0)
  }
  lambda.min <- cv$lambda.min
  lambda.max <- cv$lambda[1]
  lambda.min.idx <- which(cv$lambda == lambda.min)
  sd.cv <- (cv$cvm[1] - cv$cvm[lambda.min.idx]) / cv$cvsd[lambda.min.idx]
  return(list(predictions, lambda.min, lambda.max, sd.cv))
}

calc_loglik <- function(k, mu, y, sf, method){
  n <- length(y)
  if (method == 1) {
    # use y~NB1(mu,k) var=mu(1+k) r=mu/k
    term1 <- sum(lgamma(y+mu/k))
    term2 <- -sum(lgamma(mu/k))
    term3 <- sum(mu/k*log(1/k))
    term4 <- -sum((y+mu/k)*log(sf+1/k))
    return(-sum(term1, term2, term3, term4))
  }
  if (method == 2) {
    # use y~NB2(mu,k) var=mu+k*mu^2 r=1/k
    term1 <- sum(lgamma(y+1/k))
    term2 <- -n*lgamma(1/k)
    term3 <- n/k*log(1/k)
    term4 <- -sum(1/k*log(mu))
    term5 <- -sum((y+1/k)*log(1/(k*mu)+sf))
    return(-sum(term1, term2, term3, term4, term5))
  }
  if (method == 3) {
    # var = mu*sf + k*sf^2, r_i = mu_i^2/k
    term1 <- sum(lgamma(y+mu^2/k))
    term2 <- -sum(lgamma(mu^2/k))
    term3 <- sum(mu^2*log(mu)/k)
    term4 <- -sum(mu^2*log(k)/k)
    term5 <- -sum((y+mu^2/k)*log(mu/k+sf))
    return(-sum(term1, term2, term3, term4, term5))
  }
}

calc_nb_overdispersion <- function(mu, y, sf, method){
  k.upper <- c(var(y/sf)/mean(y/sf), var(y/sf)/mean(y/sf)^2, var(y/sf))
  k.max <- k.upper[method]
  mle.res <- optimize(calc_loglik, interval = c(0, k.max), mu = mu, y = y, sf = sf, method = method)
  k <- mle.res$minimum
  k.loglik <- mle.res$objective
  min.loglik <- -calc_loglik(k = 1e-05, mu = mu, y = y, sf = sf, method = method)
  mle.loglik <- -calc_loglik(k = k, mu = mu, y = y, sf = sf, method = method)
  max.loglik <- -calc_loglik(k = k.max, mu = mu, y = y, sf = sf, method = method)
  if (mle.loglik - min.loglik < 0.5) {
    if (mle.loglik - max.loglik > 10 && k.max > 1e-05) {
      k.max <- uniroot(function(x) calc_loglik(x, mu, y, sf, method) + mle.loglik - 10,
                       c(1e-05, k.upper[method]))$root
    }
    # Double-exponential spacing for the dispersion grid
    samp <- (exp((exp(ppoints(100))-1)/2)-1)*k.max
    samp.loglik <- mapply(calc_loglik, k = samp, MoreArgs = list(mu=mu, y=y, sf=sf, method=method))
    samp.loglik.exp <- exp(min(samp.loglik) - samp.loglik)
    prop <- samp.loglik.exp / sum(samp.loglik.exp)
    k <- mean(sample(samp, 1000, replace = TRUE, prob = prop))
    k.loglik <- calc_loglik(k = k, mu = mu, y = y, sf = sf, method = method)
  }
  return(c(1/k, k.loglik))
}

calc_prior <- function(phi, mu, method){
  if (method == 1) {
    prior.beta <- phi
    prior.alpha <- phi * mu
  }
  if (method == 2) {
    prior.alpha <- phi
    prior.beta <- phi / mu
  }
  if (method == 3) {
    prior.alpha <- phi * mu^2
    prior.beta <- phi * mu
  }
  return(list(prior.alpha = prior.alpha, prior.beta = prior.beta))
}

calc_post <- function(mu, y, sf){
  n <- length(y)
  if (var(mu) == 0) {
    phi <- calc_nb_overdispersion(mu, y, sf, method = 1)[1]
    prior.beta <- rep(phi, n)
    prior.alpha <- mu*prior.beta
    prior.para <- list(prior.alpha = prior.alpha, prior.beta = prior.beta)
  } else {
    phi <- rep(0, 3)
    phi.loglik <- rep(0, 3)
    for (i in 1:3) {
      phi.res <- calc_nb_overdispersion(mu, y, sf, method = i)
      phi[i] <- phi.res[1]
      phi.loglik[i] <- phi.res[2]
    }
    method.idx <- which.min(phi.loglik)
    prior.para <- calc_prior(phi[method.idx], mu, method = method.idx)
  }
  post.alpha <- prior.para$prior.alpha + y
  post.beta <- prior.para$prior.beta + sf
  lambda.hat <- post.alpha/post.beta
  se <- sqrt(post.alpha / post.beta^2)
  return(list(estimate = unname(lambda.hat), se = unname(se)))
}

impute_cluster <- function(job){
  set.seed(job$seed)
  y.origin <- job$counts
  sf <- job$sf
  normalized <- sweep(y.origin, 2, sf, "/")
  if (ncol(y.origin) == 1L) {
    return(normalized)
  }
  y.norm <- t(log1p(normalized))
  estimatecell <- normalized
  for (j in seq_len(nrow(y.origin))) {
    y.pred <- normalized[j, ]
    # A constant normalized row already equals its corresponding prediction.
    if (var(y.pred) == 0) {
      next
    }
    estimatecell[j, ] <- tryCatch({
      mu <- expr_predict(x = y.norm[, -j, drop = FALSE], y = y.pred)[[1]]
      if (any(!is.finite(mu) | mu <= 0)) {
        mu <- rep(mean(y.pred), length(y.pred))
      }
      calc_post(mu = mu, y = as.numeric(y.origin[j, ]), sf = as.numeric(sf))$estimate
    }, error = function(e) {
      stop("Cluster ", sQuote(job$label), ", bin row ", j, ": ", conditionMessage(e), call. = FALSE)
    })
  }
  if (any(!is.finite(estimatecell))) {
    stop("Cluster ", sQuote(job$label), " contains nonfinite imputed read depths.", call. = FALSE)
  }
  return(estimatecell)
}

impute_all_clusters <- function(jobs, n_workers){
  if (n_workers == 1L) {
    return(lapply(jobs, impute_cluster))
  }
  workers <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(workers))
  parallel::clusterExport(workers,
                          c("expr_predict", "calc_loglik", "calc_nb_overdispersion",
                            "calc_prior", "calc_post"))
  return(parallel::parLapplyLB(workers, jobs, impute_cluster, chunk.size = 1L))
}

positive_integer <- function(value, option){
  value <- suppressWarnings(as.numeric(value))
  if (!is.finite(value) || value < 1 || value != floor(value) ||
      value > .Machine$integer.max) {
    stop(option, " must be a positive integer.", call. = FALSE)
  }
  return(as.integer(value))
}

############### conduct ##########################
args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript imputation.R <input_counts.tsv> <output_dir>",
               "[--k N | --clusters assignments.tsv] [--workers N]")
if (identical(args, "--help") || identical(args, "-h")) {
  cat(usage, "\n")
  cat("Automatic clustering uses k = round(0.1 * the number of input cells), bounded by the number of available neighbors.\n")
  cat("--clusters expects a TSV with cell_id and cluster columns. Default workers: 2.\n")
  quit(save = "no", status = 0)
}
if (length(args) < 2L || length(args) %% 2L != 0L) {
  stop(usage, call. = FALSE)
}
input <- path.expand(args[1])
output_dir <- path.expand(args[2])
option_args <- args[-c(1, 2)]
value_positions <- 2L * seq_len(length(option_args) %/% 2L)
option_names <- option_args[value_positions - 1L]
if (anyDuplicated(option_names) || any(!option_names %in% c("--k", "--clusters", "--workers"))) {
  stop(usage, call. = FALSE)
}
cli <- setNames(option_args[value_positions], option_names)
if (all(c("--k", "--clusters") %in% option_names)) {
  stop("Use --k for automatic clustering or --clusters for supplied assignments.", call. = FALSE)
}
n_workers <- 2L
if ("--workers" %in% option_names) {
  n_workers <- positive_integer(cli[["--workers"]], "--workers")
}
if (!nzchar(input) || file.access(input, mode = 4L) != 0L || dir.exists(input)) {
  stop("The input count TSV must be a readable file: ", sQuote(input), call. = FALSE)
}
if (!nzchar(trimws(output_dir))) {
  stop("The output directory must be specified.", call. = FALSE)
}

counts_table <- read.delim(input, check.names = FALSE, quote = "", comment.char = "",
                           fileEncoding = "UTF-8")
coordinate_names <- c("chr", "start", "end")
if (nrow(counts_table) == 0L || ncol(counts_table) < 4L ||
    !identical(names(counts_table)[1:3], coordinate_names) ||
    any(!nzchar(names(counts_table))) || anyDuplicated(names(counts_table))) {
  stop("The count TSV must start with chr, start and end, followed by uniquely named cell columns.",
       call. = FALSE)
}
ref.info <- counts_table[, 1:3, drop = FALSE]
if (anyNA(ref.info) || any(!nzchar(trimws(ref.info$chr))) ||
    !is.numeric(ref.info$start) || !is.numeric(ref.info$end) ||
    any(!is.finite(ref.info$start) | !is.finite(ref.info$end) |
        ref.info$start < 1 | ref.info$end < ref.info$start |
        ref.info$start != floor(ref.info$start) | ref.info$end != floor(ref.info$end))) {
  stop("The count TSV contains invalid bin coordinates.", call. = FALSE)
}
rawcounts <- as.matrix(counts_table[, -(1:3), drop = FALSE])
rm(counts_table)
if (!is.numeric(rawcounts) || any(!is.finite(rawcounts)) ||
    any(rawcounts < 0 | rawcounts != floor(rawcounts))) {
  stop("Raw cell counts must be finite, nonnegative integers.", call. = FALSE)
}

all_cells <- colnames(rawcounts)
keep_cells <- colSums(rawcounts) > 0
if (!any(keep_cells)) {
  stop("All cells have zero total read counts.", call. = FALSE)
}
if (any(!keep_cells)) {
  message("Excluded ", sum(!keep_cells), " cells with zero total read counts.")
}
# Use the same global size factors as the original per-cluster imputation.
sf <- calc_sf(rawcounts)$sf[keep_cells]
counts <- rawcounts[, keep_cells, drop = FALSE]
rm(rawcounts)
cell_ids <- colnames(counts)

if ("--clusters" %in% option_names) {
  cluster_file <- path.expand(cli[["--clusters"]])
  if (!nzchar(cluster_file) || file.access(cluster_file, mode = 4L) != 0L || dir.exists(cluster_file)) {
    stop("The cluster assignment TSV must be a readable file: ", sQuote(cluster_file), call. = FALSE)
  }
  assignments <- read.delim(cluster_file, colClasses = "character", check.names = FALSE,
                             quote = "", comment.char = "", fileEncoding = "UTF-8")
  if (anyDuplicated(names(assignments)) ||
      !all(c("cell_id", "cluster") %in% names(assignments)) ||
      anyNA(assignments$cell_id) || anyDuplicated(assignments$cell_id) ||
      any(!assignments$cell_id %in% all_cells)) {
    stop("The assignment TSV must have cell_id and cluster columns and unique input cell IDs.",
         call. = FALSE)
  }
  membership <- assignments$cluster[match(cell_ids, assignments$cell_id)]
  if (anyNA(membership) || any(!nzchar(trimws(membership)))) {
    stop("Supply a cluster label for every cell with nonzero total counts.", call. = FALSE)
  }
  message("Using supplied cluster assignments.")
} else {
  available_neighbors <- ncol(counts) - 1L
  k <- min(available_neighbors, max(1L, round(0.1 * length(all_cells))))
  if ("--k" %in% option_names) {
    k <- positive_integer(cli[["--k"]], "--k")
    if (k > available_neighbors) {
      stop("--k must be smaller than the number of cells with nonzero total counts.", call. = FALSE)
    }
  }
  set.seed(123)
  membership <- find_cell_clusters(counts, k)
  message("Automatic Leiden clustering using k = ", k, ".")
}
if (length(membership) != length(cell_ids) || anyNA(membership)) {
  stop("Clustering did not return a label for every retained cell.", call. = FALSE)
}
groups <- split(seq_along(cell_ids), factor(membership, levels = unique(membership)))
set.seed(123)
group_seeds <- sample.int(.Machine$integer.max, length(groups))
jobs <- lapply(seq_along(groups), function(i) {
  idx <- groups[[i]]
  list(label = names(groups)[i], seed = group_seeds[i], counts = counts[, idx, drop = FALSE],
       sf = sf[idx])
})
rm(counts)

if (!dir.exists(output_dir) && !dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
  stop("Could not create the output directory: ", sQuote(output_dir), call. = FALSE)
}
if (file.access(output_dir, mode = 2L) != 0L) {
  stop("The output directory must be writable: ", sQuote(output_dir), call. = FALSE)
}
n_workers <- min(n_workers, length(jobs))
message("Imputing ", length(jobs), " clusters with ", n_workers, " worker(s).")
estimate.res <- impute_all_clusters(jobs, n_workers)
if (!all(vapply(seq_along(jobs), function(i) {
  identical(dim(estimate.res[[i]]), dim(jobs[[i]]$counts)) &&
    identical(colnames(estimate.res[[i]]), colnames(jobs[[i]]$counts))
}, logical(1)))) {
  stop("Imputation results did not match the input bins and cluster cell IDs.", call. = FALSE)
}
rm(jobs)
counts.impu <- do.call(cbind, estimate.res)[, cell_ids, drop = FALSE]
rm(estimate.res)

input_name <- tools::file_path_sans_ext(basename(input))
output_file <- file.path(output_dir, paste0("Imputed-", sub("^Readcount-", "", input_name), ".tsv"))
count_table <- cbind(ref.info, as.data.frame(counts.impu, optional = TRUE))
output_temp <- tempfile(pattern = ".Imputed-", tmpdir = output_dir)
tryCatch({
  write.table(count_table, file = output_temp, sep = "\t", quote = FALSE,
              row.names = FALSE, fileEncoding = "UTF-8")
  if (!file.rename(output_temp, output_file)) {
    stop("Could not write the imputed count table to: ", sQuote(output_file), call. = FALSE)
  }
}, finally = unlink(output_temp))
message("Saved imputed read depths to ", output_file)
