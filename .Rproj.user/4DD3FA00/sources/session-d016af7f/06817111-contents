
# prepare an array for reduction over selected dimensions
prepare_reduction_matrix <- function(x, dims) {
  keep_dims <- setdiff(seq_along(dim(x)), dims)
  perm <- c(keep_dims, dims)

  x_perm <- aperm(x, perm)
  x_dim <- dim(x_perm)

  n_keep <- prod(x_dim[seq_along(keep_dims)])
  n_reduce <- prod(x_dim[length(keep_dims) + seq_along(dims)])

  matrix(x_perm, nrow = n_keep, ncol = n_reduce)
}

# original R implementation for comparison
original_log_sum_exp <- function(x, dims) {
  x_matrix <- prepare_reduction_matrix(x, dims)

  row_max <- apply(x_matrix, 1, max)
  result <- row_max + log(rowSums(exp(x_matrix - row_max)))
  result[is.infinite(row_max)] <- row_max[is.infinite(row_max)]

  result
}

# stable base R log-sum-exp for one vector
base_log_sum_exp <- function(x) {
  x_max <- max(x)

  x_max + log(sum(exp(x - x_max)))
}

# stable base R log-sum-exp for each matrix row
base_row_log_sum_exp <- function(x) {
  apply(x, 1, base_log_sum_exp)
}

# benchmark one input and reduction
benchmark_case <- function(x, dims, case_name, iterations = 5) {

  original_R_fun <- function() {
    original_log_sum_exp(x, dims)
  }

  package_fun <- function() {
    as.vector(log_sum_exp(x, dims = dims))
  }

  base_fun <- function() {
    x_matrix <- prepare_reduction_matrix(x, dims)
    base_row_log_sum_exp(x_matrix)
  }

  matrix_stats_fun <- function() {
    x_matrix <- prepare_reduction_matrix(x, dims)
    matrixStats::rowLogSumExps(x_matrix)
  }

  # check that all methods return equivalent results
  original_result <- original_R_fun()
  package_result <- package_fun()
  base_result <- base_fun()
  matrix_stats_result <- matrix_stats_fun()

  stopifnot(
    isTRUE(all.equal(
      original_result, package_result, tolerance = 1e-10
    )),
    isTRUE(all.equal(
      package_result, base_result, tolerance = 1e-10
    )),
    isTRUE(all.equal(
      package_result, matrix_stats_result, tolerance = 1e-10
    ))
  )

  # benchmark execution time and memory allocation
  timing <- bench::mark(
    original_R = original_R_fun(),
    fastLogSumExp = package_fun(),
    base_R = base_fun(),
    matrixStats = matrix_stats_fun(),
    iterations = iterations,
    check = TRUE,
    memory = TRUE,
    filter_gc = TRUE
  )

  data.frame(
    case = case_name,
    method = as.character(timing$expression),
    median_seconds = as.numeric(timing$median),
    memory_mb = as.numeric(timing$mem_alloc) / 1024^2,
    garbage_collections = timing$n_gc
  )
}

set.seed(624)

cat("Creating benchmark inputs...\n")

# larger benchmark inputs
matrix_x <- matrix(
  rnorm(1500 * 1500),
  nrow = 1500
)

array_3d_x <- array(
  rnorm(150 * 120 * 60),
  dim = c(150, 120, 60)
)

array_4d_x <- array(
  rnorm(60 * 50 * 30 * 20),
  dim = c(60, 50, 30, 20)
)

cat("Running benchmark cases...\n")

# run benchmarks
results <- do.call(
  rbind,
  list(
    benchmark_case(
      matrix_x,
      dims = 1,
      case_name = "matrix: reduce rows"
    ),
    benchmark_case(
      matrix_x,
      dims = 2,
      case_name = "matrix: reduce columns"
    ),
    benchmark_case(
      matrix_x,
      dims = c(1, 2),
      case_name = "matrix: full reduction"
    ),
    benchmark_case(
      array_3d_x,
      dims = c(1, 3),
      case_name = "3D: reduce dimensions 1 and 3"
    ),
    benchmark_case(
      array_3d_x,
      dims = c(1, 2, 3),
      case_name = "3D: full reduction"
    ),
    benchmark_case(
      array_4d_x,
      dims = c(2, 4),
      case_name = "4D: reduce dimensions 2 and 4"
    ),
    benchmark_case(
      array_4d_x,
      dims = c(1, 2, 3, 4),
      case_name = "4D: full reduction"
    )
  )
)

# calculate relative execution time within each case
results$relative_to_base <- unlist(
  lapply(split(results, results$case), function(group) {
    group$median_seconds /
      group$median_seconds[group$method == "base_R"]
  }),
  use.names = FALSE
)

# display results
results <- results[
  order(results$case, results$median_seconds),
]

print(results, row.names = FALSE)

cat("Benchmark complete.\n")
