set.seed(624)

iterations <- 20

cat("Creating benchmark inputs...\n")
flush.console()

# prepare an array for reduction over selected dimensions
prepare_reduction_matrix <- function(x, dims) {
  keep_dims <- setdiff(seq_along(dim(x)), dims)
  perm <- c(keep_dims, dims)

  x_perm <- aperm(x, perm)
  x_dim <- dim(x_perm)

  n_keep <- prod(x_dim[seq_along(keep_dims)])
  n_reduce <- prod(
    x_dim[length(keep_dims) + seq_along(dims)]
  )

  x_matrix <- matrix(
    x_perm,
    nrow = n_keep,
    ncol = n_reduce
  )

  output_dims <- dim(x)
  output_dims[dims] <- 1L

  list(
    x_matrix = x_matrix,
    output_dims = output_dims
  )
}

# original R implementation for comparison
original_log_sum_exp <- function(x, dims) {
  prepared <- prepare_reduction_matrix(x, dims)
  x_matrix <- prepared$x_matrix

  row_max <- apply(x_matrix, 1, max)

  result <- row_max + log(
    rowSums(exp(x_matrix - row_max))
  )

  # handle infinite row maxima
  result[is.infinite(row_max)] <- row_max[is.infinite(row_max)]

  array(result, dim = prepared$output_dims)
}

# stable base R log-sum-exp for one vector
base_log_sum_exp <- function(x) {
  x_max <- max(x)

  x_max + log(sum(exp(x - x_max)))
}

# apply the original base R calculation to each matrix row
base_row_log_sum_exp <- function(x) {
  apply(x, 1, base_log_sum_exp)
}

# base R implementation including array preparation
base_array_log_sum_exp <- function(x, dims) {
  prepared <- prepare_reduction_matrix(x, dims)

  result <- base_row_log_sum_exp(prepared$x_matrix)

  array(result, dim = prepared$output_dims)
}

# compare values and output dimensions before timing
check_results <- function(reference, candidate, method_name) {
  if (!identical(dim(reference), dim(candidate))) {
    stop(method_name, " returned incorrect dimensions.")
  }

  comparison <- all.equal(
    as.vector(reference),
    as.vector(candidate),
    tolerance = 1e-10
  )

  if (!isTRUE(comparison)) {
    stop(
      method_name,
      " failed the numerical comparison: ",
      comparison
    )
  }
}

# benchmark one input and reduction
benchmark_case <- function(
    x,
    dims,
    case_name,
    native_matrix_stats = NULL) {

  cat(
    "\n[", format(Sys.time(), "%H:%M:%S"),
    "] Starting: ", case_name, "\n",
    sep = ""
  )
  flush.console()

  # define methods with preparation inside the timed expressions
  methods <- list(
    original_R = function() {
      original_log_sum_exp(x, dims)
    },

    fastLogSumExp = function() {
      log_sum_exp(x, dims = dims)
    },

    base_R = function() {
      base_array_log_sum_exp(x, dims)
    },

    matrixStats = function() {
      prepared <- prepare_reduction_matrix(x, dims)

      result <- matrixStats::rowLogSumExps(
        prepared$x_matrix
      )

      array(result, dim = prepared$output_dims)
    }
  )

  # check that all methods agree before timing
  reference <- methods$base_R()

  for (method_name in names(methods)) {
    check_results(
      reference,
      methods[[method_name]](),
      method_name
    )
  }

  cat("  Running main benchmark...\n")
  flush.console()

  # benchmark the main methods together
  timing <- bench::mark(
    original_R = methods$original_R(),
    fastLogSumExp = methods$fastLogSumExp(),
    base_R = methods$base_R(),
    matrixStats = methods$matrixStats(),
    iterations = iterations,
    check = FALSE,
    memory = TRUE,
    filter_gc = TRUE
  )

  method_names <- c(
    "original_R",
    "fastLogSumExp",
    "base_R",
    "matrixStats"
  )

  results <- data.frame(
    case = case_name,
    method = method_names,
    median_seconds = as.numeric(timing$median),
    memory_mb = as.numeric(timing$mem_alloc) / 1024^2,
    garbage_collections = as.numeric(timing$n_gc)
  )

  # add direct matrixStats timings for matrix reductions
  if (!is.null(native_matrix_stats)) {
    cat("  Running native matrixStats benchmark...\n")
    flush.console()

    native_result <- native_matrix_stats()

    check_results(
      reference,
      native_result,
      "matrixStats_native"
    )

    native_timing <- bench::mark(
      matrixStats_native = native_matrix_stats(),
      iterations = iterations,
      check = FALSE,
      memory = TRUE,
      filter_gc = TRUE
    )

    results <- rbind(
      results,
      data.frame(
        case = case_name,
        method = "matrixStats_native",
        median_seconds = as.numeric(native_timing$median),
        memory_mb = as.numeric(native_timing$mem_alloc) / 1024^2,
        garbage_collections = as.numeric(native_timing$n_gc)
      )
    )
  }

  cat(
    "[", format(Sys.time(), "%H:%M:%S"),
    "] Finished: ", case_name, "\n",
    sep = ""
  )
  flush.console()

  results
}

# create the benchmark inputs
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

cat("Benchmark inputs created.\n")
cat("Running benchmark cases...\n")
flush.console()

# direct matrixStats functions avoid array preparation
matrix_native_dims_1 <- function() {
  array(
    matrixStats::colLogSumExps(matrix_x),
    dim = c(1L, ncol(matrix_x))
  )
}

matrix_native_dims_2 <- function() {
  array(
    matrixStats::rowLogSumExps(matrix_x),
    dim = c(nrow(matrix_x), 1L)
  )
}

# run all seven original scenarios
benchmark_results <- rbind(
  benchmark_case(
    matrix_x,
    dims = 1,
    case_name = "matrix: reduce rows",
    native_matrix_stats = matrix_native_dims_1
  ),

  benchmark_case(
    matrix_x,
    dims = 2,
    case_name = "matrix: reduce columns",
    native_matrix_stats = matrix_native_dims_2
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

# calculate relative time and speedup against base R
base_times <- benchmark_results$median_seconds[
  benchmark_results$method == "base_R"
]

base_times_by_case <- setNames(
  base_times,
  benchmark_results$case[
    benchmark_results$method == "base_R"
  ]
)

benchmark_results$relative_time <-
  benchmark_results$median_seconds /
  base_times_by_case[benchmark_results$case]

benchmark_results$speedup_vs_base <-
  1 / benchmark_results$relative_time

# arrange results for easier comparison
benchmark_results <- benchmark_results[
  order(
    benchmark_results$case,
    benchmark_results$median_seconds
  ),
]

print(benchmark_results, row.names = FALSE)

# save the results for the project report
write.csv(
  benchmark_results,
  "inst/bench/benchmark-results.csv",
  row.names = FALSE
)

cat(
  "\nBenchmark complete at ",
  format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  "\n",
  sep = ""
)
