#' Compute the Log-Sum-Exp of an Array
#'
#' Computes the logarithm of the sum of exponentials over one or
#' more dimensions of an array using a numerically stable algorithm.
#' The dimensions being reduced are retained in the output with
#' length one.
#'
#' @param x A numeric vector or array.
#' @param dims An integer or numeric vector specifying the dimensions
#'   over which to compute the log-sum-exp. If `NULL` (the default),
#'   all dimensions are reduced.
#'
#' @return An array containing the log-sum-exp values. The dimensions
#'   specified by `dims` have length one in the result. If `dims` is
#'   empty, `x` is returned unchanged.
#'
#' @details
#' The log-sum-exp operation is defined as
#' \deqn{\log\left(\sum_i \exp(x_i)\right).}
#' A numerically stable algorithm is used to reduce the risk of
#' overflow and loss of precision when working with large or small
#' values.
#'
#' Missing and non-finite values are handled as follows within each
#' reduction:
#' \itemize{
#'   \item If any value is `NA`, the result is `NA`.
#'   \item Otherwise, if any value is `NaN`, the result is `NaN`.
#'   \item Otherwise, if any value is `Inf`, the result is `Inf`.
#'   \item A reduction containing only `-Inf` values returns `-Inf`.
#' }
#'
#' If the input is empty and at least one dimension is reduced,
#' the result contains `-Inf` in each output element.
#'
#' @examples
#' # compute the log-sum-exp of a vector
#' x <- c(1, 2, 3)
#' log_sum_exp(x)
#'
#' # reduce a matrix over its rows
#' x <- matrix(1:6, nrow = 2)
#' log_sum_exp(x, dims = 1)
#'
#' # reduce a three-dimensional array over multiple dimensions
#' x <- array(1:24, dim = c(2, 3, 4))
#' log_sum_exp(x, dims = c(1, 3))
#'
#' # handle infinite values
#' log_sum_exp(c(-Inf, -Inf))
#' log_sum_exp(c(1, Inf, 3))
#'
#' @export
log_sum_exp <- function(x, dims = NULL) {
  # validate input
  if (!is.numeric(x)) {
    stop("x must be a numeric vector or array")
  }

  # convert vectors into one-dimensional arrays
  if (is.null(dim(x))) {
    dim(x) <- length(x)
  }

  x_dim <- dim(x)

  # set default reduction dimensions
  if (is.null(dims)) {
    dims <- seq_along(x_dim)
  }

  reduce_dims <- dims # readability

  # validate reduction dimensions
  if (!is.numeric(reduce_dims) ||
      anyNA(reduce_dims) ||
      any(!is.finite(reduce_dims)) ||
      any(reduce_dims != floor(reduce_dims)) ||
      any(reduce_dims < 1 | reduce_dims > length(x_dim)) ||
      anyDuplicated(reduce_dims)) {
    stop("dims must contain unique, valid dimension indices")
  }

  if (length(reduce_dims) == 0) {
    return(x)
  }

  # preserve output dimensions
  result_dim <- x_dim
  result_dim[reduce_dims] <- 1

  if (length(x) == 0) {
    return(array(-Inf, dim = result_dim))
  }

  # call the C++ implementation
  result <- log_sum_exp_cpp(
    x = as.numeric(x),
    x_dim = as.integer(x_dim),
    dims = as.integer(reduce_dims)
  )

  array(result, dim = result_dim)
}
