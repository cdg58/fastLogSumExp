#' Compute the Log-Softmax of an Array
#'
#' Computes log-softmax values over one or more dimensions of an array.
#' Values are normalized on the log scale so that exponentiating the
#' results produces probabilities that sum to one within each group.
#'
#' @param x A numeric vector or array.
#' @param dims An integer or numeric vector specifying the dimensions
#'   over which to compute log-softmax. If `NULL` (the default), all
#'   dimensions are log-transformed.
#'
#' @return An array of log-softmax values with the same dimensions
#'   as `x`. If `dims` is empty, an array of zeros with the original
#'   dimensions is returned.
#'
#' @details
#' Log-softmax is defined as
#' \deqn{\operatorname{log\_softmax}(x_i) =
#' x_i - \log\left(\sum_j \exp(x_j)\right).}
#' A numerically stable calculation is performed using the
#' log-sum-exp function.
#'
#' Special values are handled within each reduction group:
#' \itemize{
#'   \item If any value is `NaN`, all values in the group are `NaN`.
#'   \item Otherwise, if any value is `NA`, all values in the
#'     group are `NA`.
#'   \item If one or more values are `Inf`, those positions receive
#'     equal log-probabilities, and all other positions receive `-Inf`.
#'   \item If all values are `-Inf`, log-probabilities are distributed
#'     equally across all positions.
#' }
#'
#' If the input is empty, an empty numeric array with the original
#' dimensions is returned.
#'
#' @examples
#' # compute log-softmax values for a vector
#' x <- c(1, 2, 3)
#' log_softmax(x)
#'
#' # compute log-softmax across columns of a matrix
#' x <- matrix(1:6, nrow = 2)
#' log_softmax(x, dims = 2)
#'
#' # reduce over multiple dimensions of an array
#' x <- array(1:24, dim = c(2, 3, 4))
#' log_softmax(x, dims = c(1, 3))
#'
#' # handle infinite values
#' log_softmax(c(Inf, 2, Inf))
#' log_softmax(c(-Inf, -Inf, -Inf))
#'
#' @export
log_softmax <- function(x, dims = NULL) {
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

  reduce_dims <- dims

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
    return(array(0, dim = x_dim))
  }

  if (length(x) == 0) {
    return(array(numeric(0), dim = x_dim))
  }

  # rearrange dimensions so reduced dimensions come last
  keep_dims <- setdiff(seq_along(x_dim), reduce_dims)
  perm <- c(keep_dims, reduce_dims)

  x_perm <- aperm(x, perm)
  perm_dim <- dim(x_perm)

  n_groups <- prod(perm_dim[seq_along(keep_dims)])
  group_size <- prod(
    perm_dim[length(keep_dims) + seq_along(reduce_dims)]
  )

  # reshape into a matrix
  x_matrix <- matrix(
    x_perm,
    nrow = n_groups,
    ncol = group_size
  )

  # calculate log-sum-exp over the requested dimensions
  log_normalizer <- log_sum_exp(x, dims = reduce_dims)
  normalizer_perm <- aperm(log_normalizer, perm)
  normalizer_matrix <- matrix(normalizer_perm, nrow = n_groups)

  # calculate log-softmax values
  result <- sweep(
    x_matrix,
    MARGIN = 1,
    STATS = as.vector(normalizer_matrix),
    FUN = "-"
  )

  # handle special values
  for (i in seq_len(n_groups)) {
    row <- x_matrix[i, ]

    if (any(is.nan(row))) {
      result[i, ] <- NaN
      next
    }

    if (anyNA(row)) {
      result[i, ] <- NA_real_
      next
    }

    pos_inf <- which(row == Inf)

    if (length(pos_inf) > 0) {
      result[i, ] <- -Inf
      result[i, pos_inf] <- -log(length(pos_inf))
    } else if (all(row == -Inf)) {
      # distribute log-probability equally when all values are negative infinity
      result[i, ] <- -log(group_size)
    }
  }

  # restore original dimensions
  array(result, dim = perm_dim) |>
    aperm(order(perm))
}
