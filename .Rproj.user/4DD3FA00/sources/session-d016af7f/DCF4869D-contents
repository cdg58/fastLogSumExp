test_that("log_softmax exponentiates to softmax", {
  x <- c(1, 2, 3)

  expect_equal(
    as.vector(exp(log_softmax(x))),
    as.vector(softmax(x))
  )
})


test_that("log_softmax works with multidimensional arrays", {
  x <- array(
    c(1, 2, 3, 1, 3, 2, 4, 1, 2, 0, 0, 0),
    dim = c(3, 2, 2)
  )

  result <- log_softmax(x, dims = 1)

  # exponentiated log-softmax probabilities sum to one
  expect_equal(
    apply(exp(result), c(2, 3), sum),
    matrix(1, nrow = 2, ncol = 2)
  )

  # exponentiating log-softmax recovers softmax
  expect_equal(
    exp(result),
    softmax(x, dims = 1)
  )
})

test_that("log_softmax is stable for extreme values", {
  x <- c(1000, 1001, 1002)

  result <- log_softmax(x)

  expect_true(all(is.finite(result)))
  expect_equal(
    as.vector(exp(result)),
    as.vector(softmax(x))
  )
})


test_that("log_softmax handles infinite values", {
  expect_equal(
    as.vector(log_softmax(c(Inf, 1))),
    c(0, -Inf)
  )

  expect_equal(
    as.vector(log_softmax(c(Inf, Inf, 1))),
    c(log(0.5), log(0.5), -Inf)
  )

  expect_equal(
    as.vector(log_softmax(c(-Inf, -Inf))),
    c(log(0.5), log(0.5))
  )
})

test_that("log_softmax propagates NA within a reduction group", {
  x <- matrix(c(1, NA, 3, 4), nrow = 2)

  result <- log_softmax(x, dims = 1)

  expect_true(all(is.na(result[, 1])))
  expect_equal(
    result[, 2],
    log(c(1 / (1 + exp(1)), 1 / (1 + exp(-1))))
  )
})

test_that("log_softmax propagates NaN within a reduction group", {
  x <- matrix(c(1, NaN, 3, 4), nrow = 2)

  result <- log_softmax(x, dims = 1)

  expect_true(all(is.nan(result[, 1])))
  expect_equal(
    result[, 2],
    log(c(1 / (1 + exp(1)), 1 / (1 + exp(-1))))
  )
})

test_that("log_softmax validates dims", {
  x <- matrix(1:6, nrow = 2)

  expect_error(log_softmax(x, dims = 0))
  expect_error(log_softmax(x, dims = 3))
  expect_error(log_softmax(x, dims = c(1, 1)))
  expect_error(log_softmax(x, dims = NA))
  expect_error(log_softmax(x, dims = 1.5))
  expect_error(log_softmax(x, dims = Inf))
  expect_error(log_softmax(x, dims = "1"))
})

test_that("log_softmax works with nonadjacent reduction dimensions", {
  x <- array(seq_len(120), dim = c(2, 3, 4, 5))

  result <- log_softmax(x, dims = c(2, 4))

  expect_identical(dim(result), dim(x))

  expect_equal(
    apply(exp(result), c(1, 3), sum),
    matrix(1, nrow = 2, ncol = 4)
  )
})

test_that("log_softmax is invariant to adding a constant", {
  x <- array(seq_len(24), dim = c(2, 3, 4))

  expect_equal(
    log_softmax(x, dims = 1),
    log_softmax(x + 1000, dims = 1)
  )
})

test_that("log_softmax returns zero for singleton reduction groups", {
  x <- array(c(-Inf, 2, 1000), dim = c(1, 3))

  result <- log_softmax(x, dims = 1)

  expect_equal(
    result,
    array(0, dim = c(1, 3))
  )
})

test_that("exp(log_softmax()) equals softmax()", {
  set.seed(624)

  x <- array(rnorm(24), dim = c(2, 3, 4))

  expect_equal(
    exp(log_softmax(x)),
    softmax(x)
  )

  expect_equal(
    exp(log_softmax(x, dims = 2)),
    softmax(x, dims = 2)
  )

  expect_equal(
    exp(log_softmax(x, dims = c(1, 3))),
    softmax(x, dims = c(1, 3))
  )
})
