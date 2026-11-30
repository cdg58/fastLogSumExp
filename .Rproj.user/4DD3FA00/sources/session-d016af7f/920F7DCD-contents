
test_that("log_sum_exp agrees with high-precision calculations", {
  skip_if_not_installed("Rmpfr")

  x <- c(1000, 1001, 999)

  x_mpfr <- Rmpfr::mpfr(x, precBits = 256)
  expected <- Rmpfr::asNumeric(
    log(sum(exp(x_mpfr)))
  )

  expect_equal(
    as.vector(log_sum_exp(x)),
    expected,
    tolerance = 1e-12
  )
})

test_that("softmax agrees with high-precision calculations", {
  skip_if_not_installed("Rmpfr")

  x <- c(1000, 1001, 999)

  x_mpfr <- Rmpfr::mpfr(x, precBits = 256)
  log_denom <- log(sum(exp(x_mpfr)))
  expected <- Rmpfr::asNumeric(exp(x_mpfr - log_denom))

  expect_equal(
    as.vector(softmax(x)),
    expected,
    tolerance = 1e-12
  )
})

test_that("log_softmax agrees with high-precision calculations", {
  skip_if_not_installed("Rmpfr")

  x <- c(1000, 1001, 999)

  x_mpfr <- Rmpfr::mpfr(x, precBits = 256)
  log_denom <- log(sum(exp(x_mpfr)))
  expected <- Rmpfr::asNumeric(x_mpfr - log_denom)

  expect_equal(
    as.vector(log_softmax(x)),
    expected,
    tolerance = 1e-12
  )
})

test_that("log_sum_exp supports multiple reduction dimensions accurately", {
  skip_if_not_installed("Rmpfr")

  x <- array(
    c(1000, 1001, 999, 1002, 998, 1000, 1003, 1001),
    dim = c(2, 2, 2)
  )

  expected <- apply(x, 2, function(values) {
    values_mpfr <- Rmpfr::mpfr(values, precBits = 256)

    Rmpfr::asNumeric(log(sum(exp(values_mpfr))))
  })

  result <- log_sum_exp(x, dims = c(1, 3))

  expect_equal(
    as.vector(result),
    as.vector(expected),
    tolerance = 1e-12
  )
})

test_that("log_sum_exp is accurate for very negative values", {
  skip_if_not_installed("Rmpfr")

  x <- c(-1000, -1001, -999)

  x_mpfr <- Rmpfr::mpfr(x, precBits = 256)
  expected <- Rmpfr::asNumeric(log(sum(exp(x_mpfr))))

  expect_equal(
    as.vector(log_sum_exp(x)),
    expected,
    tolerance = 1e-12
  )
})


test_that("softmax supports multiple reduction dimensions accurately", {
  skip_if_not_installed("Rmpfr")

  x <- array(
    c(1000, 1001, 999, 1002, 998, 1000, 1003, 1001),
    dim = c(2, 2, 2)
  )

  expected <- array(NA_real_, dim = dim(x))

  for (j in seq_len(dim(x)[2])) {
    values <- Rmpfr::mpfr(x[, j, ], precBits = 256)
    log_denom <- log(sum(exp(values)))

    expected[, j, ] <- Rmpfr::asNumeric(
      exp(values - log_denom)
    )
  }

  result <- softmax(x, dims = c(1, 3))

  expect_equal(result, expected, tolerance = 1e-12)
})


test_that("log_softmax supports multiple reduction dimensions accurately", {
  skip_if_not_installed("Rmpfr")

  x <- array(
    c(1000, 1001, 999, 1002, 998, 1000, 1003, 1001),
    dim = c(2, 2, 2)
  )

  expected <- array(NA_real_, dim = dim(x))

  for (j in seq_len(dim(x)[2])) {
    values <- Rmpfr::mpfr(x[, j, ], precBits = 256)
    log_denom <- log(sum(exp(values)))

    expected[, j, ] <- Rmpfr::asNumeric(
      values - log_denom
    )
  }

  result <- log_softmax(x, dims = c(1, 3))

  expect_equal(result, expected, tolerance = 1e-12)
})


