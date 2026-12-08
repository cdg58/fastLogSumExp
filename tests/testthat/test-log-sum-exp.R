
test_that("log_sum_exp calculates correct values", {
  expect_equal(drop(log_sum_exp(c(1, 2))), 2 + log(1 + exp(-1)))

  x <- array(1:24, dim = c(2, 3, 4))

  expect_equal(
    drop(log_sum_exp(x, dims = 1)[1, 1, 1]),
    2 + log(1 + exp(-1))
  )

  expect_equal(
    drop(log_sum_exp(x)),
    24 + log(sum(exp((1:24) - 24)))
  )
})

test_that("log_sum_exp preserves array dimensions", {
  x <- array(1:24, dim = c(2, 3, 4))

  expect_identical(
    dim(log_sum_exp(x, dims = 1)),
    c(1L, 3L, 4L)
  )

  expect_identical(
    dim(log_sum_exp(x, dims = c(1, 3))),
    c(1L, 3L, 1L)
  )
})

test_that("log_sum_exp is numerically stable", {
  expect_equal(drop(log_sum_exp(c(1000, 1001))),
               1001 + log(1 + exp(-1)))
})

test_that("log_sum_exp handles infinities", {
  expect_equal(drop(log_sum_exp(c(Inf, 1))), Inf)
  expect_equal(drop(log_sum_exp(c(-Inf, -Inf))), -Inf)
  expect_equal(drop(log_sum_exp(c(Inf, Inf))), Inf)
})

test_that("log_sum_exp propagates missing values", {
  expect_true(is.na(log_sum_exp(c(1, NA_real_, 2))))
  expect_true(is.na(log_sum_exp(c(Inf, NA_real_))))
  expect_true(is.na(log_sum_exp(c(-Inf, NA_real_))))

  expect_false(is.nan(log_sum_exp(c(1, NA_real_, 2))))
})

test_that("log_sum_exp handles multidimensional edge cases", {
  x <- array(
    c(Inf, 1, -Inf, 2, NA, 3, 4, 5),
    dim = c(2, 2, 2)
  )

  result <- log_sum_exp(x, dims = c(1, 3))

  expect_true(is.na(result[1, 1, 1]))

  expect_equal(
    result[1, 2, 1],
    5 + log(1 + exp(-1) + exp(-3))
  )
})

test_that("log_sum_exp validates dimensions", {
  x <- array(1:24, dim = c(2, 3, 4))

  expect_error(log_sum_exp(x, dims = 0))
  expect_error(log_sum_exp(x, dims = 4))
  expect_error(log_sum_exp(x, dims = c(1, 1)))
  expect_error(log_sum_exp(x, dims = 1.5))
  expect_error(log_sum_exp(x, dims = NA))
})

test_that("log_sum_exp handles empty dims", {
  x <- array(1:24, dim = c(2, 3, 4))

  expect_equal(
    log_sum_exp(x, dims = integer(0)),
    x
  )
})

test_that("empty inputs are handled correctly", {
  expect_equal(
    drop(log_sum_exp(numeric(0))),
    -Inf
  )

  expect_equal(
    log_sum_exp(array(numeric(0), dim = c(0, 3)), dims = 1),
    array(-Inf, dim = c(1, 3))
  )
})

test_that("NaN values propagate", {
  expect_true(is.nan(drop(log_sum_exp(c(NaN, 1)))))
})

test_that("log_sum_exp is at least as large as the maximum input", {
  x <- c(-3, 0, 2, 5)

  expect_gte(log_sum_exp(x), max(x))
})


test_that("log_sum_exp is invariant to adding a constant", {
  x <- c(-2, 0, 3)
  shift <- 100

  expect_equal(
    log_sum_exp(x + shift),
    log_sum_exp(x) + shift
  )
})

test_that("log_sum_exp is invariant to input order", {
  x <- c(-100, 0, 2, 100)

  expect_equal(
    log_sum_exp(x),
    log_sum_exp(rev(x))
  )
})

test_that("log_sum_exp reduces nonadjacent dimensions in a 4D array", {
  x <- array(seq_len(120), dim = c(2, 3, 4, 5))

  result <- log_sum_exp(x, dims = c(2, 4))

  expected <- apply(x, c(1, 3), \(z) {
    max(z) + log(sum(exp(z - max(z))))
  })

  expect_equal(drop(result), expected)
  expect_identical(dim(result), c(2L, 1L, 4L, 1L))
})

test_that("log_sum_exp handles all-negative-infinity groups", {
  x <- array(
    c(-Inf, -Inf, 1, 2, -Inf, -Inf, 3, 4),
    dim = c(2, 2, 2)
  )

  result <- log_sum_exp(x, dims = c(1, 3))

  expect_equal(result[1, 1, 1], -Inf)
  expect_equal(
    result[1, 2, 1],
    4 + log(1 + exp(-1) + exp(-2) + exp(-3))
  )
})


test_that("log_sum_exp handles a 10D array", {
  x <- array(seq_len(2^10), dim = rep(2, 10))

  result <- log_sum_exp(x, dims = c(1, 3, 5, 7, 9))

  expected <- apply(x, c(2, 4, 6, 8, 10), \(z) {
    max(z) + log(sum(exp(z - max(z))))
  })

  expect_equal(drop(result), expected)
  expect_identical(dim(result), c(1L, 2L, 1L, 2L, 1L,
                                  2L, 1L, 2L, 1L, 2L))
})

