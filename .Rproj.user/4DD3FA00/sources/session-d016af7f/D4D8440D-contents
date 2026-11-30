test_that("softmax normalizes along selected dimensions", {
  x <- array(
    c(1, 2, 3, 1, 3, 2, 4, 1, 2, 0, 0, 0),
    dim = c(3, 2, 2)
  )

  result <- softmax(x, dims = 1)

  expect_equal(
    apply(result, c(2, 3), sum),
    matrix(1, nrow = 2, ncol = 2)
  )
})


test_that("softmax handles infinite values", {
  expect_equal(
    as.vector(softmax(c(Inf, 1))),
    c(1, 0)
  )

  expect_equal(
    as.vector(softmax(c(Inf, Inf, 1))),
    c(0.5, 0.5, 0)
  )

  expect_equal(
    as.vector(softmax(c(-Inf, -Inf))),
    c(0.5, 0.5)
  )
})


test_that("softmax propagates NA within a reduction group", {
  x <- matrix(c(1, NA, 3, 4), nrow = 2)

  result <- softmax(x, dims = 1)

  expect_true(all(is.na(result[, 1])))
  expect_equal(
    result[, 2],
    c(1 / (1 + exp(1)), 1 / (1 + exp(-1)))
  )
})

test_that("softmax propagates NaN within a reduction group", {
  x <- matrix(c(1, NaN, 3, 4), nrow = 2)

  result <- softmax(x, dims = 1)

  expect_true(all(is.nan(result[, 1])))
  expect_equal(
    result[, 2],
    c(1 / (1 + exp(1)), 1 / (1 + exp(-1)))
  )
})

test_that("softmax is invariant to adding a constant", {
  x <- array(seq_len(24), dim = c(2, 3, 4))

  expect_equal(
    softmax(x, dims = 1),
    softmax(x + 1000, dims = 1)
  )
})

test_that("softmax normalizes over nonadjacent dimensions", {
  x <- array(seq_len(120), dim = c(2, 3, 4, 5))

  result <- softmax(x, dims = c(2, 4))

  sums <- apply(result, c(1, 3), sum)

  expect_equal(sums, matrix(1, nrow = 2, ncol = 4))
  expect_identical(dim(result), c(2L, 3L, 4L, 5L))
})

test_that("softmax normalizes along dimension 2", {
  x <- array(seq_len(24), dim = c(2, 3, 4))

  result <- softmax(x, dims = 2)

  sums <- apply(result, c(1, 3), sum)

  expect_equal(sums, matrix(1, nrow = 2, ncol = 4))
  expect_identical(dim(result), dim(x))
})

test_that("softmax is numerically stable for extreme finite values", {
  expected <- c(
    1 / (1 + exp(1)),
    1 / (1 + exp(-1))
  )

  expect_equal(
    as.vector(softmax(c(1000, 1001))),
    expected
  )

  expect_equal(
    as.vector(softmax(c(-1001, -1000))),
    expected
  )
})

test_that("softmax handles singleton and all-negative-infinity groups", {
  x <- matrix(
    c(-Inf, -Inf, 2, 5, 3, 5),
    nrow = 2
  )

  result <- softmax(x, dims = 1)

  expect_equal(result[, 1], c(0.5, 0.5))
  expect_equal(result[, 2], c(
    1 / (1 + exp(3)),
    1 / (1 + exp(-3))
  ))
  expect_equal(result[, 3], c(
    1 / (1 + exp(2)),
    1 / (1 + exp(-2))
  ))
})

test_that("softmax handles singleton reduction groups", {
  x <- array(c(-Inf, 2, 1000), dim = c(1, 3))

  expect_equal(
    softmax(x, dims = 1),
    array(1, dim = c(1, 3))
  )
})
