test_that("log_sum_exp is at least the maximum input", {
  set.seed(624)

  for (i in seq_len(20)) {
    x <- rnorm(sample(2:100, 1), mean = 0, sd = 100)

    result <- log_sum_exp(x)

    expect_true(all(as.vector(result) >= max(x)))
  }
})

test_that("log_sum_exp satisfies the maximum property across dimensions", {
  set.seed(624)

  x <- array(rnorm(120, mean = 0, sd = 100), dim = c(3, 4, 10))

  result <- log_sum_exp(x, dims = c(1, 3))
  group_max <- apply(x, 2, max)

  expect_true(all(as.vector(result) >= group_max))
})

test_that("softmax probabilities sum to one", {
  set.seed(624)

  for (i in seq_len(20)) {
    x <- array(
      rnorm(120, mean = 0, sd = 100),
      dim = c(3, 4, 10)
    )

    result <- softmax(x, dims = c(1, 3))
    group_sums <- apply(result, 2, sum)

    expect_equal(
      as.vector(group_sums),
      rep(1, 4),
      tolerance = 1e-12
    )
  }
})

test_that("exp of log_softmax equals softmax", {
  set.seed(624)

  for (i in seq_len(20)) {
    x <- array(
      rnorm(120, mean = 0, sd = 100),
      dim = c(3, 4, 10)
    )

    softmax_result <- softmax(x, dims = c(1, 3))
    log_softmax_result <- log_softmax(x, dims = c(1, 3))

    expect_equal(
      exp(log_softmax_result),
      softmax_result,
      tolerance = 1e-12
    )
  }
})
