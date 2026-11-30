# fastLogSumExp

`fastLogSumExp` provides numerically stable log-sum-exp, softmax, and log-softmax calculations for vectors, matrices, and multidimensional arrays in R.

The package supports reducing over one or multiple dimensions without requiring users to manually reshape or rearrange their data. It combines a convenient R interface with an independent C++ implementation using Rcpp.

## Features

- Numerically stable log-sum-exp calculations.
- Support for vectors, matrices, and higher-dimensional arrays.
- Reduction over one or multiple dimensions.
- Softmax and log-softmax calculations.
- An independent C++ implementation of the computationally intensive operations.

## Installation

Install the development version from GitHub:

```r
remotes::install_github("cdg58/fastLogSumExp")
```

To install from a local source directory during development:

```r
devtools::install()
```

## Functions

### `log_sum_exp()`

Computes the log-sum-exp:

$$
\log\left(\sum_{i=1}^n e^{x_i}\right)
$$

A numerically stable calculation avoids directly exponentiating large values, reducing the risk of overflow.

```r
library(fastLogSumExp)

x <- c(1, 2, 3)

log_sum_exp(x)
```

By default, the function reduces over all dimensions. Use `dims` to specify which dimensions to reduce:

```r
x <- matrix(1:12, nrow = 3)

# reduce over rows
log_sum_exp(x, dims = 1)

# reduce over columns
log_sum_exp(x, dims = 2)

# reduce over all dimensions
log_sum_exp(x)
```

### `softmax()`

Computes normalized exponential values:

```math
\mathrm{softmax}(x_i)
=
\frac{e^{x_i}}{\sum_j e^{x_j}}
```

The values sum to one within each reduction group.

```r
x <- c(1, 2, 3)

softmax(x)
```

For a matrix, softmax can be applied along rows or columns:

```r
x <- matrix(1:12, nrow = 3)

# probabilities within each column
softmax(x, dims = 1)

# probabilities within each row
softmax(x, dims = 2)
```

### `log_softmax()`

Computes the logarithm of softmax probabilities:

$$
\log\operatorname{softmax}(x_i)
=
x_i - \log\left(\sum_j e^{x_j}\right)
$$

Computing log-softmax directly avoids unnecessary exponentiation of the final probabilities.

```r
x <- c(1, 2, 3)

log_softmax(x)
```

The `dims` argument works the same way for all three functions.

## Multidimensional arrays

The package supports arrays with more than two dimensions and reductions over multiple axes.

```r
x <- array(
  seq_len(24),
  dim = c(2, 3, 4)
)

# reduce over the first and third dimensions
log_sum_exp(x, dims = c(1, 3))

# calculate softmax over the second dimension
softmax(x, dims = 2)

# calculate log-softmax over the first and third dimensions
log_softmax(x, dims = c(1, 3))
```

Reduced dimensions are retained with length one, preserving the array structure of the result.

## Numerical accuracy

The package uses numerically stable calculations to reduce the risk of overflow and loss of precision when working with large or small values.

For example:

```r
x <- c(1000, 1001, 1002)

log_sum_exp(x)

# softmax probabilities sum to one
sum(softmax(x))

# exponentiating log-softmax recovers softmax
all.equal(
  exp(log_softmax(x)),
  softmax(x)
)
```

The package includes tests for numerical accuracy, extreme values, mathematical properties, different array dimensions, and special values.

## Performance

Performance was evaluated against base R implementations and `matrixStats` where functionality overlaps. Benchmarks included matrices and three- and four-dimensional arrays, with reductions over different dimensions.

In the tested benchmark cases, `fastLogSumExp`:

- Was **1.15–1.44× faster** than the scalar base R implementation.
- Was faster than the vectorized R implementation in all tested cases.
- Had performance competitive with `matrixStats`, depending on the array and reduction.
- Used substantially less memory than the base R implementations.

| Case | Method | Median time (s) | Speedup vs. base R |
|---|---|---:|---:|
| 3D: full reduction | `fastLogSumExp` | 0.051 | 1.23× |
| 3D: reduce dimensions 1 and 3 | `fastLogSumExp` | 0.057 | 1.16× |
| 4D: full reduction | `fastLogSumExp` | 0.081 | 1.15× |
| 4D: reduce dimensions 2 and 4 | `fastLogSumExp` | 0.096 | 1.18× |
| Matrix: full reduction | `fastLogSumExp` | 0.112 | 1.19× |
| Matrix: reduce columns | `matrixStats_native` | 0.096 | 1.52× |
| Matrix: reduce columns | `fastLogSumExp` | 0.114 | 1.28× |
| Matrix: reduce rows | `matrixStats_native` | 0.086 | 1.51× |
| Matrix: reduce rows | `fastLogSumExp` | 0.090 | 1.44× |

*Median runtimes are in seconds. Speedup is relative to the scalar base R implementation. Benchmarks used 20 iterations; results depend on array size and hardware. `matrixStats_native` uses direct native matrix operations and is included as a reference.*

These results are specific to the tested array sizes and benchmark environment. The package's goal is to provide flexible multidimensional functionality with numerical stability and competitive performance, rather than to be universally faster than existing implementations.

Benchmark code and results are available in `inst/bench/`.

## Testing

Run the package tests and checks with:

```r
devtools::test()
devtools::check()
```

## Project

`fastLogSumExp` is an independent statistical software project developed for STAT 624. The package does not depend on `matrixStats`.
