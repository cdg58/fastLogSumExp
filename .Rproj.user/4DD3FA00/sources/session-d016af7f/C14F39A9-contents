# fastLogSumExp

`fastLogSumExp` provides numerically stable log-sum-exp, softmax, and log-softmax calculations for vectors and multidimensional arrays in R.

The package supports reducing over one or multiple dimensions of an array without requiring users to manually reshape or rearrange their data.

## Features

- Numerically stable log-sum-exp calculations.
- Support for vectors, matrices, and higher-dimensional arrays.
- Reduction over one or multiple dimensions.
- Softmax and log-softmax calculations.
- An independent C++ implementation of the computationally intensive log-sum-exp operation using Rcpp.

## Installation

The package is currently under development and can be installed from the local source directory:

```r
devtools::install()
```

After the package is available on GitHub, it can be installed using:

```r
remotes::install_github("YOUR-USERNAME/fastLogSumExp")
```

Replace `YOUR-USERNAME` with your GitHub username.

## Functions

### `log_sum_exp()`

Computes the log-sum-exp:

\[
\log\left(\sum_{i=1}^n e^{x_i}\right)
\]

A numerically stable calculation is important because directly exponentiating large values can cause overflow.

```r
library(fastLogSumExp)

x <- c(1, 2, 3)

log_sum_exp(x)
```

By default, the function reduces over all dimensions.

The `dims` argument specifies which dimensions to reduce:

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

\[
\operatorname{softmax}(x_i)
=
\frac{e^{x_i}}{\sum_j e^{x_j}}
\]

The resulting values represent normalized probabilities within each reduction group.

```r
x <- c(1, 2, 3)

softmax(x)
```

For a matrix, softmax can be applied separately along rows or columns:

```r
x <- matrix(1:12, nrow = 3)

# probabilities within each column
softmax(x, dims = 1)

# probabilities within each row
softmax(x, dims = 2)
```

### `log_softmax()`

Computes the logarithm of softmax probabilities:

\[
\log\operatorname{softmax}(x_i)
=
x_i - \log\left(\sum_j e^{x_j}\right)
\]

Computing log-softmax directly avoids unnecessary exponentiation of the final probabilities.

```r
x <- c(1, 2, 3)

log_softmax(x)
```

The `dims` argument works the same way as in `log_sum_exp()` and `softmax()`.

## Multidimensional arrays

The package supports arrays with more than two dimensions.

For example, consider a three-dimensional array:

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

The reduced dimensions are retained with length one, allowing the output to preserve its array structure.

## Numerical accuracy

The package uses numerically stable calculations to reduce the risk of overflow and loss of precision when working with very large or small values.

The implementation is tested using extreme values, special values, and mathematical properties of log-sum-exp and softmax.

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

## Testing

The package includes tests for:

- Numerical accuracy and extreme values.
- Mathematical properties of log-sum-exp and softmax.
- Vectors, matrices, and multidimensional arrays.
- Reduction over one or multiple dimensions.
- Special values, including infinities and missing values.

The package can be checked using:

```r
devtools::test()
devtools::check()
```

## Performance

Performance is evaluated by comparing `fastLogSumExp` with existing approaches in R, including `matrixStats` where functionality overlaps and base R implementations using `apply()`.

Benchmarks examine different array sizes and dimensions, as well as different reduction axes.

The goal is to provide flexible multidimensional functionality while maintaining numerical stability and competitive computational performance.

## Project

`fastLogSumExp` is a statistical software project developed for STAT 624.

The package is an independent implementation and does not depend on `matrixStats`.
