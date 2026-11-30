#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>

using namespace Rcpp;

// update a running log-sum-exp accumulator
// value must be finite; callers handle special values separately
void update_log_sum_exp(
    double value,
    double& current_max,
    double& exponential_sum
) {
  if (current_max == R_NegInf) {
    current_max = value;
    exponential_sum = 1.0;
  } else if (value > current_max) {
    // rescale the existing sum when a new maximum is found
    exponential_sum =
      exponential_sum * std::exp(current_max - value) + 1.0;

    current_max = value;
  } else {
    exponential_sum += std::exp(value - current_max);
  }
}

// calculate log-sum-exp for a contiguous block
double log_sum_exp_contiguous(const double* values, R_xlen_t n) {
  double current_max = R_NegInf;
  double exponential_sum = 0.0;

  bool has_na = false;
  bool has_nan = false;
  bool has_positive_inf = false;

  for (R_xlen_t i = 0; i < n; i++) {
    double value = values[i];

    if (R_IsNA(value)) {
      has_na = true;
    } else if (R_IsNaN(value)) {
      has_nan = true;
    } else if (value == R_PosInf) {
      has_positive_inf = true;
    } else if (value != R_NegInf) {
      update_log_sum_exp(value, current_max, exponential_sum);
    }
  }

  if (has_na) {
    return NA_REAL;
  } else if (has_nan) {
    return R_NaN;
  } else if (has_positive_inf) {
    return R_PosInf;
  } else if (current_max == R_NegInf) {
    return R_NegInf;
  }

  return current_max + std::log(exponential_sum);
}

// accumulate log-sum-exp values by output group
void log_sum_exp_strided(
    const double* x,
    double* output,
    const IntegerVector& x_dim,
    const std::vector<R_xlen_t>& output_stride,
    const std::vector<bool>& reduce,
    R_xlen_t output_size,
    R_xlen_t input_size
) {
  std::vector<double> current_max(output_size, R_NegInf);
  std::vector<double> exponential_sum(output_size, 0.0);

  std::vector<bool> has_na(output_size, false);
  std::vector<bool> has_nan(output_size, false);
  std::vector<bool> has_positive_inf(output_size, false);

  std::vector<R_xlen_t> coordinates(x_dim.size(), 0);

  // dimension 1 is retained, so each contiguous input run maps to output groups
  R_xlen_t run_size = x_dim[0];
  R_xlen_t n_runs = run_size > 0 ? input_size / run_size : 0;

  for (R_xlen_t run = 0; run < n_runs; run++) {
    // determine the output group corresponding to the start of this run
    R_xlen_t output_base = 0;

    for (int d = 1; d < static_cast<int>(x_dim.size()); d++) {
      if (!reduce[d]) {
        output_base += coordinates[d] * output_stride[d];
      }
    }

    // process the contiguous input run
    R_xlen_t input_base = run * run_size;

    for (R_xlen_t j = 0; j < run_size; j++) {
      R_xlen_t output_index = output_base + j;
      double value = x[input_base + j];

      if (R_IsNA(value)) {
        has_na[output_index] = true;
      } else if (R_IsNaN(value)) {
        has_nan[output_index] = true;
      } else if (value == R_PosInf) {
        has_positive_inf[output_index] = true;
      } else if (value != R_NegInf) {
        update_log_sum_exp(
          value,
          current_max[output_index],
                     exponential_sum[output_index]
        );
      }
    }

    // advance coordinates through dimensions after dimension 1
    for (int d = 1; d < static_cast<int>(x_dim.size()); d++) {
      coordinates[d]++;

      if (coordinates[d] < x_dim[d]) {
        break;
      }

      coordinates[d] = 0;
    }
  }

  // finalize each output group
  for (R_xlen_t i = 0; i < output_size; i++) {
    if (has_na[i]) {
      output[i] = NA_REAL;
    } else if (has_nan[i]) {
      output[i] = R_NaN;
    } else if (has_positive_inf[i]) {
      output[i] = R_PosInf;
    } else if (current_max[i] == R_NegInf) {
      output[i] = R_NegInf;
    } else {
      output[i] = current_max[i] + std::log(exponential_sum[i]);
    }
  }
}

// [[Rcpp::export]]
NumericVector log_sum_exp_cpp(
    NumericVector x,
    IntegerVector x_dim,
    IntegerVector dims
) {
  int n_dims = x_dim.size();

  std::vector<bool> reduce(n_dims, false);

  for (int d : dims) {
    reduce[d - 1] = true;
  }

  // calculate input and output strides
  std::vector<R_xlen_t> input_stride(n_dims);
  std::vector<R_xlen_t> output_stride(n_dims, 0);

  R_xlen_t output_size = 1;

  for (int d = 0; d < n_dims; d++) {
    input_stride[d] = d == 0
    ? 1
    : input_stride[d - 1] * x_dim[d - 1];

    if (!reduce[d]) {
      output_stride[d] = output_size;
      output_size *= x_dim[d];
    }
  }

  NumericVector result(output_size);

  // use direct accumulation when dimension 1 is retained
  if (n_dims > 0 && !reduce[0]) {
    log_sum_exp_strided(
      REAL(x),
      REAL(result),
      x_dim,
      output_stride,
      reduce,
      output_size,
      x.size()
    );

    return result;
  }

  // find the contiguous reduced block beginning at dimension 1
  int block_start_dim = -1;
  int block_end_dim = -1;

  R_xlen_t block_size = 1;

  if (n_dims > 0 && reduce[0]) {
    block_start_dim = 0;
    block_end_dim = 0;

    // the block must start at dimension 1 and include consecutive reduced dimensions
    for (int d = 1; d < n_dims; d++) {
      if (reduce[d]) {
        block_end_dim = d;
      } else {
        break;
      }
    }

    for (int d = block_start_dim; d <= block_end_dim; d++) {
      block_size *= x_dim[d];
    }
  }

  // collect reduced dimensions outside the contiguous block
  std::vector<int> outer_reduced_dims;
  R_xlen_t outer_reduction_size = 1;

  for (int d = 0; d < n_dims; d++) {
    bool in_block =
      block_start_dim != -1 &&
      d >= block_start_dim &&
      d <= block_end_dim;

    if (reduce[d] && !in_block) {
      outer_reduced_dims.push_back(d);
      outer_reduction_size *= x_dim[d];
    }
  }

  // process one output group at a time
  for (R_xlen_t group = 0; group < output_size; group++) {
    // find the first input position for this output group
    R_xlen_t base_index = 0;

    for (int d = 0; d < n_dims; d++) {
      if (!reduce[d]) {
        R_xlen_t coordinate =
          (group / output_stride[d]) % x_dim[d];

        base_index += coordinate * input_stride[d];
      }
    }

    double current_max = R_NegInf;
    double exponential_sum = 0.0;

    bool has_na = false;
    bool has_nan = false;
    bool has_positive_inf = false;

    std::vector<int> coordinate(outer_reduced_dims.size(), 0);
    R_xlen_t outer_offset = 0;

    // combine contiguous blocks across the remaining reduced dimensions
    for (R_xlen_t block = 0;
         block < outer_reduction_size;
         block++) {
      double block_value = R_NegInf;

      if (block_size > 0) {
        R_xlen_t block_index = base_index + outer_offset;

        block_value = log_sum_exp_contiguous(
          x.begin() + block_index,
          block_size
        );
      }

      // preserve special-value precedence across blocks
      if (R_IsNA(block_value)) {
        has_na = true;
      } else if (R_IsNaN(block_value)) {
        has_nan = true;
      } else if (block_value == R_PosInf) {
        has_positive_inf = true;
      } else if (block_value != R_NegInf) {
        update_log_sum_exp(
          block_value,
          current_max,
          exponential_sum
        );
      }

      // advance through the reduced dimensions outside the block
      for (std::size_t k = 0;
           k < outer_reduced_dims.size();
           k++) {
        int d = outer_reduced_dims[k];

        if (coordinate[k] + 1 < x_dim[d]) {
          coordinate[k]++;
          outer_offset += input_stride[d];
          break;
        }

        coordinate[k] = 0;

        outer_offset -=
          static_cast<R_xlen_t>(x_dim[d] - 1) *
          input_stride[d];
      }
    }

    // finalize this output group
    if (has_na) {
      result[group] = NA_REAL;
    } else if (has_nan) {
      result[group] = R_NaN;
    } else if (has_positive_inf) {
      result[group] = R_PosInf;
    } else if (current_max == R_NegInf) {
      result[group] = R_NegInf;
    } else {
      result[group] =
        current_max + std::log(exponential_sum);
    }
  }

  return result;
}
