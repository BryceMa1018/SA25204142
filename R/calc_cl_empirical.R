#' @title Calculate Empirical Control Limits for CUSUM
#' @description Solve the integral equation of CUSUM tail probability via iterative convolution, 
#' and return upper control limits (UCL) for CUSUM+ (upward drift) and CUSUM- (downward drift) 
#' based on the empirical distribution of calibration data.
#' @param Z_cal Numeric vector. Standardized calibration data (no drift, mean=0, sd=1).
#' @param k Numeric. Reference value for CUSUM calculation (default = 0.5, balances sensitivity and false alarm rate).
#' @param conf_level Numeric. Confidence level for control limit (default = 0.9973, corresponding to 3-sigma).
#' @param u_max Numeric. Maximum value of the grid (default = 10, covers effective domain of CUSUM values).
#' @param n_points Integer. Number of grid points (default = 1000, balances precision and computation efficiency).
#' @param tol Numeric. Convergence tolerance for iterative calculation (default = 1e-6).
#' @param max_iter Integer. Maximum iteration times (default = 100, prevents infinite loop).
#' @return A list containing two non-negative numeric elements:
#' \item{ucl_plus}{UCL for CUSUM+ (detect upward drift)}
#' \item{ucl_minus}{UCL for CUSUM- (detect downward drift)}
#' @examples
#' \dontrun{
#'     # Generate standardized calibration data (no drift)
#'     set.seed(123)
#'     Z_cal <- rnorm(50, mean = 0, sd = 1)
#'     # Calculate control limits
#'     ucl_result <- calc_ucl_empirical(Z_cal, k = 0.5, conf_level = 0.9973)
#'     # Print results
#'     cat("UCL for CUSUM+: ", ucl_result$ucl_plus, "\n")
#'     cat("UCL for CUSUM-: ", ucl_result$ucl_minus, "\n")
#' }
#' @export
calc_ucl_empirical <- function(Z_cal, k = 0.5, conf_level = 0.9973, 
                               u_max = 10, n_points = 1000, tol = 1e-6, max_iter = 100) {
  # Step 1: Generate empirical CDF and PDF of calibration data
  emp_cdf <- stats::ecdf(Z_cal)
  emp_pdf <- stats::density(Z_cal, from = -u_max - k, to = u_max + k)  # Cover convolution range
  
  # Modified 1: PDF interpolation (remove duplicates + sort)
  pdf_fun <- function(x) {
    # Remove duplicates and sort x (critical for approx())
    unique_idx <- !duplicated(emp_pdf$x)
    unique_x <- emp_pdf$x[unique_idx]
    unique_y <- emp_pdf$y[unique_idx]
    sorted_idx <- order(unique_x)  # Ensure x is sorted
    sorted_x <- unique_x[sorted_idx]
    sorted_y <- unique_y[sorted_idx]
    # Interpolation with clean x
    stats::approx(sorted_x, sorted_y, xout = x, rule = 2)$y
  }
  
  # Step 2: Generate solution grid
  u_grid <- seq(0, u_max, length.out = n_points)
  du <- u_grid[2] - u_grid[1]
  tail_prob <- 1 - conf_level
  
  # Step 3: Solve UCL+ for CUSUM+
  p_old <- 1 - emp_cdf(u_grid + k)
  for (iter in 1:max_iter) {
    f_vec <- pdf_fun((u_grid + k) - rev(u_grid))
    conv <- stats::convolve(f_vec, p_old, type = "open") * du
    p_new <- 1 - emp_cdf(u_grid + k) + conv[1:n_points]
    if (max(abs(p_new - p_old), na.rm = TRUE) < tol) break
    p_old <- p_new
  }
  if (iter == max_iter) warning("CUSUM+ control limit iteration not fully converged. Increase max_iter.")
  # Modified 2: UCL+ interpolation (remove duplicates + sort)
  unique_p_new <- unique(p_new)
  unique_u_grid <- u_grid[!duplicated(p_new)]
  sorted_p_idx <- order(unique_p_new)
  ucl_plus <- stats::approx(
    x = unique_p_new[sorted_p_idx],
    y = unique_u_grid[sorted_p_idx],
    xout = tail_prob,
    rule = 2
  )$y
  
  # Step 4: Solve UCL- for CUSUM-
  hat_p_old <- emp_cdf(-k - u_grid)
  for (iter in 1:max_iter) {
    f_vec_minus <- pdf_fun(rev(u_grid) - k - u_grid)
    conv_minus <- stats::convolve(f_vec_minus, hat_p_old, type = "open") * du
    hat_p_new <- emp_cdf(-k - u_grid) + conv_minus[1:n_points]
    if (max(abs(hat_p_new - hat_p_old), na.rm = TRUE) < tol) break
    hat_p_old <- hat_p_new
  }
  if (iter == max_iter) warning("CUSUM- control limit iteration not fully converged. Increase max_iter.")
  # Modified 3: UCL- interpolation (remove duplicates + sort)
  unique_hat_p_new <- unique(hat_p_new)
  unique_u_grid_minus <- u_grid[!duplicated(hat_p_new)]
  sorted_hat_p_idx <- order(unique_hat_p_new)
  ucl_minus <- stats::approx(
    x = unique_hat_p_new[sorted_hat_p_idx],
    y = unique_u_grid_minus[sorted_hat_p_idx],
    xout = tail_prob,
    rule = 2
  )$y
  
  # Ensure control limits are non-negative
  return(list(
    ucl_plus = max(ucl_plus, 0),
    ucl_minus = max(ucl_minus, 0)
  ))
}