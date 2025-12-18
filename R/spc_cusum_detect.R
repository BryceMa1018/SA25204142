#' @title CUSUM-SPC Drift Detection
#' @description Main workflow for CUSUM (Cumulative Sum) based Statistical Process Control (SPC), 
#' including data standardization, CUSUM calculation (via Rcpp), control limit estimation, 
#' anomaly marking (false alarm/drift), and visualization of SPC chart.
#' @param X_cal Numeric vector. Raw calibration data (no drift, used to estimate control limits).
#' @param X_test Numeric vector. Raw test data (potential drift, to be detected).
#' @param k Numeric. Reference value for CUSUM calculation (default = 0.5, balances sensitivity and false alarm rate).
#' @param conf_level Numeric. Confidence level for control limit (default = 0.9973, corresponding to 3-sigma).
#' @param u_max Numeric. Maximum value of the grid for control limit calculation (default = 10).
#' @param n_points Integer. Number of grid points for control limit calculation (default = 1000).
#' @param tol Numeric. Convergence tolerance for iterative control limit calculation (default = 1e-6).
#' @param max_iter Integer. Maximum iteration times for control limit calculation (default = 100).
#' @return A list containing three elements:
#' \item{spc_plot}{ggplot object. CUSUM-SPC chart with control limits and anomaly marks.}
#' \item{stats}{Numeric vector. Evaluation metrics: false alarm rate and ARL (Average Run Length).}
#' \item{result_df}{Data frame. Detailed results including raw/standardized values, CUSUM statistics, and anomaly marks.}
#' @examples
#' \dontrun{
#'     # Generate simulated data (calibration: no drift, test: upward drift)
#'     set.seed(123)
#'     X_cal <- rnorm(50, mean = 0, sd = 1)
#'     X_test <- rnorm(50, mean = 0.5, sd = 1)
#'     # Run CUSUM-SPC drift detection
#'     result <- spc_cusum_detect(X_cal, X_test, k = 0.5, conf_level = 0.9973)
#'     # Print key metrics
#'     cat("False Alarm Rate: ", result$stats["false_alarm_rate"], "\n")
#'     cat("ARL: ", result$stats["arl"], "\n")
#'     # Display SPC chart
#'     print(result$spc_plot)
#' }
#' @export
spc_cusum_detect <- function(X_cal, X_test, k = 0.5, conf_level = 0.9973,
                             u_max = 10, n_points = 1000, tol = 1e-6, max_iter = 100) {
  # Step 1: Input validation
  if (!is.vector(X_cal) || !is.numeric(X_cal)) stop("X_cal must be a numeric vector!")
  if (!is.vector(X_test) || !is.numeric(X_test)) stop("X_test must be a numeric vector!")
  if (anyNA(X_cal) || anyNA(X_test)) stop("Data cannot contain missing values!")
  if (length(X_cal) < 10) warning("Calibration set has too few samples. Empirical distribution may be inaccurate.")
  
  # Step 2: Standardization (using calibration set parameters)
  mu_cal <- base::mean(X_cal)
  sd_cal <- stats::sd(X_cal)
  Z_cal <- (X_cal - mu_cal) / sd_cal
  Z_test <- (X_test - mu_cal) / sd_cal
  Z_all <- c(Z_cal, Z_test)
  n1 <- length(Z_cal)  # Size of calibration set
  n2 <- length(Z_test) # Size of test set
  
  # Step 3: Calculate continuous CUSUM statistics via Rcpp function
  cusum_result <- cpp_cusum(Z_all, k)
  cusum_plus <- cusum_result$cusum_plus
  cusum_minus <- cusum_result$cusum_minus
  
  # Step 4: Calculate control limits
  ucl_result <- calc_ucl_empirical(Z_cal, k, conf_level, u_max, n_points, tol, max_iter)
  ucl_plus <- ucl_result$ucl_plus
  ucl_minus <- ucl_result$ucl_minus
  
  # Step 5: Mark false alarms and drift samples (拆分标记逻辑)
  # Calibration set (first n1 samples): false alarm
  false_alarm_plus <- cusum_plus[1:n1] > ucl_plus  # CUSUM+超上限的误检点
  false_alarm_minus <- cusum_minus[1:n1] > ucl_minus # CUSUM-超上限的误检点
  false_alarm <- false_alarm_plus | false_alarm_minus # 总误检标记（保留原逻辑）
  
  # Test set (last n2 samples): drift
  drift_plus <- cusum_plus[(n1+1):(n1+n2)] > ucl_plus  # CUSUM+超上限的漂移点
  drift_minus <- cusum_minus[(n1+1):(n1+n2)] > ucl_minus # CUSUM-超上限的漂移点
  drift_flag <- drift_plus | drift_minus # 总漂移标记（保留原逻辑）
  first_drift <- base::which(drift_flag)[1]  # First drift position (index within test set)
  
  # Step 6: Calculate evaluation metrics
  false_alarm_rate <- base::sum(false_alarm) / n1  # False alarm rate
  arl <- base::ifelse(base::is.na(first_drift), n2, first_drift)  # ARL (average run length)
  
  sample_id <- 1:(n1+n2)
  # Step 7: Organize result data frame (新增拆分后的标记列)
  result_df <- base::data.frame(
    sample_id = 1:(n1+n2),
    original_value = c(X_cal, X_test),
    standardized_value = Z_all,
    cusum_plus = cusum_plus,
    cusum_minus = cusum_minus,
    data_type = base::factor(base::rep(c("calibration", "test"), c(n1, n2))),
    false_alarm = false_alarm,
    false_alarm_plus = c(false_alarm_plus, base::rep(FALSE, n2)), # CUSUM+误检
    false_alarm_minus = c(false_alarm_minus, base::rep(FALSE, n2)), # CUSUM-误检
    drift = drift_flag,
    drift_plus = c(base::rep(FALSE, n1), drift_plus), # CUSUM+漂移
    drift_minus = c(base::rep(FALSE, n1), drift_minus) # CUSUM-漂移
  )
  
  # Step 8: Plot SPC chart (核心修改：拆分异常点标记)
  spc_plot <- ggplot2::ggplot(result_df, ggplot2::aes(x = sample_id)) +
    # CUSUM curves
    ggplot2::geom_line(ggplot2::aes(y = cusum_plus, color = "CUSUM+"), linewidth = 0.8) +
    ggplot2::geom_line(ggplot2::aes(y = -cusum_minus, color = "CUSUM-"), linewidth = 0.8) +  # Negate CUSUM-
    # Control limits (horizontal dashed lines)
    ggplot2::geom_hline(ggplot2::aes(yintercept = ucl_plus, color = "UCL+"), linetype = "dashed", linewidth = 0.8) +
    ggplot2::geom_hline(ggplot2::aes(yintercept = -ucl_minus, color = "UCL-"), linetype = "dashed", linewidth = 0.8) +  # Negate UCL-
    # 标记误检点：仅给超出的统计量画红点
    ggplot2::geom_point(data = base::subset(result_df, false_alarm_plus), ggplot2::aes(y = cusum_plus), color = "red", size = 3) +
    ggplot2::geom_point(data = base::subset(result_df, false_alarm_minus), ggplot2::aes(y = -cusum_minus), color = "red", size = 3) +
    # 标记漂移点：仅给超出的统计量画黄点
    ggplot2::geom_point(data = base::subset(result_df, drift_plus), ggplot2::aes(y = cusum_plus), color = "orange", size = 3) +
    ggplot2::geom_point(data = base::subset(result_df, drift_minus), ggplot2::aes(y = -cusum_minus), color = "orange", size = 3) +
    # Separator between calibration and test sets
    ggplot2::geom_vline(xintercept = n1, color = "black", linetype = "solid", linewidth = 0.5) +
    ggplot2::annotate("text", x = n1/2, y = base::max(cusum_plus, ucl_plus)*0.9, label = "Calibration", size = 4) +
    ggplot2::annotate("text", x = n1 + n2/2, y = base::max(cusum_plus, ucl_plus)*0.9, label = "Test", size = 4) +
    # Labels and theme
    ggplot2::labs(
      y = "CUSUM Value (CUSUM- negated)",
      title = "CUSUM-SPC Drift Detection Chart",
      subtitle = base::paste0("Confidence Level: ", conf_level, " | False Alarm Rate: ", base::round(false_alarm_rate, 4), " | ARL: ", arl),
      color = "Indicator"
    ) +
    ggplot2::scale_color_manual(
      values = c("CUSUM+" = "blue", "CUSUM-" = "green", "UCL+" = "red", "UCL-" = "darkgreen")
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5), plot.subtitle = ggplot2::element_text(hjust = 0.5))
  
  # Step 9: Return results
  return(base::list(
    spc_plot = spc_plot,
    stats = base::c(false_alarm_rate = false_alarm_rate, arl = arl),
    result_df = result_df
  ))
}

#' @title Calibration dataset (no drift) for CUSUM-SPC
#' @name calibration_data
#' @description A numeric vector of calibration data (50 samples) generated from normal distribution N(0,1), used to estimate empirical control limits for CUSUM-SPC drift detection.
#' @format A numeric vector with 50 elements (mean = 0, sd = 1).
#' @examples
#' \dontrun{
#' data(calibration_data)
#' # 查看校准数据基本统计量
#' mean(calibration_data)
#' sd(calibration_data)
#' }
NULL

#' @title Test dataset (upward drift) for CUSUM-SPC
#' @name test_data
#' @description A numeric vector of test data (50 samples) generated from normal distribution N(0.5,1), containing artificial upward drift for validating CUSUM-SPC drift detection performance.
#' @format A numeric vector with 50 elements (mean = 0.5, sd = 1).
#' @examples
#' \dontrun{
#' data(test_data)
#' # 查看测试数据基本统计量
#' mean(test_data)
#' sd(test_data)
#' }
NULL

#' @title Combined simulated dataset for CUSUM-SPC
#' @name sim_data
#' @description A data frame combining calibration (no drift) and test (upward drift) data, with sample index, raw values, data type labels, and true mean for validation.
#' @format A data frame with 100 rows and 4 columns:
#' \itemize{
#'   \item sample_id: Integer, sequential sample index (1 to 100).
#'   \item value: Numeric, raw data value (calibration: N(0,1), test: N(0.5,1)).
#'   \item data_type: Factor, "calibration" (first 50 rows) or "test" (last 50 rows).
#'   \item true_mean: Numeric, true mean of the subset (0 for calibration, 0.5 for test).
#' }
#' @examples
#' \dontrun{
#' data(sim_data)
#' # 提取校准/测试子集
#' X_cal <- sim_data$value[sim_data$data_type == "calibration"]
#' X_test <- sim_data$value[sim_data$data_type == "test"]
#' # 运行漂移检测
#' result <- spc_cusum_detect(X_cal, X_test)
#' }
NULL


#' @title Simulated dataset for CUSUM-SPC drift detection
#' @name simulated_data
#' @description This simulated dataset contains calibration data (no drift) and test data (upward drift) for validating the driftdetect package.
#' @examples
#' \dontrun{
#' data(simulated_data)
#' X_cal <- simulated_data$value[simulated_data$data_type == "calibration"]
#' X_test <- simulated_data$value[simulated_data$data_type == "test"]
#' result <- spc_cusum_detect(X_cal, X_test)
#' }
NULL

#' @import ggplot2
#' @importFrom Rcpp evalCpp
#' @importFrom stats ecdf density convolve approx sd 
#' @useDynLib SA25204142, .registration = TRUE
NULL


