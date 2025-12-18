## ----eval = FALSE-------------------------------------------------------------
#  # Install from source (if not already installed)
#  # install.packages("SA25204142")
#  
#  library(SA25204142)

## ----eval = FALSE-------------------------------------------------------------
#  # Load calibration dataset (no drift)
#  data(calibration_data)
#  
#  # Load test dataset (with drift)
#  data(test_data)
#  
#  # Load combined dataset (calibration + test)
#  data(sim_data)
#  
#  # Inspect the structure and preview the data
#  str(sim_data)
#  head(sim_data)
#  

## ----eval = FALSE-------------------------------------------------------------
#  # Extract calibration and test samples
#  X_cal <- sim_data$value[sim_data$data_type == "calibration"]
#  X_test <- sim_data$value[sim_data$data_type == "test"]
#  
#  # Run CUSUM-SPC drift detection
#  # Default parameters: k = 0.5, confidence level = 0.9973
#  result <- spc_cusum_detect(X_cal, X_test)
#  

## ----eval = FALSE-------------------------------------------------------------
#  # False alarm rate and Average Run Length (ARL)
#  result$stats

## ----eval = FALSE-------------------------------------------------------------
#  # First few samples
#  head(result$result_df)
#  
#  # Last few samples
#  tail(result$result_df)

## ----eval = FALSE-------------------------------------------------------------
#  # Display the CUSUM-SPC chart
#  print(result$spc_plot)

