#include <Rcpp.h>
using namespace Rcpp;

//' @title Calculate CUSUM Statistics via Rcpp
//' @name cpp_cusum
//' @description Fast computation of CUSUM+ (upward drift) and CUSUM- (downward drift) for standardized time series data, implemented in C++ for efficiency.
//' @param Z_all NumericVector. Standardized time series data (mean=0, sd=1), no missing values.
//' @param k double. Reference value for CUSUM calculation (default = 0.5, balances sensitivity and false alarm rate).
//' @return A list containing two NumericVector elements:
//' \item{cusum_plus}{CUSUM+ statistics (detect upward drift)}
//' \item{cusum_minus}{CUSUM- statistics (detect downward drift)}
//' @examples
//' \dontrun{
//'   set.seed(123)
//'   Z_all <- rnorm(100, mean=0, sd=1)
//'   cusum_result <- cpp_cusum(Z_all, k=0.5)
//'   head(cusum_result$cusum_plus)
//'   head(cusum_result$cusum_minus)
//' }
//' @export
// [[Rcpp::export]]
List cpp_cusum(NumericVector Z_all, double k = 0.5) {
   // Get length of input data (number of time series samples)
   int n = Z_all.size();
   
   // Input validation: prevent empty data (critical for iteration)
   if (n == 0) stop("Standardized data cannot be empty!");
   
   // Initialize CUSUM result vectors (same length as input)
   NumericVector cusum_plus(n);  // CUSUM+ for upward drift detection
   NumericVector cusum_minus(n); // CUSUM- for downward drift detection
   
   // Initialize first sample (t=1, initial value = 0)
   cusum_plus[0] = std::max(0.0, Z_all[0] - k);
   cusum_minus[0] = std::max(0.0, -Z_all[0] - k);
   
   // Iterative calculation (t=2 to n, recursive CUSUM formula)
   for (int t = 1; t < n; t++) {
     cusum_plus[t] = std::max(0.0, cusum_plus[t-1] + Z_all[t] - k);
     cusum_minus[t] = std::max(0.0, cusum_minus[t-1] - Z_all[t] - k);
   }
   
   // Return R-compatible list with named elements
   return List::create(
     Named("cusum_plus") = cusum_plus,
     Named("cusum_minus") = cusum_minus
   );
 }