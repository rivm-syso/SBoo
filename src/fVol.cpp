#include <Rcpp.h>
#include <cmath>
#include <string>

// internal C++ implementation
Rcpp::NumericVector fVol(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
) {
  const R_xlen_t n = Shortest_side.size();
  const double pi = std::acos(-1.0);
  Rcpp::NumericVector volume(n);
  
  auto value_at = [](const Rcpp::NumericVector& x, R_xlen_t i) {
    return x.size() == 1 ? x[0] : x[i];
  };
  
  for (R_xlen_t i = 0; i < n; ++i) {
    const double shortest     = value_at(Shortest_side, i);
    const double longest      = value_at(Longest_side, i);
    const double intermediate = value_at(Intermediate_side, i);
    
    const R_xlen_t si         = Shape.size() == 1 ? 0 : i;
    const bool shape_is_na    = Rcpp::CharacterVector::is_na(Shape[si]);
    SEXP s_sexp               = Shape[si];
    const std::string shape   = shape_is_na
    ? ""
    : Rcpp::as<std::string>(s_sexp);
    
    if (shape == "Ellipsoid") {
      if (R_IsNA(shortest) || R_IsNA(intermediate) || R_IsNA(longest)) {
        volume[i] = NA_REAL;
      } else {
        volume[i] = (1.0 / 6.0) * pi * longest * intermediate * shortest;
      }
    } else if (shape == "Cube" || shape == "Box" || shape == "Film") {
      if (R_IsNA(shortest) || R_IsNA(intermediate) || R_IsNA(longest)) {
        volume[i] = NA_REAL;
      } else {
        volume[i] = longest * intermediate * shortest;
      }
    } else if (shape == "Cylindric - circular" || shape == "Fiber") {
      if (R_IsNA(shortest) || R_IsNA(longest)) {
        volume[i] = NA_REAL;
      } else {
        volume[i] = pi * std::pow(shortest / 2.0, 2.0) * longest;
      }
    } else if (shape == "Cylindric - elliptic") {
      if (R_IsNA(shortest) || R_IsNA(intermediate) || R_IsNA(longest)) {
        volume[i] = NA_REAL;
      } else {
        volume[i] =
          pi * (intermediate / 2.0) * (shortest / 2.0) * longest;
      }
    } else {
      // default: sphere
      if (R_IsNA(shortest)) {
        volume[i] = NA_REAL;
      } else {
        volume[i] = (4.0 / 3.0) * pi * std::pow(shortest / 2.0, 3.0);
      }
    }
  }
  
  return volume;
}

// Optional R-visible wrapper for testing
// [[Rcpp::export]]
Rcpp::NumericVector fVol_cpp_impl(
    Rcpp::NumericVector Shortest_side,
    Rcpp::CharacterVector Shape,
    Rcpp::NumericVector Longest_side,
    Rcpp::NumericVector Intermediate_side
) {
  return fVol(Shortest_side, Shape, Longest_side, Intermediate_side);
}