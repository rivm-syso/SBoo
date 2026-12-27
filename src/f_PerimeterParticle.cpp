#include <Rcpp.h>
#include <cmath>
#include <string>

Rcpp::NumericVector f_PerimeterParticle(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
) {
  const R_xlen_t n = Shortest_side.size();
  const double pi = std::acos(-1.0);
  Rcpp::NumericVector perimeter(n);
  
  auto value_at = [](const Rcpp::NumericVector& x, R_xlen_t i) {
    return x.size() == 1 ? x[0] : x[i];
  };
  
  for (R_xlen_t i = 0; i < n; ++i) {
    const double shortest     = value_at(Shortest_side, i);
    const double longest      = value_at(Longest_side, i);
    const double intermediate = value_at(Intermediate_side, i);
    
    const R_xlen_t shape_i    = Shape.size() == 1 ? 0 : i;
    const bool shape_is_na    = Rcpp::CharacterVector::is_na(Shape[shape_i]);
    SEXP s_sexp               = Shape[shape_i];
    const std::string shape   = shape_is_na
    ? ""
    : Rcpp::as<std::string>(s_sexp);
    
    if (shape_is_na || shape == "Sphere") {
      if (R_IsNA(shortest)) {
        perimeter[i] = NA_REAL;
      } else {
        perimeter[i] = pi * shortest;
      }
    } else if (shape == "Ellipsoid") {
      if (R_IsNA(longest) || R_IsNA(intermediate)) {
        perimeter[i] = NA_REAL;
      } else {
        const double a = longest      / 2.0;
        const double b = intermediate / 2.0;
        perimeter[i] = pi *
          (3.0 * (a + b) - std::sqrt((3.0 * a + b) * (a + 3.0 * b)));
      }
    } else if (shape == "Cube" || shape == "Box" || shape == "Film") {
      if (R_IsNA(longest) || R_IsNA(intermediate)) {
        perimeter[i] = NA_REAL;
      } else {
        perimeter[i] = 2.0 * longest + 2.0 * intermediate;
      }
    } else if (shape == "Cylindric - circular" || shape == "Fiber") {
      if (R_IsNA(shortest)) {
        perimeter[i] = NA_REAL;
      } else {
        perimeter[i] = pi * shortest;
      }
    } else if (shape == "Cylindric - elliptic") {
      if (R_IsNA(longest) || R_IsNA(intermediate)) {
        perimeter[i] = NA_REAL;
      } else {
        const double a = longest      / 2.0;
        const double b = intermediate / 2.0;
        perimeter[i] = pi *
          (3.0 * (a + b) - std::sqrt((3.0 * a + b) * (a + 3.0 * b)));
      }
    } else {
      perimeter[i] = NA_REAL;
    }
  }
  
  return perimeter;
}

// [[Rcpp::export]]
Rcpp::NumericVector f_PerimeterParticle_cpp_impl(
    Rcpp::NumericVector Shortest_side,
    Rcpp::CharacterVector Shape,
    Rcpp::NumericVector Longest_side,
    Rcpp::NumericVector Intermediate_side
) {
  return f_PerimeterParticle(
    Shortest_side, Shape, Longest_side, Intermediate_side
  );
}