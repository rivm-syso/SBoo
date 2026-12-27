#include <Rcpp.h>
#include <cmath>
#include <string>

Rcpp::NumericVector f_SurfaceAreaParticle(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
) {
  const R_xlen_t n = Shortest_side.size();
  const double pi = std::acos(-1.0);
  Rcpp::NumericVector area(n);
  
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
    
    if (shape_is_na) {
      if (R_IsNA(shortest)) {
        area[i] = NA_REAL;
      } else {
        area[i] = 4.0 * pi * std::pow(shortest / 2.0, 2.0);
      }
    } else if (shape == "Ellipsoid") {
      if (R_IsNA(shortest) || R_IsNA(intermediate) || R_IsNA(longest)) {
        area[i] = NA_REAL;
      } else {
        const double a = longest      / 2.0;
        const double b = intermediate / 2.0;
        const double c = shortest     / 2.0;
        
        const double sum =
          std::pow(a, 1.6075) * std::pow(b, 1.6075) +
          std::pow(a, 1.6075) * std::pow(c, 1.6075) +
          std::pow(b, 1.6075) * std::pow(c, 1.6075);
        
        area[i] = 4.0 * pi * std::pow(sum / 3.0, 1.0 / 1.6075);
      }
    } else if (shape == "Cube" || shape == "Box" || shape == "Film") {
      if (R_IsNA(shortest) || R_IsNA(intermediate) || R_IsNA(longest)) {
        area[i] = NA_REAL;
      } else {
        area[i] = 2.0 * (
          longest * intermediate +
            intermediate * shortest +
            shortest * longest
        );
      }
    } else if (shape == "Cylindric - circular" || shape == "Fiber") {
      if (R_IsNA(shortest) || R_IsNA(longest)) {
        area[i] = NA_REAL;
      } else {
        area[i] = pi * (
          std::pow(shortest, 2.0) / 2.0 +
            longest * shortest
        );
      }
    } else if (shape == "Cylindric - elliptic") {
      if (R_IsNA(shortest) || R_IsNA(intermediate)) {
        area[i] = NA_REAL;
      } else {
        const double s = shortest     / 2.0;
        const double m = intermediate / 2.0;
        
        const double ellipse_term =
          3.0 * (s + m) -
          std::sqrt((3.0 * s + m) * (s + 3.0 * m));
        
        area[i] =
          pi * ellipse_term * shortest +
          2.0 * (pi * s * m);
      }
    } else {
      // default: sphere
      if (R_IsNA(shortest)) {
        area[i] = NA_REAL;
      } else {
        area[i] = 4.0 * pi * std::pow(shortest / 2.0, 2.0);
      }
    }
  }
  
  return area;
}

// [[Rcpp::export]]
Rcpp::NumericVector f_SurfaceAreaParticle_cpp_impl(
    Rcpp::NumericVector Shortest_side,
    Rcpp::CharacterVector Shape,
    Rcpp::NumericVector Longest_side,
    Rcpp::NumericVector Intermediate_side
) {
  return f_SurfaceAreaParticle(
    Shortest_side, Shape, Longest_side, Intermediate_side
  );
}