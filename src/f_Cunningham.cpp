#include <Rcpp.h>
#include <cmath>

// Internal C++ mirror; called by the C++ velocity solver.
double f_Cunningham(double rad_species) {
  const double Knudsen = 66.0e-9 / rad_species;
  
  return 1.0 + Knudsen *
    (1.142 + 0.558 * std::exp(-0.999 / Knudsen));
}

// Optional R-callable entry point for comparing against the R function.
// [[Rcpp::export]]
double f_Cunningham_cpp(double rad_species) {
  return f_Cunningham(rad_species);
}