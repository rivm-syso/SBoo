#include <Rcpp.h>
#include <cmath>
#include <string>

// Internal C++ mirror: same name as the R function
double f_DragCoefficient(
    const std::string& method,
    double Re,
    double Psi,
    double CSF,
    double kS,
    double kN
) {
  if (method == "Dioguardi" ||
      method == "Default"  ||
      method == "Original") {
    const double term1 =
      (24.0 / Re) * std::pow(((1.0 - Psi) / Re) + 1.0, 0.25);
    const double term2 =
      (24.0 / Re) * (0.1806 * std::pow(Re, 0.6459)) *
      std::pow(Psi, -std::pow(Re, 0.08));
    const double term3 =
      0.4251 / (1.0 + (6880.95 / Re) * std::pow(Psi, 5.05));
    
    return term1 + term2 + term3;
  }
  
  if (method == "Swamee") {
    const double term1 =
      48.5 / (std::pow(1.0 + 4.5 * std::pow(CSF, 0.35), 0.8) *
      std::pow(Re, 0.64));
    const double term2 =
      std::pow(Re / (Re + 100.0 + 1000.0 * CSF), 0.32) *
      (1.0 / (std::pow(CSF, 18.0) + 1.05 * std::pow(CSF, 0.8)));
    
    return std::pow(term1 + term2, 1.25);
  }
  
  if (method == "Stokes") {
    return 24.0 / Re + 4.0 / std::sqrt(Re) + 0.4;
  }
  
  if (method == "Bagheri") {
    const double term1 =
      24.0 * kS / Re *
      (1.0 + 0.125 * std::pow(Re * kN / kS, 2.0 / 3.0));
    const double term2 =
      0.46 * kN / (1.0 + 5330.0 * kS / (Re * kN));
    
    return term1 + term2;
  }
  
  Rcpp::stop(
    "Invalid DragMethod! Please choose from available DragMethods."
  );
}

// Optional R-callable entry point for testing/dispatch
// [[Rcpp::export]]
double f_DragCoefficient_cpp_impl(
    Rcpp::CharacterVector DragMethod,
    double Re,
    double Psi,
    double CSF,
    double kS,
    double kN
) {
  if (DragMethod.size() != 1) {
    Rcpp::stop("`DragMethod` must have length 1.");
  }
  
  if (Rcpp::CharacterVector::is_na(DragMethod[0])) {
    return NA_REAL;
  }
  
  SEXP m_sexp = DragMethod[0];
  const std::string method = Rcpp::as<std::string>(m_sexp);
  
  return f_DragCoefficient(method, Re, Psi, CSF, kS, kN);
}