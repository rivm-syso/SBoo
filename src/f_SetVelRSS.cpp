#include <Rcpp.h>
#include <cmath>
#include <string>

// Defined in the other C++ files.
double f_DragCoefficient(
    const std::string& method,
    double Re,
    double Psi,
    double CSF,
    double kS,
    double kN
);

double f_Cunningham(double rad_species);

// Internal C++ objective function.
double f_SetVelRSS(
    double v_s,
    double d_eq,
    double Psi,
    double DynViscFluidStandard,
    double rhoParticle,
    double rhoFluid,
    const std::string& DragMethod,
    double CSF,
    const std::string& Matrix,
    double radius,
    double kS,
    double kN,
    double GN
) {
  const double Re =
    d_eq * v_s * rhoFluid / DynViscFluidStandard;
  
  const double CD =
    f_DragCoefficient(DragMethod, Re, Psi, CSF, kS, kN);
  
  double Cunningham = 1.0;
  
  if (Matrix == "air") {
    Cunningham = f_Cunningham(radius);
  } else if (Matrix != "water") {
    return NA_REAL;
  }
  
  const double v_s_new =
    std::sqrt(
      (4.0 / 3.0) * d_eq / CD *
        ((rhoParticle - rhoFluid) / rhoFluid) * GN
    ) * Cunningham;
  
  const double residual = v_s - v_s_new;
  return residual * residual;
}

// R-callable objective used by stats::optimize().
// [[Rcpp::export]]
double f_SetVelRSS_cpp(
    double v_s,
    double d_eq,
    double Psi,
    double DynViscFluidStandard,
    double rhoParticle,
    double rhoFluid,
    Rcpp::CharacterVector DragMethod,
    double CSF,
    Rcpp::CharacterVector Matrix,
    double radius,
    double kS,
    double kN,
    double GN
) {
  if (DragMethod.size() != 1 || Matrix.size() != 1) {
    Rcpp::stop("`DragMethod` and `Matrix` must each have length 1.");
  }
  
  if (Rcpp::CharacterVector::is_na(DragMethod[0]) ||
      Rcpp::CharacterVector::is_na(Matrix[0])) {
    return NA_REAL;
  }
  
  const std::string method =
    Rcpp::as<std::string>(static_cast<SEXP>(DragMethod[0]));
  const std::string matrix =
    Rcpp::as<std::string>(static_cast<SEXP>(Matrix[0]));
  
  return f_SetVelRSS(
    v_s,
    d_eq,
    Psi,
    DynViscFluidStandard,
    rhoParticle,
    rhoFluid,
    method,
    CSF,
    matrix,
    radius,
    kS,
    kN,
    GN
  );
}