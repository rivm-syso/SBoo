#include <Rcpp.h>
#include <cmath>
#include <string>

Rcpp::NumericVector fVol(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
);

Rcpp::NumericVector f_SurfaceAreaParticle(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
);

Rcpp::NumericVector f_PerimeterParticle(
    const Rcpp::NumericVector& Shortest_side,
    const Rcpp::CharacterVector& Shape,
    const Rcpp::NumericVector& Longest_side,
    const Rcpp::NumericVector& Intermediate_side
);

// [[Rcpp::export]]
void f_DragParameters_one(
    const std::string& drag_method,
    double shortest_side,
    double longest_side,
    double intermediate_side,
    double rho_species,
    double rho_matrix,
    double volume_i,
    double& d_eq_i,
    double& Psi_i,
    double& CSF_i,
    double& kS_i,
    double& kN_i
) {
  const double pi = std::acos(-1.0);
  
  // d_eq from volume
  d_eq_i = std::pow((6.0 / pi) * volume_i, 1.0 / 3.0);
  
  // Initialize outputs
  Psi_i = NA_REAL;
  CSF_i = NA_REAL;
  kS_i  = NA_REAL;
  kN_i  = NA_REAL;
  
  // Dioguardi / Default / Original: Psi_i is set outside in the vector loop
  // Swamee -> CSF
  if (drag_method == "Swamee") {
    CSF_i = shortest_side /
      std::sqrt(longest_side * intermediate_side);
  }
  
  // Bagheri -> kS, kN
  if (drag_method == "Bagheri") {
    const double density_ratio = rho_species / rho_matrix;
    
    const double alpha =
      0.45 + 10.0 /
        std::exp(2.5 * std::log10(density_ratio) + 30.0);
    
    const double beta =
      1.0 - 37.0 /
        std::exp(3.0 * std::log10(density_ratio) + 100.0);
    
    const double f = shortest_side / intermediate_side;
    const double e = intermediate_side / longest_side;
    
    const double dimension_ratio =
      std::pow(d_eq_i, 3.0) /
        (longest_side * intermediate_side * shortest_side);
    
    const double FN = std::pow(f, 2.0) * e * dimension_ratio;
    const double FS = f * std::pow(e, 1.3) * dimension_ratio;
    
    kS_i = 0.5 * (
      std::pow(FS, 1.0 / 3.0) +
        std::pow(FS, -1.0 / 3.0)
    );
    
    kN_i = std::pow(
      10.0,
      alpha * std::pow(-std::log10(FN), beta)
    );
  }
}

// [[Rcpp::export(name = "f_DragParameters_cpp")]]
Rcpp::List f_DragParameters_cpp(
    Rcpp::NumericVector Shortest_side,
    Rcpp::CharacterVector Shape,
    Rcpp::NumericVector Longest_side,
    Rcpp::NumericVector Intermediate_side,
    Rcpp::NumericVector rho_species,
    Rcpp::NumericVector rhoMatrix,
    Rcpp::CharacterVector DragMethod
) {
  using Rcpp::NumericVector;
  using Rcpp::CharacterVector;
  using Rcpp::List;
  using Rcpp::Named;
  
  const R_xlen_t n = Shortest_side.size();
  
  if (DragMethod.size() != 1) {
    Rcpp::stop("`DragMethod` must have length 1 (scalar) in this version.");
  }
  
  if (Shape.size() != n ||
      Longest_side.size() != n ||
      Intermediate_side.size() != n ||
      rho_species.size() != n ||
      rhoMatrix.size() != n) {
    Rcpp::stop("All inputs except DragMethod must have the same length.");
  }
  
  // Compute volumes via the existing C++ helper
  NumericVector volume = fVol(
    Shortest_side,
    Shape,
    Longest_side,
    Intermediate_side
  );
  
  // Prepare output vectors
  NumericVector d_eq(n, NA_REAL);
  NumericVector Psi(n, NA_REAL);
  NumericVector CSF(n, NA_REAL);
  NumericVector kS(n, NA_REAL);
  NumericVector kN(n, NA_REAL);
  
  // Extract method (single value) as std::string, with NA handling
  std::string method;
  if (Rcpp::CharacterVector::is_na(DragMethod[0])) {
    method = "";  // no method: no Psi/CSF/kS/kN
  } else {
    SEXP m_sexp = DragMethod[0];
    method = Rcpp::as<std::string>(m_sexp);
  }
  
  const double pi = std::acos(-1.0);
  
  // For Dioguardi / Default / Original we need Psi = sphericity / circularity
  const bool need_Psi =
    (method == "Dioguardi" ||
    method == "Default" ||
    method == "Original");
  
  NumericVector surface_particle, surface_sphere;
  NumericVector perimeter_particle, perimeter_circle;
  
  if (need_Psi) {
    // surface area of particle
    surface_particle = f_SurfaceAreaParticle(
      Shortest_side,
      Shape,
      Longest_side,
      Intermediate_side
    );
    
    // surface area of perfect sphere with Shortest_side = d_eq/2
    NumericVector shortest_for_sphere(n);
    for (R_xlen_t i = 0; i < n; ++i) {
      shortest_for_sphere[i] =
        (volume[i] == NA_REAL)
      ? NA_REAL
      : (std::pow((6.0 / pi) * volume[i], 1.0 / 3.0) / 2.0);
    }
    
    CharacterVector sphere_shape(n, "Sphere");
    
    surface_sphere = f_SurfaceAreaParticle(
      shortest_for_sphere,
      sphere_shape,
      shortest_for_sphere, // Longest_side = Shortest_side
      shortest_for_sphere  // Intermediate_side = Shortest_side
    );
    
    // perimeter of particle
    perimeter_particle = f_PerimeterParticle(
      Shortest_side,
      Shape,
      Longest_side,
      Intermediate_side
    );
    
    // perimeter of circle with Shortest_side = d_eq
    NumericVector shortest_for_circle(n);
    for (R_xlen_t i = 0; i < n; ++i) {
      shortest_for_circle[i] =
        (volume[i] == NA_REAL)
      ? NA_REAL
      : std::pow((6.0 / pi) * volume[i], 1.0 / 3.0);
    }
    
    perimeter_circle = f_PerimeterParticle(
      shortest_for_circle,
      sphere_shape,
      NumericVector(n, NA_REAL),
      NumericVector(n, NA_REAL)
    );
  }
  
  // Main loop over elements
  for (R_xlen_t i = 0; i < n; ++i) {
    double d_eq_i, Psi_i, CSF_i, kS_i, kN_i;
    
    f_DragParameters_one(
      method,
      Shortest_side[i],
      Longest_side[i],
      Intermediate_side[i],
      rho_species[i],
      rhoMatrix[i],
      volume[i],
      d_eq_i,
      Psi_i,
      CSF_i,
      kS_i,
      kN_i
    );
    
    d_eq[i] = d_eq_i;
    CSF[i]  = CSF_i;
    kS[i]   = kS_i;
    kN[i]   = kN_i;
    
    if (need_Psi) {
      const double sphericity =
        surface_sphere[i] / surface_particle[i];
      const double circularity =
        perimeter_particle[i] / perimeter_circle[i];
      Psi[i] = sphericity / circularity;
    }
  }
  
  return List::create(
    Named("volume") = volume,
    Named("d_eq")   = d_eq,
    Named("Psi")    = Psi,
    Named("CSF")    = CSF,
    Named("kS")     = kS,
    Named("kN")     = kN
  );
}