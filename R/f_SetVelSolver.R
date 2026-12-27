#' @title Settling Velocity Solver based on RSS
#' @name f_SetVelSolver
#' @description Calculates the settling velocity by minimizing  the residual sum of squares (RSS)
#' for atomic inputs! use with dplyr::rowwise if needed
#' @param CD Drag Coefficient of a particle [-]
#' @param DragMethod Method of calculating the Drag Coefficient
#' @param Psi Shape factor, circularity/sphericity [-]
#' @param Re Reynolds number, as returned by the solver [-]
#' @param CSF Corey Shape Factor [-]
#' @param d_eq Equivalent spherical diameter of the particle [-]
#' @param DynViscFluidStandard Dynamic viscosity of liquid  (water or air) compartment [kg.m-1.s-1]
#' @param rhoParticle Density of nanoparticle [kg.m-3]
#' @param rhoFluid Density of water or air [kg m-3]
#' @param radius radius of the species [m]; renamed to distinguish from historic dataframe! rad_species
#' @param GN gravitational force constant [m2 s-1]
#' @param Cunningham Cunningham coefficient, see f_Cunningham [-]
#' @return settling velocity [m/s] 
#' @export
#' 
f_SetVelSolver <- function(
    d_eq, Psi, DynViscFluidStandard, rhoParticle, rhoFluid,
    DragMethod, CSF, Matrix, radius, kS, kN,
    GN = constants::syms$gn
) {
  interval <- switch(
    Matrix,
    "water" = c(0, 1),
    "air" = c(0, 10),
    NA_real_
  )
  
  if (length(interval) != 2L) {
    return(NA_real_)
  }
  
  RSS_function <- function(v_s) {
    f_SetVelRSS_cpp(
      v_s = v_s,
      d_eq = d_eq,
      Psi = Psi,
      DynViscFluidStandard = DynViscFluidStandard,
      rhoParticle = rhoParticle,
      rhoFluid = rhoFluid,
      DragMethod = DragMethod,
      CSF = CSF,
      Matrix = Matrix,
      radius = radius,
      kS = kS,
      kN = kN,
      GN = GN
    )
  }
  
  stats::optimize(
    RSS_function,
    interval = interval,
    tol = 1e-10
  )$minimum
}