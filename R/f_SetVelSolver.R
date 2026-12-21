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
f_SetVelSolver <- function(d_eq, Psi, DynViscFluidStandard, rhoParticle, rhoFluid, DragMethod, CSF, Matrix, radius, kS, kN) {
  # Define the RSS function to be minimized
  GN <- constants::syms$gn
  switch(Matrix,
         "water" = {
           
           RSS_function <- function(v_s) {
             Re <- d_eq * v_s * rhoFluid / DynViscFluidStandard
             CD <- f_DragCoefficient(DragMethod, Re, Psi, CSF, kS, kN)
             v_s_new <- sqrt(4 / 3 * d_eq / CD * ((rhoParticle - rhoFluid) / rhoFluid) * GN)
             RSS <- (v_s - v_s_new) ^ 2
             return(RSS)}
           result <- optimize(RSS_function, interval = c(0, 1), tol = 1e-10)
           
           return(result$minimum)
         },
         "air" = {
           RSS_function <- function(v_s) {
             Re <- d_eq * v_s * rhoFluid / DynViscFluidStandard
             Cunningham <- f_Cunningham(radius)
             CD <- f_DragCoefficient(DragMethod, Re, Psi, CSF, kS, kN)
             v_s_new <- sqrt(4 / 3 * d_eq / CD * ((rhoParticle - rhoFluid) / rhoFluid) * GN) * Cunningham
             RSS <- (v_s - v_s_new) ^ 2
             return(RSS)}
           result <- optimize(RSS_function, interval = c(0, 10), tol = 1e-10)
           
           return(result$minimum)
         },
         NA
  )       
  
}