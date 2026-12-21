#' @title General Function for calculating the Settling Velocity of particles
#' @name f_SetVel
#' @description Settling Velocity or terminal Velocity of particles in a fluid medium based on Stokes' theorem (1901)
#' @param rhoParticle Density of particle [kg/m3]
#' @param rhoWater Density of fluid matrix in which particle is present [kg/m3]
#' @param DynViscWaterStandard Dynamic viscosity of water []
#' @param radius Radius of the particle [m]
#' @param GN gravitational force constabt [m2/s]
#' @return SetVel
#' @export
f_SetVel <- function(Shortest_side, # for simplification only Shortest_side is needed (is thus 2 x radius!)
                     rho_species, rhoMatrix,
                     DynViscWaterStandard,
                     DynViscAirStandard,
                     Matrix, Shape,
                     Longest_side = 2 * Shortest_side, 
                     Intermediate_side = 2 * Shortest_side, 
                     DragMethod, GN=constants::syms$gn) {
  
  out <- rho_species |>
      left_join_mayNA(Shortest_side) |>
      left_join_mayNA(Matrix) |>
      left_join_mayNA(rhoMatrix) |>
      left_join_mayNA(Shape) |>
      left_join_mayNA(Longest_side) |>
      left_join_mayNA(Intermediate_side) |>
      left_join_mayNA(DragMethod) |>
      
    dplyr::rowwise() |> # for solver and clear distinction DragMethod
    dplyr::mutate(
      Shape = dplyr::if_else(is.na(Shape),
                             "Sphere",
                             Shape),
      v_s = dplyr::if_else(DragMethod == "Original", 
                           {dplyr::case_when(
                             Matrix == "water" ~ 2 * ((Shortest_side / 2)^2 * (rho_species - rhoMatrix) * GN) / (9 * DynViscWaterStandard),
                             Matrix == "air" ~ {
                               Cunningham = f_Cunningham(Shortest_side / 2)
                               2 * ((Shortest_side / 2)^2 * (rho_species - rhoMatrix) * GN * Cunningham) / (9 * DynViscAirStandard)
                             },
                             .default = NA
                           )},
                           {
                             volume = fVol(Shortest_side=Shortest_side, Shape=Shape, Longest_side=Longest_side, Intermediate_side=Intermediate_side)
                             d_eq = (6 / pi * volume)^(1 / 3)
                             #sphericity
                             surfaceareaparticle = f_SurfaceAreaParticle(Shortest_side=Shortest_side, Shape=Shape, Longest_side=Longest_side, Intermediate_side=Intermediate_side)
                             surfaceareaperfectsphere = f_SurfaceAreaParticle(Shortest_side = d_eq/2, Shape="Sphere")
                             sphericity = surfaceareaperfectsphere / surfaceareaparticle
                             # circularity <- Longest_side*Intermediate_side / (d_eq*d_eq)
                             perimeterparticle = f_PerimeterParticle(Shortest_side=Shortest_side, Shape=Shape, Longest_side=Longest_side, Intermediate_side=Intermediate_side)
                             perimetercircle = f_PerimeterParticle(Shortest_side=d_eq, Shape="Sphere")
                             circularity = perimeterparticle / perimetercircle
                             
                             Psi = sphericity / circularity # Shape factor Dioguardi
                             CSF = Shortest_side / (sqrt(Longest_side * Intermediate_side)) # Corey Shape Factor
                             #Parameters for Bagheri et al. 2016
                             alpha = 0.45+10/exp(2.5*log10(rho_species/rhoMatrix)+30)
                             beta = 1-37/exp(3*log10(rho_species/rhoMatrix)+100)
                             f = Shortest_side/Intermediate_side
                             e =  Intermediate_side/Longest_side
                             FN = f^2*e*(d_eq^3/(Longest_side*Intermediate_side*Shortest_side))
                             FS = f*e^1.3*(d_eq^3/(Longest_side*Intermediate_side*Shortest_side))
                             kS = 1/2*(FS^(1/3)+FS^(-1/3))
                             kN = 10^(alpha*(-log10(FN))^beta)
                             
                             dplyr::case_when(
                               Matrix == "water" ~ 
                                 f_SetVelSolver(
                                   d_eq = d_eq, Psi = Psi,
                                   DynViscFluidStandard = DynViscWaterStandard,
                                   rhoParticle = rho_species,
                                   rhoFluid = rhoMatrix, DragMethod = DragMethod,
                                   CSF = CSF, Matrix = Matrix, radius = NA, kS, kN
                                 ),
                               Matrix == "air" ~
                                 f_SetVelSolver(
                                   d_eq = d_eq, Psi = Psi,
                                   DynViscFluidStandard = DynViscAirStandard,
                                   rhoParticle = rho_species,
                                   rhoFluid = rhoMatrix, DragMethod = DragMethod,
                                   CSF = CSF, Matrix = Matrix, radius = Shortest_side / 2, kS, kN
                                 )
                             )
                           }
          )
        )
  return(pmax(0, out$v_s)) # should be; interval = c(0, 1) clip?)
}
