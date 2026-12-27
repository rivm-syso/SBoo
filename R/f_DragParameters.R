f_DragParameters <- function(
    Shortest_side,
    Shape,
    Longest_side,
    Intermediate_side,
    rho_species,
    rhoMatrix,
    DragMethod
) {
  volume <- fVol(
    Shortest_side = Shortest_side,
    Shape = Shape,
    Longest_side = Longest_side,
    Intermediate_side = Intermediate_side
  )
  
  d_eq <- (6 / pi * volume)^(1 / 3)
  
  out <- list(
    volume = volume,
    d_eq = d_eq,
    Psi = NA_real_,
    CSF = NA_real_,
    kS = NA_real_,
    kN = NA_real_
  )
  
  if (DragMethod %in% c("Dioguardi", "Default", "Original")) {
    surfaceareaparticle <- f_SurfaceAreaParticle(
      Shortest_side = Shortest_side,
      Shape = Shape,
      Longest_side = Longest_side,
      Intermediate_side = Intermediate_side
    )
    
    surfaceareaperfectsphere <- f_SurfaceAreaParticle(
      Shortest_side = d_eq / 2,
      Shape = "Sphere"
    )
    
    sphericity <- surfaceareaperfectsphere / surfaceareaparticle
    
    perimeterparticle <- f_PerimeterParticle(
      Shortest_side = Shortest_side,
      Shape = Shape,
      Longest_side = Longest_side,
      Intermediate_side = Intermediate_side
    )
    
    perimetercircle <- f_PerimeterParticle(
      Shortest_side = d_eq,
      Shape = "Sphere"
    )
    
    circularity <- perimeterparticle / perimetercircle
    out$Psi <- sphericity / circularity
  }
  
  if (DragMethod == "Swamee") {
    out$CSF <- Shortest_side / sqrt(Longest_side * Intermediate_side)
  }
  
  if (DragMethod == "Bagheri") {
    alpha <- 0.45 + 10 / exp(2.5 * log10(rho_species / rhoMatrix) + 30)
    beta <- 1 - 37 / exp(3 * log10(rho_species / rhoMatrix) + 100)
    
    f <- Shortest_side / Intermediate_side
    e <- Intermediate_side / Longest_side
    FN <- f^2 * e * (d_eq^3 / (Longest_side * Intermediate_side * Shortest_side))
    FS <- f * e^1.3 * (d_eq^3 / (Longest_side * Intermediate_side * Shortest_side))
    
    out$kS <- 0.5 * (FS^(1 / 3) + FS^(-1 / 3))
    out$kN <- 10^(alpha * (-log10(FN))^beta)
  }
  
  out
}