#' @title Calculate volume of sphere assuming (20181102)
#' @name f_SurfaceAreaParticle
#' @description Calculate the volume of spherical particle using the radius in m3, Shapes based on Gov4Nano 
#' @param rad_particle Radius of particle [m]
#' @param Shape Particle Shape defined by user, used for nano and plastic [-]
#' @param Longest_side Longest side length as defined by user [m]
#' @param Intermediate_side Intermediate side length as defined by user [m]
#' @param Shortest_side Shortest side length as defined by user
#' @return f_SurfaceAreaParticle [m2]
#' @export

f_SurfaceAreaParticle <- function(rad_particle,
                                  Shape = "Sphere", 
                                  Longest_side = Shortest_side, 
                                  Intermediate_side = Shortest_side, 
                                  Shortest_side = NULL
                                  ) {
  
  if (is.null(Shortest_side)){
    #check at least one of rad_particle or Shortest_side
    if (is.null(rad_particle)) {
      stop("in f_SurfaceAreaParticle; at least either rad_particle, or Shortest_side should have a value")
    } else Shortest_side <- rad_particle / 2
  }
  
  SurfaceArea <- dplyr::case_when(
     
      Shape == "Ellipsoid" ~
        4 * pi * (
          (
            ((Longest_side      / 2)^1.6075 * (Intermediate_side / 2)^1.6075) +
              ((Longest_side      / 2)^1.6075 * (Shortest_side     / 2)^1.6075) +
              ((Intermediate_side / 2)^1.6075 * (Shortest_side     / 2)^1.6075)
          ) / 3
        )^(1 / 1.6075),
      
      Shape %in% c("Cube", "Box", "Film") ~
        2 * (Longest_side * Intermediate_side +
               Intermediate_side * Shortest_side +
               Shortest_side * Longest_side),
      
      Shape %in% c("Cylindric - circular", "Fiber") ~
        (2 * (Shortest_side / 2)^2 + Longest_side * Shortest_side) * pi,
      
      Shape == "Cylindric - elliptic" ~ {
        a <- Shortest_side     / 2
        b <- Intermediate_side / 2
        pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b))) * Shortest_side +
          2 * (pi * a * b)
      },
      
      .default = 4 * pi * (Shortest_side / 2)^2 # Sphere
    )

  return(SurfaceArea)
}
