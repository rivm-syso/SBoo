#' @title Calculate volume of perimeter of particle
#' @name f_PerimeterParticle
#' @description Calculate the perimeter of the 2d object of a 3d particle for ENPs
#' @param rad_particle Radius of particle [m]
#' @param Shape Particle Shape defined by user, used for nano and plastic [-]
#' @param Longest_side Longest side length as defined by user [m]
#' @param Intermediate_side Intermediate side length as defined by user [m]
#' @param Shortest_side Shortest side length as defined by user [m]
#' @return fPerimeterParticle [m]
#' @export

f_PerimeterParticle <- function(rad_particle,
                                Shape, 
                                Longest_side = NA, 
                                Intermediate_side = NA, 
                                Shortest_side = NA) {
  
  out <- rad_particle |>
    left_join_mayNA(Shape) |>
    left_join_mayNA(Shortest_side) |>
    left_join_mayNA(Intermediate_side) |>
    left_join_mayNA(Longest_side) |>
    
  # Check if Shortest side is NA or NULL and assign default values if so
  dplyr::mutate(Shortest_side = dplyr::if_else(is.na(Shortest_side),
                                               2 * rad_particle,
                                               Shortest_side)) 
  
  # Check if any of Intermediate or Longest sides is NA or NULL and assign default values if so
  # if (is.na(Intermediate_side) || is.null(Intermediate_side) ||is.na(Longest_side) || is.null(Longest_side)) {
  #   Intermediate_side <- rad_particle * 2 #maybe 0.75 or build in shape functions
  #   Longest_side <- rad_particle * 2
  # }
  
  # The exception above should be implemented in initWorld

  out <- out |>
    dplyr::mutate(
      perimeter = dplyr::case_when(
        Shape == "Sphere" | is.na(Shape) ~ pi * Shortest_side,
        Shape == "Ellipsoid" ~ {
          a <- Longest_side / 2
          b <- Intermediate_side / 2
          c <- Shortest_side / 2
          # For simplicity, let's just consider the perimeter of the ellipse in the xy-plane
          pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)))
        },
        Shape == "Cube" | Shape == "Box" | Shape == "Film" ~
          # For cubes and boxes, perimeter of their 2D projection is just the perimeter of their base
          2 * Longest_side + 2 * Intermediate_side,
        Shape == "Cylindric - circular" | Shape == "Fiber" ~  pi * Shortest_side,
        Shape == "Cylindric - elliptic" ~ {
          a <- Longest_side / 2
          b <- Intermediate_side / 2
          # For simplicity, let's just consider the perimeter of the ellipse in the xy-plane - Ramanujan Equation
          pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)))
        }
      )
    ) 
  return(out$perimeter)
}