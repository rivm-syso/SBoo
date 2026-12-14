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
                                Longest_side = NULL, 
                                Intermediate_side = NULL, 
                                Shortest_side = NULL) {
  
  #browser()
  if (is.na(Shape) || is.null(Shape)){
    Shape <- "Sphere"  # for calculating the perimeter of natural particles
  }
  # Check if Shortest side is NA or NULL and assign default values if so
  if ( is.na(Shortest_side) || is.null(Shortest_side) ) {
    Shortest_side <- rad_particle * 2
  }
  
  # Check if any of Intermediate or Longest sides is NA or NULL and assign default values if so
  # if (is.na(Intermediate_side) || is.null(Intermediate_side) ||is.na(Longest_side) || is.null(Longest_side)) {
  #   Intermediate_side <- rad_particle * 2 #maybe 0.75 or build in shape functions
  #   Longest_side <- rad_particle * 2
  # }
  
  # The exception above should be implemented in initWorld
  
  if (Shape == "Sphere" | Shape == "Default") {
    radius <- Shortest_side / 2
    perimeter <- 2 * pi * radius
    return(perimeter)
  } else if (Shape == "Ellipsoid") {
    a <- Longest_side / 2
    b <- Intermediate_side / 2
    c <- Shortest_side / 2
    # For simplicity, let's just consider the perimeter of the ellipse in the xy-plane
    perimeter <- pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)))
    return(perimeter)
  } else if (Shape == "Cube" | Shape == "Box" | Shape == "Film") {
    # For cubes and boxes, perimeter of their 2D projection is just the perimeter of their base
    perimeter <- 2 * Longest_side + 2* Intermediate_side
    return(perimeter)
  } else if (Shape == "Cylindric - circular" | Shape == "Fiber") {
    radius <- Shortest_side / 2
    # For circular cylinder, the perimeter of its 2D projection is just the circumference of the base circle
    perimeter <- 2 * pi * radius
    return(perimeter)
  } else if (Shape == "Cylindric - elliptic") {
    a <- Longest_side / 2
    b <- Intermediate_side / 2
    # For simplicity, let's just consider the perimeter of the ellipse in the xy-plane - Ramanujan Equation
    perimeter <- pi * (3 * (a + b) - sqrt((3 * a + b) * (a + 3 * b)))
    return(perimeter)
  } else {
    return("Invalid Shape! Please choose from Sphere, Ellipsoid, Cube, Box, Film, Fiber, Cylindric - circular, or Cylindric - elliptic.")
  }
}