#' @title Calculate volume of sphere or other shape
#' @name fVol
#' @description Calculate the volume of spherical particle using the radius in m3, shapes based on Gov4Nano 
#' @param rad_particle Radius of particle [m]
#' @param Shape Particle shape defined by user, used for nano and plastic [-]
#' @param Longest_side Longest side length as defined by user [m]
#' @param Intermediate_side Intermediate side length as defined by user [m]
#' @param Shortest_side Shortest side length as defined by user
#' @return fVol [m3]
#' @export

fVol <- function(rad_particle = NULL, 
                 Shape = NULL, 
                 Shortest_side = NULL,
                 Longest_side = Shortest_side, 
                 Intermediate_side = Shortest_side 
                 ){
  #browser()
  if (is.null(Shortest_side)){
    # check at least one of rad_particle or Shortest_side
    if (is.null(rad_particle)) {
      stop("in fVol; at least either rad_particle, or Shortest_side should have a value")
    } else Shortest_side <- rad_particle * 2
  }
  
  if(is.null(Shape)){
    Shape = "Sphere" # for calculating the volume of natural particles
  }

  volume <- switch(
    Shape,
    "Ellipsoid" =
      (1/6) * pi * Longest_side * Intermediate_side * Shortest_side,
    
    "Cube" =
      Longest_side * Intermediate_side * Shortest_side,
    
    "Box" =
      Longest_side * Intermediate_side * Shortest_side,
    
    "Film" =
      Longest_side * Intermediate_side * Shortest_side,
    
    "Cylindric - circular" =
      pi * (Shortest_side / 2)^2 * Longest_side,
    
    "Fiber" =
      pi * (Shortest_side / 2)^2 * Longest_side,
    
    "Cylindric - elliptic" =
      pi * (Intermediate_side / 2) * (Shortest_side / 2) * Longest_side,
    
    #"Sphere" = 
    # default (Sphere or anything else)
    (4/3) * pi * (Shortest_side / 2)^3
  )
  
  return(volume)
}

# if (is.na(Shape) || is.null(Shape)){
  #   Shape <- "Default"
  # }
  # 
  # # Check if Shortest side is NA or NULL and assign default values if so
  # if ( is.na(Shortest_side) || is.null(Shortest_side) ) {
  #   Shortest_side <- rad_particle * 2
  # }
  # # Check if any of Intermediate or Longest sides is NA or NULL and assign default values if so
  # if (((is.na(Intermediate_side) || 
  #       is.null(Intermediate_side)) & 
  #      (is.na(Longest_side) || 
  #       is.null(Longest_side))) & 
  #     (!Shape %in% c("Sphere", "Default"))) {
  #   stop("For shapes other than Sphere provide Intermediate_side and/or Longest_side")
  # }
  
  # 
  # if (Shape == "Sphere" | Shape == "Default") {
  #   radius <- Shortest_side / 2
  #   volume <- (4/3) * pi * radius^3
  #   return(volume)
  # } else if (Shape == "Ellipsoid") {
  #   volume <- (1/6) * pi * Longest_side * Intermediate_side * Shortest_side # with sides being full length, not half.
  #   return(volume)
  # } else if (Shape == "Cube" | Shape == "Box" | Shape == "Film") {
  #   #Longest_side <- sqrt(3)*Longest_side
  #   #Intermediate_side <-sqrt(2)*Longest_side
  #   volume <- Longest_side * Intermediate_side * Shortest_side
  #   return(volume)
  # } else if (Shape == "Cylindric - circular" | Shape == "Fiber") {
  #   radius <- Shortest_side / 2
  #   height <- Longest_side
  #   volume <- pi * radius^2 * height
  #   return(volume)
  # } else if (Shape == "Cylindric - elliptic") {
  #   radius_major <- Intermediate_side  / 2
  #   radius_minor <- Shortest_side  / 2
  #   height <- Longest_side
  #   volume <- pi * radius_major * radius_minor * height
  #   return(volume)
  # } else {
  #   stop("Invalid Shape! Please choose from Sphere, Ellipsoid, Cube, Box, Film, Fiber, Cylindric - circular, or Cylindric - elliptic.")
  # }