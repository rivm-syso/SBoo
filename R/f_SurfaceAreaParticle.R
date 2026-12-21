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

f_SurfaceAreaParticle <- function(Shortest_side,
                                  Shape = "Sphere", 
                                  Longest_side = Shortest_side, 
                                  Intermediate_side = Shortest_side
                                  ) {
  
  out <- left_join_mayNA(Shortest_side, Shape) |>
    left_join_mayNA(Intermediate_side) |>
    left_join_mayNA(Longest_side) |>

    dplyr::mutate(
      SurfaceAreaParticle =
        dplyr::case_when(
          is.na(Shape) ~ 4 * pi * (Shortest_side / 2)^2,  # Sphere
          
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
            pi * (Shortest_side^2 / 2 + Longest_side * Shortest_side),
          # ? (2 * (Shortest_side / 2)^2 + Longest_side * Shortest_side) * pi,
          
          Shape == "Cylindric - elliptic" ~
            pi * (3 * ((Shortest_side / 2) + (Intermediate_side / 2)) -
                    sqrt(
                      (3 * (Shortest_side / 2) + (Intermediate_side / 2)) *
                        ((Shortest_side / 2) + 3 * (Intermediate_side / 2))
                    )
            ) * Shortest_side +
            2 * (pi * (Shortest_side / 2) * (Intermediate_side / 2)),
          
          .default = 4 * pi * (Shortest_side / 2)^2 # Sphere
        )
    )

  return(out$SurfaceAreaParticle)
}
