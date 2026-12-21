#' @title Mixing of deep ocean and surface sea water layer (w2 and w3)
#' @name x_OceanCurrent
#' @param ScaleIsGlobal 
#' @param OceanCurrent 
#' @param Temp Temperature [K]
#' @return Current driven by temperature [m3.s-1]
#' @export
x_OceanCurrent <- function (OceanCurrent, 
                            Temp,
                            ScaleIsGlobal,
                            parent) {
  
  #only global scales have 
  mixingscales <- parent$from_toScaleAdvection() |>
    dplyr::left_join(ScaleIsGlobal, by = c("from.Scale" = "Scale")) |>
    dplyr::filter(ScaleIsGlobal & NeighbourType == "siblings") |>
    dplyr::select(from.Scale, to.Scale) |>
    dplyr::left_join(Temp, by = c("from.Scale" = "Scale")) |>
    dplyr::rename(from_Temp = Temp) |>
    dplyr::left_join(Temp, by = c("to.Scale" = "Scale")) |>
    dplyr::rename(to_Temp = Temp)
  
  crossScales <- mixingscales |>
    dplyr::mutate(
      flow = OceanCurrent,
      from.SubCompart = dplyr::if_else(from_Temp > to_Temp, 
                                       "sea", "deepocean"),
      to.SubCompart = from.SubCompart
    ) |>
    dplyr::select(-from_Temp, -to_Temp)
  
  crossSubCompart <- mixingscales |>
    dplyr::mutate(
      flow = OceanCurrent,
      to.Scale = from.Scale,  # yes, this is the up/down sea-deepsea flow
      from.SubCompart = dplyr::if_else(from_Temp > to_Temp, 
                                     "deepocean", "sea"),
      to.SubCompart = dplyr::if_else(from_Temp > to_Temp, 
                                       "sea", "deepocean")
    ) |>
    dplyr::select(-from_Temp, -to_Temp)
  
  out <- dplyr::bind_rows(crossScales, crossSubCompart)
    
  return(data.frame(out)) 
    
  # switch (SubCompartName,
  #         "deepocean" = {
  #           toVolume <- all.Volume$Volume[all.Volume$SubCompart == "sea" &
  #                                           all.Volume$Scale == ScaleName]
  #          OceanMixingFlow <- toVolume / TAUsea
  #           
  #           if (ScaleName %in% c("Moderate", "Tropic", "Arctic")){ 
  #             return((OceanMixingFlow + OceanCurrent) )
  #           } else return (NA)
  #         },
  #         return(NA)
  # )
  
}

