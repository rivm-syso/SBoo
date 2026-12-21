#' @title Mixing of deep ocean and surface sea water layer (w2 and w3)
#' @name x_OceanMixing
#' @param to.Volume Volume of the to box
#' @param from.Volume Volume of the from box
#' @param to.TAUsea TAU - Residence time in sea; scale variable
#' @param from.TAUsea TAU - Residence time in sea; for the "to" box 
#' @return Mixing flow from deep ocean to surface sea and vv [m3.s-1]
#' @export
x_OceanMixing <- function (Volume,
                           TAUsea,
                           ScaleIsGlobal,
                           parent) {
  mixingscales <- ScaleIsGlobal |>
    dplyr::filter(ScaleIsGlobal) |>
    dplyr::left_join(Volume |>
                       dplyr::filter(SubCompart == "sea")) |>
  
    dplyr::left_join(TAUsea) |>
    dplyr::mutate(
      flow = (Volume / TAUsea)  #+- OceanCurrent separately
    ) 
  
  out <- dplyr::bind_rows(
    mixingscales |>
      dplyr::select(from.SubCompart = SubCompart,  
                    to.Scale = Scale, from.Scale = Scale, flow) |>
      dplyr::mutate(to.SubCompart = "deepocean"),
    #and vice versa
    mixingscales |>
      dplyr::select(to.SubCompart = SubCompart, 
                    to.Scale = Scale, from.Scale = Scale, flow) |>
      dplyr::mutate(from.SubCompart = "deepocean")
    
  )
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

