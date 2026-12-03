#' @title RiverDischarge [s-1]
#' @name v_RiverDischarge
#' @param RunoffFlow RunoffFlow flow from soil to river [m3.s-1]
#' @param RainOnFreshwater Water flow of rain directly on lake/river [m3.s-1] 
#' @return River Discharge [s-1]
#' @export
x_River2River <- function (RiverDischarge, 
                           dischargeFRAC,
                           ScaleIsGlobal,
                           parent){ # dischargeFRAC applied when calculating flow
  
  
  out <- parent$from_toScaleAdvection() |>
    dplyr::left_join(ScaleIsGlobal, by = c("from.Scale" = "Scale")) |>
    dplyr::filter(NeighbourType %in% c("siblings", "enclosed") & !ScaleIsGlobal) |>
    dplyr::left_join(RiverDischarge, by = c("from.Scale" = "Scale")) |>
    dplyr::left_join(dischargeFRAC, by = c("from.Scale" = "Scale")) |>
  
    dplyr::mutate(
      River2River = RiverDischarge * dischargeFRAC
    ) |>
    dplyr::select(from.Scale, to.Scale, SubCompart, River2River)
  
  return(out)
  
  # x_ContRiver2Reg <- sum(all.x_ContRiver2Reg$flow) #sum to force an atomic number ?
  # SumRainRunoff <- sum(all.RunoffFlow$RunoffFlow[all.RunoffFlow$Scale == ScaleName]) +
  #   sum(all.RainOnFreshwater$RainOnFreshwater[all.RainOnFreshwater$Scale == ScaleName])
  # 
  # switch (SubCompartName,
  #         "river" = {
  #           if(ScaleName == "Continental"){
  #             return((SumRainRunoff) * (1-dischargeFRAC))
  #           } 
  #           if(ScaleName == "Regional"){
  #             return((SumRainRunoff + x_ContRiver2Reg) * (1-dischargeFRAC))
  #           } 
  #           else NA
  #         },
  #         NA
  # )
}
