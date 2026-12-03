#' @title RiverDischarge [s-1]
#' @name v_RiverDischarge
#' @param RunoffFlow RunoffFlow flow from soil to river [m3.s-1]
#' @param RainOnFreshwater Water flow of rain directly on lake/river [m3.s-1] 
#' @return River Discharge [s-1]
#' @export
RiverDischarge <- function (RunoffFlow, RainOnFreshwater, 
                              parent){ # dischargeFRAC applied when calculating flow
  
  Runoff <- RunoffFlow |>
    dplyr::group_by(Scale) |>
    dplyr::summarise(allsoils_runoff = sum(RunoffFlow, na.rm = TRUE))
    
  out <- RainOnFreshwater |> 
    dplyr::filter(SubCompart == "river") |>
    dplyr::inner_join(Runoff) |>
    dplyr::mutate(
      RiverDischarge = (allsoils_runoff + RainOnFreshwater) 
    ) |>
    dplyr::select(-allsoils_runoff, -RainOnFreshwater)
  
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
