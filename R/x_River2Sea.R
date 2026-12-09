#' @title RiverDischarge [s-1]
#' @name x_River2Sea
#' @param RiverDischarge Flow from river [m3.s-1]
#' @param dischargeFRAC Fraction flowing to sea[m3.s-1] 
#' @return River Discharge to sea in scale or parent with sea [s-1]
#' @export
x_River2Sea <- function (RiverDischarge, 
                         dischargeFRAC, 
                         parent){ 

  # helper data, which (kind) parent scale relations? We need the enclosing parent that may have sea
  parent_scale <- parent$from_toScaleAdvection() |>
    dplyr::filter(NeighbourType == "nested") |>
    dplyr::select(from.Scale, to.Scale)

  # helper data, which scales have sea? 
  scale_sea <- parent$states$asDataFrame |>
    dplyr::filter(SubCompart == "sea") |>
    dplyr::select(-Species, -Abbr) |>
    dplyr::distinct() 
  
  # from river
  riverbox <- dplyr::inner_join(RiverDischarge, dischargeFRAC) |>
    dplyr::mutate(River2Sea = RiverDischarge * (1 - dischargeFRAC)) |>
    # filter > 0
    dplyr::select(Scale, River2Sea)
  
  # add a sea-scale from an nesting scale, if a scale has no sea
  riverbox <- riverbox |> 
    dplyr::left_join(scale_sea) 
  
  riverbox_with_sea <- riverbox |>
    dplyr::filter(SubCompart == "sea") |>
    dplyr::rename(from.Scale = Scale,
                  to.SubCompart = SubCompart) |>
    dplyr::mutate(from.SubCompart = "river",
                  to.Scale = from.Scale) 
  
  #should this be in a loop, for nesting levels beyond local scale??
  riverbox_without_sea <- riverbox |>
    dplyr::filter(is.na(SubCompart)) |>
    dplyr::left_join(parent_scale, by = c("Scale" = "from.Scale")) |>
    dplyr::rename(from.Scale = Scale,
                  to.SubCompart = SubCompart) |>
    dplyr::mutate(from.SubCompart = "river") 
  
  out <- dplyr::bind_rows(
    riverbox_with_sea,
    riverbox_without_sea
  ) 
  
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
