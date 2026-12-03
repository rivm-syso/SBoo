#' @title RiverDischarge [s-1]
#' @name x_River2Sea
#' @param RiverDischarge Flow from river [m3.s-1]
#' @param dischargeFRAC Fraction flowing to sea[m3.s-1] 
#' @return River Discharge to sea in scale or parent with sea [s-1]
#' @export
x_River2Sea <- function (RiverDischarge, 
                         dischargeFRAC, 
                         parent){ 

  # find seaBox
  find_sea <- function(riverbox){
    # if scale has sea, return else parent; walk or recursive?
    browser()
    parentsea <- parent$states$asDataFrame |>
      dplyr::filter(Scale == riverbox$Scale & SubCompart == "sea")
    riverbox$result 
  }
  
  out <- dplyr::inner_join(RiverDischarge, dischargeFRAC) |>
    dplyr::mutate(River2Sea = RiverDischarge * (1 - dischargeFRAC)) |>
    dplyr::select(Scale, SubCompart, River2Sea) |>
    find_sea() # own level
  
  # possibly parent levels 
  out <- parent$parent_walk(out, find_sea)
  
  # out <- parent$FromDataAndTo("x_River2Sea") # wrong, the sea may be in an non-local scale!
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
