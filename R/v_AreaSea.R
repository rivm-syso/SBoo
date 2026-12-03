#' @title AreaSea
#' @name AreaSea
#' @param TotalArea  total AREA of Scale, possibly including other scales,
#' hence the all. It uses nesting to compute the final value.
#' @param FRACsea  sea fraction of scale, possibly including other scales,
#' hence the all. It uses nesting to compute the final value.
#' @param ScaleName  name of the scale of the box
#' @return Area of Sea for scale with name ScaleName
#' @export
AreaSea <- function (TotalArea,
                     FRACsea,
                     ScaleName,
                     parent) {
  
  out <- dplyr::inner_join(TotalArea, FRACsea) |>
    dplyr::mutate(
      raw_area = TotalArea * FRACsea
    ) |>
    dplyr::left_join(ScaleName) |>
    parent$parent_join() |>
    dplyr::select(-TotalArea, -FRACsea, -NoChildren)
  
  parent_raw <- out |>
    dplyr::group_by(parentNode) |>
    dplyr::summarise(
      TotalChildArea = sum(raw_area, na.rm = T),
      NoChildren =  dplyr::n(),
    ) |> 
    dplyr::filter(parentNode != "World")
  
  out |>
    dplyr::left_join(parent_raw, by = c("Scale" = "parentNode")) |>
    dplyr::mutate(
      AreaSea = dplyr::case_when(
        NoChildren > 1 ~ TotalChildArea,
        TRUE ~ raw_area - dplyr::coalesce(TotalChildArea, 0)
      )
    ) |>
    dplyr::select(Scale, AreaSea)
  
  
  # #local function to calculate AreaSea, the naive way (i.e. without "nesting" complications)
  # AreaSea4Scale <- function(forScale) {
  #   ScaleArea <- all.TotalArea$TotalArea[all.TotalArea$Scale == forScale]
  #   ScaleFracSea <- all.FRACsea$FRACsea[all.FRACsea$Scale == forScale]
  #   return(ScaleArea * ScaleFracSea)
  # }
  # 
  # if (ScaleName %in% c("Regional", "Arctic")) {
  #   return(AreaSea4Scale(ScaleName))
  # }
  # 
  # if (ScaleName == "Continental") {
  #   #TotalArea * FRACsea - (TotalArea * FRACsea) for Regional
  #   return(AreaSea4Scale("Continental") - AreaSea4Scale("Regional"))
  # }
  # 
  # ContinentalInModerate <- T #For now ! not yet an input option
  # 
  # if ((ScaleName == "Moderate" & ContinentalInModerate) |
  #     (ScaleName == "Tropic" & !ContinentalInModerate)) {
  #   #TotalArea * FRACsea - (TotalArea * FRACsea) for Continental (including Regional)
  #   return(AreaSea4Scale(ScaleName) - AreaSea4Scale("Continental"))
  # } else {
  #   return(AreaSea4Scale(ScaleName))
  # }
  
}
