#' @title Area
#' @name Area
#' @param AREAland the land area in the considered compartment [m2]
#' @param AREAsea  the sea area in the considered compartment [m2]
#' @param landFRAC fraction of land in the considered compartment [-]
#' @param SubCompartName the subcompartment which is considered
#' @param ScaleName the scale which is considered
#' @return Area (but not for sediment) based on data for the SubCompartment / Scale
#' @export
Area <- function (AreaLand,
                  AreaSea,
                  landFRAC,
                  SubCompartName,
                  ScaleName,
                  parent) {
  
#  out <- parent$states$unique_for("SubCompart", "Scale") |> # we need all combination, see grouping to soils
  out <- tidyr::crossing(SubCompartName, ScaleName) |>
    dplyr::select(-SubCompartName, -ScaleName) |> # but not those...
    dplyr::left_join(AreaSea, "Scale") |>
    dplyr::left_join(AreaLand, "Scale") |>
    dplyr::mutate(
      SubCompart_used = dplyr::case_when(
        SubCompart == "lakesediment" ~ "lake",
        SubCompart == "freshwatersediment" ~ "river",
        TRUE ~ SubCompart
      )) |>
    dplyr::left_join(landFRAC, by = c("Scale", "SubCompart_used" = "SubCompart")) |>
    dplyr::mutate(
      area_raw = dplyr::case_when(
        SubCompart_used %in% c("air", "cloudwater") ~ AreaLand + AreaSea,
        SubCompart_used %in% c("sea", "marinesediment", "deepocean") ~ AreaSea,
        TRUE ~ landFRAC * AreaLand
      )
    ) |>
    # Scale vs ScaleName should be harmonised !
    dplyr::rename(ScaleName = Scale)
  
    # area; first preps
    parent_raw <- parent$parent_join(out) |> 
      dplyr::group_by(parentNode, SubCompart) |>
      dplyr::summarise(
        TotalChildArea = sum(area_raw, na.rm = T),
        NoChildren = dplyr::first(NoChildren)
      ) 
    
    # substract or sum children to parent   
    out <- out |>
      dplyr::left_join(
        parent_raw,
        by = c("ScaleName" = "parentNode",
               "SubCompart")
      ) |>
      dplyr::mutate(
        Area = dplyr::case_when(
          NoChildren > 1 ~ sum(TotalChildArea, na.rm = T), #grouping TODO?
          TRUE ~ area_raw - dplyr::coalesce(TotalChildArea, 0)
        ) 
      )
    
    # also subtract agriculturalsoil and naturalsoil from TotalChildArea to othersoil for Scales without those SubComparts
    agri_natural <- out |>
      dplyr::filter(is.na(area_raw) & !is.na(TotalChildArea) & SubCompart %in% c("agriculturalsoil", "naturalsoil")) |>
      dplyr::group_by(ScaleName) |>
      dplyr::summarise(
        areatosoil = sum(TotalChildArea)) |>
      dplyr::ungroup() |>
      dplyr::mutate(SubCompart = "othersoil") |>
      dplyr::rename(Scale = ScaleName)
    
    out <- out |>
      dplyr::rename(Scale = ScaleName) |>
      dplyr::left_join(
        agri_natural,
        by = c("Scale", "SubCompart")
      ) |>
      dplyr::mutate(
        Area = Area - dplyr::coalesce(areatosoil, 0)
      ) |>
      parent$states$clipStates(NoSpeciesKey=TRUE)
      

  out <- out |>
    dplyr::select(Scale, SubCompart, Area) |>
    dplyr::arrange(Scale, SubCompart, Area)
  
  return(data.frame(out))

  # # easiest
  # if (SubCompartName %in% c("air", "cloudwater")) {
  #   return(AreaLand + AreaSea)
  # }
  # 
  # if (SubCompartName %in% c("sea", "marinesediment")) {
  #   return(AreaSea)
  # }
  # if (SubCompartName == "deepocean" &
  #     ScaleName %in% c("Arctic", "Moderate", "Tropic")) {
  #   return(AreaSea)
  # }
  # if (SubCompartName == "deepocean" &
  #     ScaleName %in% c("Regional", "Continental") &
  #     (!is.na(Regional_and_Continental_deepocean) && (isTRUE(Regional_and_Continental_deepocean) || Regional_and_Continental_deepocean == "TRUE"))) {
  #   return(AreaSea)
  # }
  # if (SubCompartName == "lakesediment" & ScaleName %in% c("Regional", "Continental")){
  #   return(all.landFRAC$landFRAC[all.landFRAC$SubCompart == "lake" & all.landFRAC$Scale == ScaleName] *AreaLand)
  # }
  # 
  # if (SubCompartName == "freshwatersediment" & ScaleName %in% c("Regional", "Continental")){
  #   return(all.landFRAC$landFRAC[all.landFRAC$SubCompart == "river" & all.landFRAC$Scale == ScaleName] *AreaLand)
  # }
  # 
  # 
  # # on land, lake, freshwater and soils;
  # if (ScaleName %in% c("Regional", "Continental")) {
  #   return(landFRAC * AreaLand)
  # }
  # 
  # # on land, on global scales: only naturalsoil 
  # #! Bij deze IF zijn alleen globale scales nog over, de parent clip states clipped natural soil uit deze schalen, 
  # #hier is enkel othersoil beschikbaar.
  # if (SubCompartName == "naturalsoil") {
  #   return(AreaLand)
  # }
  # 
  # #all other cases
  # return(NA)
}
