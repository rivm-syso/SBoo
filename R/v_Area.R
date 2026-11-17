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
  
  out <- parent$states$unique_for("SubCompart", "Scale") |>
    dplyr::left_join(AreaSea, "Scale") |>
    dplyr::left_join(AreaLand, "Scale") |>
    dplyr::mutate(
      SubCompart_used = dplyr::case_when(
        SubCompartName == "lakesediment" ~ "lake",
        SubCompartName == "freshwatersediment" ~ "river",
        TRUE ~ SubCompartName,
      )) |>
    dplyr::left_join(landFRAC, c("Scale", c("SubCompart" = "SubCompart_used"))) |>
    dplyr::mutate(
      landFRAC_used = dplyr::case_when(
        SubCompartName == "lakesediment" ~ "lake",
        SubCompartName == "freshwatersediment" ~ "river",
        TRUE ~ SubCompartName,
      ),
      Area = dplyr::case_when(
        SubCompartName %in% c("air", "cloudwater") ~ AreaLand + AreaSea,
        SubCompartName %in% c("sea", "marinesediment", "deepocean") ~ AreaSea,
        TRUE ~ landFRAC_used * AreaLand
      )
    ) |>
    dplyr::group_by(Scale) |>
    dplyr::mutate(groupedArea = blah)
  
  out <- parent$walk_Scale_up(out, fun = {
    dplyr::mutate(Area = Area - groupedArea)
  })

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
