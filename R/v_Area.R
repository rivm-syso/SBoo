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
                  Compartment,
                  parent) {
  
  out <- parent$states$asDataFrame |>
    dplyr::select(Scale, SubCompart) |>
    dplyr::distinct() |>
    dplyr::left_join(Compartment) |>
    dplyr::left_join(AreaSea, by = "Scale") |>
    dplyr::left_join(AreaLand, by = "Scale") |> 
    dplyr::mutate(
      SubCompart_used = dplyr::case_when(
        SubCompart == "lakesediment" ~ "lake",
        SubCompart == "freshwatersediment" ~ "river",
        TRUE ~ SubCompart
      )
    ) |>
    dplyr::left_join(
      landFRAC,
      by = c("Scale", "SubCompart_used" = "SubCompart")
    ) |>
    dplyr::rename(ScaleName = Scale) |>
    dplyr::mutate(
      Area = dplyr::case_when(
        Compartment == "air" ~ AreaLand + AreaSea,
        !is.na(landFRAC) ~ landFRAC * AreaLand,
        is.na(landFRAC) & Compartment %in% c("sediment", "water") ~ AreaSea,
        is.na(landFRAC) & Compartment == "soil" ~ AreaLand,
        TRUE ~ NA_real_
      )
    ) |>
    dplyr::rename(Scale = ScaleName) |>
    dplyr::select(Scale, SubCompart, Area) |>
    dplyr::arrange(Scale, SubCompart, Area)
  
  return(data.frame(out))
}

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
  #}
