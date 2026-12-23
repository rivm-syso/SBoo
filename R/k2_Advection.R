#' @title from flow to Advection "process"
#' @name k2_Advection
#' @description Calculation of k, given a Flow-dataframe
#' @param flow advection rate [m/s]
#' @param Volume volume of compartment [m3]
#' @return Rate constant for 1st order process associated with fluxes
#' @importFrom rlang :=
#' @importFrom rlang !!
#' @importFrom rlang sym
#' @export
#' 

k2_Advection <- function(flow, Volume, process_name) {
  
  # dimension that were not the changing dimension 
  dimNames <- colnames(flow)[colnames(flow) %in% The3D]
  process_name <- gsub(x = process_name, pattern = "x_", replacement = "k_")
  
  if ("Scale" %in% dimNames) {
    flow <- flow |>
      dplyr::rename(to.Scale = Scale) |>
      dplyr::mutate(from.Scale = to.Scale)
  }
  if ("SubCompart" %in% dimNames) {
    flow <- flow |>
      dplyr::rename(to.SubCompart = SubCompart) |>
      dplyr::mutate(from.SubCompart = to.SubCompart)
  }
  
  out <- flow |>
    dplyr::left_join(Volume, by = c("from.Scale" = "Scale", "from.SubCompart" = "SubCompart")) |>            # 
    dplyr::mutate(k = flow / Volume,
                  process = process_name) |>
    dplyr::select(-Volume, -flow) 

  return(out) 
}