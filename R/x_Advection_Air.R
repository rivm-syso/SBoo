#' @title Advection of fluxes of air between scales 
#' @name x_Advection_air
#' @description Calculation using AirFlow, but adjust to mass balance volume flows
#' @param AirFlow to pick for the "from" scale 
#' @param ScaleName name of the scale of the source/sink of the process
#' @param Remove_global If this variable is TRUE, the global scales (Arctic, Moderate and Tropic) are removed
#' @return x.Advection_Air, the flow
#' @export
x_Advection_Air <- function(AirFlow, parent){
  # The airflow was step 1; now the corrections for the mass balance to add up..
  # "normal" k is 1/Tau ;  Airflow = Volume/Tau
  
  # The logic has changed from hard coded rules to general rules that relate 
  # to the nesting / siblings of scales:
  # 1) If a scales has 1 nested "child" that child is calculated first; 
  # the advection the other way around is the same
  # 2) for siblings (same parent and a common border) the order is set by the order in the Scales.json
  # If a sibling has a value (is calculated earlier) the advection the other way around is the same
  
  out <- parent$from_toScaleAdvection("up") |>
    dplyr::left_join(AirFlow, by = c("from.Scale" = "Scale")) |>
    dplyr::rename(origFlow = AirFlow) |>
    # may the other way, minding mass balance
    dplyr::left_join(AirFlow, by = c("to.Scale" = "Scale")) |>
    dplyr::rename(reverseFlow = AirFlow) |>
    # the order determines priority
    dplyr::mutate(flow = NA) 
  
  # Scales with NeighbourType "nested" 
  nested_flow <- out |>
    dplyr::filter(NeighbourType == "nested") |>
    dplyr::select(Scale = to.Scale, nestedflow = origFlow)
  # Subtract nested flow where NeighbourType == enclosed and from.scale is nested
  out <- out |>
    dplyr::left_join(nested_flow, by = c("from.Scale" = "Scale")) |>
    dplyr::mutate(
      nestedflow = dplyr::if_else(
        NeighbourType == "nested",
        nestedflow,
        NA_real_
      ),
      origFlow = origFlow - dplyr::coalesce(nestedflow, 0),
      
      # Give corrected rows priority by lowering their comparison value
      priority = dplyr::if_else(
        !is.na(nestedflow),
        -row_no,
        row_no
      ),
      reverse_priority = priority[match(row_no_rev, row_no)],
      
      flow = dplyr::case_when(
        priority > reverse_priority ~ origFlow[match(row_no_rev, row_no)],
        .default = origFlow
      )
    )
  
  # finally
  out |>
    # remove columns
    dplyr::select(from.Scale, to.Scale, SubCompart = SubCompart.x, flow) 
}