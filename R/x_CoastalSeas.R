#' @title ContSea2Reg
#' @name x_CoastalSeas
#' @description THe mixing of continental and regional sea's  is based on a factor of 9 times the discharge rate of the regional freshwater to regional sea.
#' @param x_River2Sea from river discharge rate, see x_RiverDischarge [s-1]
#' @return additional flux from continental sea to regional
#' @export
x_CoastalSeas <- function(x_River2Sea, TAUsea, Volume, parent, ScaleIsGlobal) {
  
  # helper data, which (kind) parent scale relations? We need the enclosing parent that may have sea
  parent_scale <- parent$from_toScaleAdvection() |>
    dplyr::filter(NeighbourType == "nested") |>
    dplyr::select(from.Scale, to.Scale)

  out <- x_River2Sea |> 
    dplyr::left_join(parent_scale, by = "from.Scale") |>
    dplyr::left_join(ScaleIsGlobal, by = c("to.Scale.y" = "Scale")) |>
    dplyr::filter(!ScaleIsGlobal) |>
  
    dplyr::mutate(flow = (10 - 1) * flow, # flow from River2Sea!
                  from.SubCompart = "sea") |>
    dplyr::rename(to.Scale = to.Scale.y) |>
    dplyr::select( from.Scale, to.SubCompart, from.SubCompart, to.Scale, flow)
  
  ## and vice versa
  out <- out |>
    dplyr::bind_rows(out |> # rename does not work
                       dplyr::mutate(tmp = from.Scale,
                                     from.Scale = to.Scale,
                                     to.Scale = tmp) |>
                       dplyr::select(-tmp))
    
  # and global parents have sea current with nested children
  GlobalSea2Nested <- parent$from_toScaleAdvection() |>
    dplyr::filter(NeighbourType == "nested") |>
    dplyr::left_join(ScaleIsGlobal, by = c("to.Scale" = "Scale")) |>
    dplyr::filter(ScaleIsGlobal) |>
    dplyr::select(from.Scale, to.Scale) |>
    dplyr::left_join(TAUsea, by = c("to.Scale" = "Scale"))
  seaVolume <- Volume |>
    dplyr::filter(SubCompart == "sea") |>
    dplyr::select(-SubCompart) 
  GlobalSea2Nested <- GlobalSea2Nested |>
    dplyr::left_join(seaVolume, by = c("to.Scale" = "Scale")) |>
    # and 2 subtract child-childs flow 
    dplyr::left_join(out, by = c("from.Scale" = "to.Scale")) |>
    dplyr::mutate(seaflow = Volume/TAUsea - flow) |>
    dplyr::select("from.Scale", "to.Scale",
                  "to.SubCompart", "from.SubCompart",
                  flow = seaflow)
  # and vice versa
  Nested2GlobalSea <- GlobalSea2Nested |>
    dplyr::rename(from.Scale = to.Scale,
                  to.Scale = from.Scale)
  
  #concat and return

  return(dplyr::bind_rows(out, GlobalSea2Nested, Nested2GlobalSea))  
  
  # # NB the regional river discharge determines the sea flow from continental!!
  # x_RiverDischarge <- all.x_RiverDischarge$flow[all.x_RiverDischarge$fromScale == "Regional"]
  # 
  # return((10 - 1) * x_RiverDischarge) # 10-1 based on SB4.01, maybe change to TAU based approach!
}
