#' ScaleStructure class
#'
#' Encapsulates a hierarchical scale structure (tree) and provides methods
#' to validate, compute processing order, and traverse the structure.
#'
#' @export
ScaleStructure <- R6::R6Class(
  "ScaleStructure",
  
  private = list(
    #' @field scale_structure tibble with at least columns:
    #'   - ScaleName (character)
    #'   - parentNode    (character)
    #'   - file_order (integer or numeric)
    scale_structure = NULL,
    ordered_structure = NULL, # tibble sorted bottom-up,
    max_depth = NULL,
    parent_lookup = NULL,
    #' Read and validate a scale structure from JSON
    #'
    #' This method reads a JSON file describing a hierarchical scale structure,
    #' validates its contents, and returns a tibble suitable for further
    #' processing. The JSON is expected to be an array of objects, each
    #' representing one scale node with fields:
    #' \itemize{
    #'   \item \code{ScaleName}: character, name of the scale (required).
    #'   \item \code{ParentScale}: character, name of the parent scale (optional).
    #'   \item \code{ConnectingSiblings}: character vector of sibling scale
    #'         names (optional).
    #' }
    #'
    #' The method:
    #' \itemize{
    #'   \item Resolves \code{ScalePath} either as a full path or relative
    #'         to \code{private$myDataLocation}.
    #'   \item Ensures all nodes have a non-empty, unique \code{ScaleName}.
    #'   \item Normalizes missing/empty \code{ParentScale} to \code{root_name}.
    #'   \item Ensures all parentNode and sibling references point to existing nodes.
    #'   \item Adds a root node if \code{root_name} is not present in the JSON.
    #' }
    #'
    #' @param ScalePath Character scalar. Path to the JSON file, either an
    #'   absolute path or relative to \code{private$myDataLocation}.
    #' @param root_name Character scalar. Name of the root node to use when
    #'   \code{ParentScale} is missing or empty. Defaults to \code{"World"}.
    #'
    #' @return A tibble with columns:
    #'   \itemize{
    #'     \item \code{ScaleName}: character, node name.
    #'     \item \code{parentNode}: character, parent node name or \code{NA} for root.
    #'     \item \code{siblings}: list-column of character vectors with sibling names.
    #'     \item \code{file_order}: integer, original order in the JSON file.
    #'   }
    #'
    #' @throws Error if:
    #'   \itemize{
    #'     \item The JSON file does not exist.
    #'     \item The JSON is empty or not an array of objects.
    #'     \item Any node is missing \code{ScaleName} or has an empty name.
    #'     \item \code{ScaleName} values are not unique.
    #'     \item Any \code{ParentScale} does not match a \code{ScaleName}.
    #'     \item Any \code{ConnectingSiblings} does not match a \code{ScaleName}.
    #'   }
    ReadScaleStructure = function(ScalePath, dataPath = NULL, root_name = "World"){ 
      
      # find file as full path, or in myDataLocation 
      if (file.exists(ScalePath)) {
        path <- ScalePath
      } else {
        path <- file.path(dataPath, ScalePath)
      }
      if (!file.exists(path)) {
        stop(paste("json file for Scale does not exist:", path))
      }
      raw <- jsonlite::read_json(path, simplifyVector = FALSE)
      if (!is.list(raw) || length(raw) == 0) {
        stop("JSON must be a non-empty array of scale objects.")
      }
      
      nodes <- tidyr::tibble(
        file_order = seq_along(raw),
        id = purrr::map_chr(raw, \(x) x$ScaleName %||% NA_character_),
        name = id,
        parent_raw = purrr::map_chr(raw, \(x) x$ParentScale %||% ""),
        siblings = purrr::map(raw, \(x) x$ConnectingSiblings %||% character())
      ) |>
        dplyr::mutate(
          parentNode = dplyr::na_if(parent_raw, ""),
          parentNode = dplyr::if_else(is.na(parentNode), root_name, parentNode),
          ScaleName = id,
          siblings = purrr::map(siblings, as.character)
        ) |>
        dplyr::select(ScaleName, parentNode, siblings, file_order)
      
      if (any(is.na(nodes$ScaleName) | nodes$ScaleName == "")) {
        stop("Every node must have a non-empty `ScaleName`.")
      }
      
      if (any(duplicated(nodes$ScaleName))) {
        dup_ids <- nodes$ScaleName[duplicated(nodes$ScaleName)] |> unique()
        stop(
          paste0(
            "ScaleName values must be unique. Duplicates: ",
            paste(dup_ids, collapse = ", ")
          )
        )
      }
      
      root_row <- dplyr::tibble(
        ScaleName = root_name,
        parentNode = NA_character_,
        siblings = list(character()),
        file_order = 0L
      )
      
      if (root_name %in% nodes$ScaleName) {
        nodes <- nodes |>
          dplyr::mutate(
            parentNode = dplyr::if_else(ScaleName == root_name, NA_character_, parentNode)
          )
      } else {
        nodes <- dplyr::bind_rows(root_row, nodes)
      }
      
      unknown_parents <- nodes |>
        dplyr::filter(!is.na(parentNode), !parentNode %in% ScaleName)
      
      if (nrow(unknown_parents) > 0) {
        stop(
          paste0(
            "Some `ParentScale` values do not match any `ScaleName`: ",
            paste(unique(unknown_parents$parentNode), collapse = ", ")
          )
        )
      }
      
      unknown_siblings <- nodes |>
        dplyr::mutate(bad_siblings = purrr::map(siblings, \(x) x[!x %in% nodes$ScaleName])) |>
        dplyr::filter(purrr::map_int(bad_siblings, length) > 0)
      
      if (nrow(unknown_siblings) > 0) {
        bad_names <- unknown_siblings$bad_siblings |>
          unlist() |>
          unique()
        
        stop(
          paste0(
            "Some `ConnectingSiblings` values do not match any `ScaleName`: ",
            paste(bad_names, collapse = ", ")
          )
        )
      }
      
      nodes |>
        dplyr::arrange(file_order)
      
    },
    
    #' @description
    #' Compute total bottom-up processing order.
    #'
    #' Nodes are ordered by:
    #'   1. depth (deepest / lowest-level first),
    #'   2. within each depth, \code{file_order} (ascending).
    #'
    #' @return A tibble with the same columns as the internal scale structure,
    #'   plus \code{depth}, ordered in bottom-up processing order.
    get_total_order = function() {
      df <- private$scale_structure #it's used twice
      private$scale_structure |>
        dplyr::rowwise() |>
        dplyr::mutate(
          depth = {
            node   <- ScaleName
            parent <- parentNode
            d      <- 0L
            
            # walk up the tree
            while (!is.na(parent)) {
              d <- d + 1L
              parent <- df$parentNode[df$ScaleName == parent]
              # if parent not found, stop to avoid infinite loop
              if (length(parent) == 0) parent <- NA
            }
            d
          }
        ) |>
        dplyr::arrange(dplyr::desc(.data$depth), .data$file_order)
    },
    #' @description
    #' Internal helper: compute depth (distance to root) for a single node.
    #'
    #' @param node Character scalar, name of the node.
    #' @param df   Tibble/data.frame with columns ScaleName and parent.
    #' @return Integer scalar depth (0 = root-level).
    get_depth = function(node, df) {
      depth <- 0L
      
      repeat {
        parent <- df |>
          dplyr::filter(.data$ScaleName == node) |>
          dplyr::pull(.data$parent)
        
        if (length(parent) == 0 ||
            is.na(parent) ||
            parent == "" ||
            !(parent %in% df$ScaleName)) {
          break
        }
        
        depth <- depth + 1L
        node  <- parent
      }
      
      depth
    }
  ),
  
  public = list(
    #' @description
    #' Create a new ScaleStructure object from a JSON definition.
    #'
    #' This constructor reads the scale structure from a JSON file,
    #' normalizes and validates it, and stores the resulting tibble
    #' internally. The JSON is expected to be an array of objects with
    #' fields \code{ScaleName}, \code{ParentScale}, and optionally
    #' \code{ConnectingSiblings}.
    #'
    #' The path is resolved either directly (if it exists) or relative to
    #' \code{private$myDataLocation}.
    #'
    #' @param ScalePath Character scalar. Path to the JSON file defining the
    #'   scale structure. Can be an absolute path or relative to
    #'   \code{private$myDataLocation}.
    #' @param root_name Character scalar. Name of the root node to use when
    #'   \code{ParentScale} is missing or empty. Defaults to \code{"World"}.
    #'
    #' @return A new \code{ScaleStructure} object.
    initialize = function(ScalePath, 
                          dataPath,
                          filterOn = NULL,
                          root_name = "World") {
      private$scale_structure <- private$ReadScaleStructure(
        ScalePath = ScalePath,
        dataPath = dataPath,
        root_name = root_name
      )
      
      private$ordered_structure <- private$get_total_order()
      private$max_depth <- max(private$ordered_structure$depth)
      # apply filter only if filterOn is non-NULL
      if (!is.null(filterOn)) {
        private$ordered_structure <- private$ordered_structure |>
          dplyr::filter(ScaleName %in% filterOn)
      }
      
      # Build a lookup table of child -> parent from the internal scale structure
      # (ScaleName = child, parentNode = parent)
      private$parent_lookup <- private$scale_structure |>
        dplyr::select(ScaleName, parentNode) |>
        dplyr::distinct() |>
        dplyr::group_by(parentNode) |>
        dplyr::summarise(
          NoChildren = dplyr::n(),
          .groups = "drop"
        ) |> 
        na.omit() |>
        # expand to (Child)Scale, we want this available to join on that level!
        dplyr::inner_join(private$scale_structure |> 
                      dplyr::select (ScaleName, parentNode))
    },

    
    #' @description
    #' Join parent-level data onto each row based on the hierarchy.
    #'
    #' For each row in \code{DataInFrame}, the function determines its parent
    #' using the internal scale structure (\code{parentNode}) and then performs
    #' a left join to attach the corresponding parent row.
    #'
    #' @param DataInFrame A data.frame or tibble containing node-level data.
    #'   Must include a \code{ScaleName} column identifying the node.
    #' @param ParentData Optional data.frame or tibble containing parent-level
    #'   data. Must include a \code{ScaleName} column identifying the parent
    #'   node. If \code{NULL} (default), the internal scale structure is used
    #'   as the parent table.
    #'
    #' @return A data.frame/tibble with:
    #'   \itemize{
    #'     \item all columns from \code{DataInFrame},
    #'     \item a \code{parentNode} column (parent name),
    #'     \item and all columns from \code{ParentData} for the matched parent
    #'           rows (with suffix \code{"_parent"} where needed).
    #'   }
    #'
    #' @details
    #' The join is effectively performed as:
    #' \code{DataInFrame$parentNode} \eqn{\longleftarrow} \code{ParentData$ScaleName},
    #' using a left join so that all rows from \code{DataInFrame} are retained
    #' even when there is no matching parent (e.g., for the root).
    parent_join = function(DataInFrame) {
      
      # Ensure ScaleName column is present in DataInFrame
      if (!"ScaleName" %in% colnames(DataInFrame)) {
        if("Scale" %in% colnames(DataInFrame)) {
          DataInFrame <- dplyr::mutate(ScaleName = Scale)
        } else 
        stop("`DataInFrame` must contain a `ScaleName` or a `Scale` column.")
      }
      
      # Add the parent_lookup to the incoming data
      DataInFrame |>
        dplyr::left_join(private$parent_lookup)
      
    },
    
    from_to = function(tree_direction = c("up", "down")){
      
      direction <- match.arg(tree_direction)
      
      # create a sibling-dataframe with the data from siblings for each row of dataInFrame
      xpanded_siblings <- private$ordered_structure |>
        dplyr::select(ScaleName, siblings) |>
        tidyr::unnest_longer(siblings, values_to = "NeighbourScale")|>
        dplyr::mutate(NeighbourType = "siblings") 
      
      nested <-  private$ordered_structure |>
        dplyr::select(ScaleName, parentNode) |>
        dplyr::filter(parentNode != "World") |>
        dplyr::rename(NeighbourScale = parentNode) |>
        dplyr::mutate(NeighbourType = "nested")

      encaps <- nested |> # reversed of nested
        swap_names("NeighbourScale", "ScaleName") |>
        dplyr::mutate(NeighbourType = "enclosed")
        
      neighbours <- dplyr::bind_rows(xpanded_siblings, 
                                     nested, encaps) |>
        
        dplyr::rename(from.Scale = ScaleName,
                      to.Scale = NeighbourScale) 
      
      ord <- private$ordered_structure
      if (direction == "up") {
        ord <- ord |>
          dplyr::arrange(dplyr::desc(.data$depth), .data$file_order)
      } else {
        ord <- ord |>
          dplyr::arrange(.data$depth, .data$file_order)
      }
      
      neighbours <- neighbours |>
        dplyr::mutate(
          from.Scale = factor(from.Scale, levels = ord$ScaleName, ordered = TRUE),
          to.Scale   = factor(to.Scale,   levels = ord$ScaleName, ordered = TRUE)
        ) |>
        dplyr::arrange(from.Scale, to.Scale) |>
        dplyr::arrange(from.Scale, to.Scale) |>
        dplyr::mutate(row_no = dplyr::row_number()) 
      
      neighbours |> 
        dplyr::left_join(
          neighbours |>
            dplyr::select(row_no_rev = row_no,
                          to.Scale, from.Scale),
          by = c("from.Scale" = "to.Scale",
                 "to.Scale" = "from.Scale")
        ) 
    },
    
    #' @description
    #' Walk the structure and apply a function to each node.
    #'
    #' The walking order is determined by \code{private$ordered_structure},
    #' which is computed by \code{get_total_order()} in the constructor.
    #' By default, nodes are processed bottom-up (deepest nodes first).
    #'
    #' @param dataInFrame A data.frame or tibble containing data for the nodes.
    #'   It must at least contain a \code{ScaleName} column that can be
    #'   joined to the internal scale structure.
    #' @param fun Function to apply to each node. It should accept at least
    #'   a data slice for the current node (typically a one-row tibble after
    #'   matching on \code{ScaleName}), e.g. \code{fun(node_data, ...)}.
    #' @param direction Character scalar, either \code{"up"} (default) to walk
    #'   bottom-up (deepest nodes first) or \code{"down"} to walk top-down
    #'   (root / shallowest nodes first).
    #' @param ... Additional arguments passed to \code{fun}.
    #'
    #' @return Invisibly, a list of results from \code{fun}, in the order in
    #'   which nodes were processed.
    walk_structure = function(dataInFrame, fun,
                              direction = c("up", "down")) {
      
      direction <- match.arg(direction)
      
      dataIn <- dataInFrame |>
        dplyr::left_join(
          private$ordered_structure |>
            dplyr::select(ScaleName, depth, file_order),
        by = c("Scale" = "ScaleName")  
        )
      
      # TODO from_to
      
      current_state <- dataIn |> 
        dplyr::mutate(result = NA) # prep result column
      
      current_state <- do.call(fun, list(current_state))
      
      invisible(current_state)
    },
    
    #' @description
    #' Get underlying scale structure data.
    #'
    #' @return Tibble/data.frame used to define the structure.
    get_ordered_structure = function() {
      private$ordered_structure
    }
  )
)