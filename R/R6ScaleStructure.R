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
    parent_join = function(DataInFrame, ParentData = NULL) {
      
      # Ensure ScaleName column is present in DataInFrame
      if (!"ScaleName" %in% colnames(DataInFrame)) {
        stop("`DataInFrame` must contain a `ScaleName` column.")
      }
      
      # Build a lookup table of child -> parent from the internal scale structure
      # (ScaleName = child, parentNode = parent)
      parent_lookup <- private$scale_structure |>
        dplyr::select(ScaleName, parentNode)
      
      # Add the parentNode name to the incoming data
      data_with_parent <- DataInFrame |>
        dplyr::left_join(parent_lookup, by = "ScaleName")
      
      # If no custom ParentData is supplied, default to using scale_structure itself
      if (is.null(ParentData)) {
        ParentData <- private$scale_structure
      }
      
      # ParentData must have a ScaleName column (parent key)
      if (!"ScaleName" %in% colnames(ParentData)) {
        stop("`ParentData` must contain a `ScaleName` column (parent identifier).")
      }
      
      # Perform a left join from child rows to their parent rows:
      # parentNode in data_with_parent -> ScaleName in ParentData
      out <- data_with_parent |>
        dplyr::left_join(
          ParentData,
          by = c("parentNode" = "ScaleName"),
          suffix = c("", "_parent")
        )
      
      out
    },
    
    #' @description
    #' Join sibling-level data onto each row based on the hierarchy.
    #'
    #' For each row in \code{DataInFrame}, the function determines its siblings
    #' using the internal scale structure and performs an inner join to attach
    #' the corresponding sibling rows. Because a node may have multiple siblings,
    #' the result can contain multiple rows per original node.
    #'
    #' Two main usage flavours are supported:
    #' \itemize{
    #'   \item \strong{"all"}: every sibling is treated symmetrically and may
    #'     appear as a base node itself; the full inner join of all sibling
    #'     combinations is returned.
    #'   \item \strong{"best"}: among a group of siblings, one is considered
    #'     the preferred or "better" representative based on the original
    #'     file order in the scale definition; the joined result is filtered
    #'     to retain only these preferred siblings.
    #' }
    #'
    #' @param DataInFrame A data.frame or tibble containing node-level data.
    #'   Must include a \code{ScaleName} column identifying the node.
    #' @param SiblingData Optional data.frame or tibble containing sibling-level
    #'   data. Must include a \code{ScaleName} column identifying the sibling
    #'   node. If \code{NULL} (default), the internal scale structure or an
    #'   associated data table is used as the sibling source.
    #' @param mode Character scalar indicating how to treat sibling groups.
    #'   One of:
    #'   \itemize{
    #'     \item \code{"all"}: keep all sibling combinations (default).
    #'     \item \code{"best"}: keep only the "best" sibling per group, where
    #'       "best" is determined by the original file order in the scale
    #'       definition (lowest \code{file_order}).
    #'   }
    #'
    #' @return A data.frame/tibble with:
    #'   \itemize{
    #'     \item all columns from \code{DataInFrame},
    #'     \item columns describing the matched sibling(s) from \code{SiblingData}
    #'       or the internal structure (typically with a suffix such as
    #'       \code{"_sibling"} where needed),
    #'     \item and potentially multiple rows per original node, one for each
    #'       matched sibling (subject to the \code{mode} filtering).
    #'   }
    #'
    #' @details
    #' The join is conceptually performed by:
    #' \enumerate{
    #'   \item Determining, for each \code{ScaleName} in \code{DataInFrame}, the
    #'     set of sibling names from the hierarchy.
    #'   \item Expanding rows so that each node-sibling pair becomes a row.
    #'   \item Performing an inner join between these sibling names and
    #'     \code{SiblingData} (or the internal structure) on \code{ScaleName}.
    #'   \item Optionally, if \code{mode = "best"}, filtering rows within each
    #'     sibling group to keep only the sibling with the most preferred
    #'     \code{file_order}.
    #' }
    sibling_join = function(DataInFrame, SiblingData = NULL,
                            mode = c("all", "best")) {
      
      mode <- match.arg(mode)
      
      # Check input
      if (!"ScaleName" %in% names(DataInFrame)) {
        stop("`DataInFrame` must contain a `ScaleName` column.")
      }
      
      # Use internal structure as sibling source if none provided
      if (is.null(SiblingData)) {
        SiblingData <- private$scale_structure
      }
      if (!"ScaleName" %in% names(SiblingData)) {
        stop("`SiblingData` must contain a `ScaleName` column.")
      }
      
      # 1. Build lookup: ScaleName -> siblings (character vector)
      #    We assume private$scale_structure has a list-column `siblings`
      sibling_lookup <- private$scale_structure |>
        dplyr::select(ScaleName, siblings)
      
      # 2. Attach siblings list to each row of DataInFrame
      data_with_siblings <- DataInFrame |>
        dplyr::left_join(sibling_lookup, by = "ScaleName")
      
      # If there is no `siblings` column (or all are NA), there is nothing to join
      if (!"siblings" %in% names(data_with_siblings)) {
        stop("No `siblings` column found in the internal scale structure.")
      }
      
      # 3. Expand rows: one row per node-sibling pair
      #    (drop rows where siblings is NULL / length 0)
      expanded <- data_with_siblings |>
        tidyr::unnest_longer(col = "siblings", values_to = "SiblingName") |>
        dplyr::filter(!is.na(.data$SiblingName))
      
      # If expansion results in zero rows, return an empty join result
      if (nrow(expanded) == 0) {
        # Return DataInFrame-like structure, but with sibling columns as join would
        # Not strictly necessary; simplest is to return empty tibble
        return(SiblingData[0, , drop = FALSE])
      }
      
      # 4. Inner join on sibling name to SiblingData
      joined <- expanded |>
        dplyr::inner_join(
          SiblingData,
          by = c("SiblingName" = "ScaleName"),
          suffix = c("", "_sibling")
        )
      
      # 5. If mode == "best", keep only the "best" sibling per base node
      #    "best" = sibling with smallest file_order in the scale definition.
      if (mode == "best") {
        # We need file_order for the sibling. If SiblingData does not contain
        # file_order, we pull it from private$scale_structure.
        if (!"file_order" %in% names(SiblingData)) {
          sibling_order <- private$scale_structure |>
            dplyr::select(ScaleName, file_order)
          
          joined <- joined |>
            dplyr::left_join(
              sibling_order,
              by = c("SiblingName" = "ScaleName")
            )
        }
        
        if (!"file_order" %in% names(joined)) {
          stop("No `file_order` available to determine 'best' sibling.")
        }
        
        # Group by base node (and possibly other identifying columns)
        # Here we group by the original ScaleName from DataInFrame.
        joined <- joined |>
          dplyr::group_by(.data$ScaleName) |>
          dplyr::slice_min(.data$file_order, with_ties = FALSE) |>
          dplyr::ungroup()
      }
      
      joined
    },
    
    aggregate_nested_child = function(DataInFrame, fun){
      
    },

    aggregate_children = function(DataInFrame, fun){
      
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
                              direction = c("up", "down"), ...) {
      
      direction <- match.arg(direction)
      
      # Join incoming data to ordered structure to have depth/file_order info
      dataIn <- dataInFrame |>
        dplyr::left_join(
          private$ordered_structure |>
            dplyr::select(ScaleName, depth, file_order),
          by = "ScaleName"
        )
      
      # Determine processing order based on direction
      ord <- private$ordered_structure
      if (direction == "up") {
        # bottom-up: deepest first, then file_order
        ord <- ord |>
          dplyr::arrange(dplyr::desc(.data$depth), .data$file_order)
      } else {
        # top-down: shallowest first, then file_order
        ord <- ord |>
          dplyr::arrange(.data$depth, .data$file_order)
      }
      
      # Prepare result container
      results <- vector("list", nrow(ord))
      
      # Walk in chosen order
      for (k in seq_len(nrow(ord))) {
        node_name <- ord$ScaleName[k]
        
        # Slice the corresponding rows from dataIn (usually one row)
        slice <- dataIn[dataIn$ScaleName == node_name, , drop = FALSE]
        
        # Apply user function
        results[[k]] <- fun(slice, ...)
      }
      
      invisible(results)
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