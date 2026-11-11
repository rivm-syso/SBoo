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
                          filterOn,
                          root_name = "World") {
      private$scale_structure <- private$ReadScaleStructure(
        ScalePath = ScalePath,
        dataPath = dataPath,
        root_name = root_name
      )
      
      private$ordered_structure <- private$get_total_order()
      private$ordered_structure <- private$ordered_structure |>
        dplyr::filter(ScaleName %in% filterOn)
    },    

    #' @description
    #' Walk the structure bottom-up and apply a function to each node.
    #'
    #' Uses \code{get_total_order()} and calls \code{fun(node, ...)}
    #' in that order.
    #'
    #' @param fun Function to apply; must accept at least a
    #'   \code{node} argument (character scalar).
    #' @param ... Additional arguments passed to \code{fun}.
    #' @return Invisibly, a list of results from \code{fun}.
    walk_bottom_up = function(fun, ...) {
      
      #keep aggregation results
      results <- purrr::map(ordered_structure, ~ fun(.x, ...))
      names(results) <- order
      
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