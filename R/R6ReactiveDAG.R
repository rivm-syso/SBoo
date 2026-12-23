ReactiveDAG <- R6::R6Class(
  "ReactiveDAG",
  public = list(
    session = NULL,
    nodes = NULL,
    sources = NULL,
    params = NULL,
    debugR = NULL,
    profile = FALSE,
    
    initialize = function(params = list(), parent = NULL, debugR = FALSE, profile = FALSE) {
      if (!is.logical(profile) || length(profile) != 1L || is.na(profile)) {
        stop("`profile` must be TRUE or FALSE.", call. = FALSE)
      }
      # Existing initialization...
      self$profile <- profile
      
      # add parent (i.e. an SBcore) into params; it will be non-reactive, like other params
      if (!is.null(parent)) {
        params$parent <- parent
      }
      
      self$session <- shiny::MockShinySession$new()
      self$nodes   <- list()
      self$sources <- list()
      self$params  <- list2env(params, parent = emptyenv())
      self$debugR  <- debugR
    },
    
    add_source = function(name, value = NULL) {
      if (name %in% names(self$sources)) {
        stop("Source already exists; use set_source() to update it.", call. = FALSE)
      }
      
      if (is.character(value) &&
          length(value) == 1L &&
          !is.na(value) &&
          value == "NA") {
        value <- NA
      }
      
      shiny::withReactiveDomain(self$session, {
        self$sources[[name]] <- shiny::reactiveVal(value)
      })
    },
    
    set_source = function(name, value) {
      if (!name %in% names(self$sources)) {
        self$add_source(name, value)
      } else {
        self$sources[[name]](value)
      }
    },
    
    add_node_reactive = function(node_name, node_fun_name = node_name, debug = self$debugR) {
      if (node_name %in% names(self$nodes)) {
        stop("Node already exists: ", node_name, call. = FALSE)
      }
      if (node_name %in% names(self$sources)) {
        stop("A source with this name already exists: ", node_name, call. = FALSE)
      }
      if (exists(node_name, envir = self$params, inherits = FALSE)) {
        stop("A parameter with this name already exists: ", node_name, call. = FALSE)
      }
      
      fun_env <- parent.frame()
      node_fun <- get(
        node_fun_name,
        envir = fun_env,
        mode = "function",
        inherits = TRUE
      )
      
      private$node_times[[node_name]] <- list(
        calls        = 0L,
        errors       = 0L,
        last_user    = NA_real_,
        last_system  = NA_real_,
        total_user   = 0,
        total_system = 0,
        max_cpu      = 0
      )
      
      record_time <- function(user, system, failed) {
        stats <- private$node_times[[node_name]]
        
        stats$calls <- stats$calls + 1L
        stats$errors <- stats$errors + as.integer(failed)
        stats$last_user <- user
        stats$last_system <- system
        stats$total_user <- stats$total_user + user
        stats$total_system <- stats$total_system + system
        stats$max_cpu <- max(stats$max_cpu, user + system)
        
        private$node_times[[node_name]] <- stats
      }
      
      wrapped <- private$make_smart_wrapper(
        fun          = node_fun,
        fun_name     = node_fun_name,
        fun_env      = fun_env,
        get_reactive = function(name) private$get_reactive(name),
        debug        = debug,
        profile      = self$profile,
        record_time  = record_time
      )
      
      shiny::withReactiveDomain(self$session, {
        node_implementation <- shiny::reactiveVal(wrapped)
        private$node_implementations[[node_name]] <- node_implementation
        
        self$nodes[[node_name]] <- shiny::reactive({
          current_fun <- node_implementation()
          current_fun()
        })
      })
    },
    
    replace_node_with_source = function(name, value) {
      if (!name %in% names(self$nodes)) {
        stop("Unknown node: ", name, call. = FALSE)
      }
      if (name %in% names(self$sources)) {
        stop("A source with this name already exists: ", name, call. = FALSE)
      }
      if (exists(name, envir = self$params, inherits = FALSE)) {
        stop("A parameter with this name already exists: ", name, call. = FALSE)
      }
      
      implementation <- private$node_implementations[[name]]
      if (is.null(implementation)) {
        stop("No implementation found for node: ", name, call. = FALSE)
      }
      
      self$add_source(name, value)
      source <- self$sources[[name]]
      
      self$nodes[[name]] <- NULL
      private$node_implementations[[name]] <- NULL
      
      # Invalidate the old node and its dependents. The old node now returns
      # the source value if anything still holds a reference to it.
      implementation(function() source())
      
      invisible(self)
    },
    
    get_value = function(name) {
      #browser()
      if (name %in% names(self$sources)) {
        shiny::isolate(self$sources[[name]]())
      } else if (name %in% names(self$nodes)) {
        shiny::isolate(self$nodes[[name]]())
      } else if (exists(name, envir = self$params, inherits = FALSE)) {
        get(name, envir = self$params, inherits = FALSE)
      } else {
        stop("Unknown dependency: ", name, call. = FALSE)
      }
    },
    
    list_all_data = function(nodes_only = F) {
      if (nodes_only) {
        vars_in_DAG <- names(self$nodes)
      } else {
        vars_in_DAG <- self$knowns
      }
      list_of_data <- list()
      for (v_ar in vars_in_DAG) {
        v_arvalue <- self$get_value(v_ar)
        if (any(class(v_arvalue) %in% c("numeric", "data.frame"))) {
          list_of_data[[v_ar]] <- v_arvalue
        } else {# indicate other type, no values
          list_of_data[[v_ar]] <- class(v_ar)
        }
      }
      return(list_of_data)
    },
    get_node_times = function() {
      node_names <- names(private$node_times)
      
      if (length(node_names) == 0L) {
        return(data.frame(
          node = character(),
          active = logical(),
          calls = integer(),
          errors = integer(),
          last_user_seconds = numeric(),
          last_system_seconds = numeric(),
          last_cpu_seconds = numeric(),
          total_user_seconds = numeric(),
          total_system_seconds = numeric(),
          total_cpu_seconds = numeric(),
          mean_cpu_seconds = numeric(),
          max_cpu_seconds = numeric()
        ))
      }
      
      rows <- lapply(node_names, function(node_name) {
        stats <- private$node_times[[node_name]]
        total_cpu <- stats$total_user + stats$total_system
        
        data.frame(
          node = node_name,
          active = node_name %in% names(self$nodes),
          calls = stats$calls,
          errors = stats$errors,
          last_user_seconds = stats$last_user,
          last_system_seconds = stats$last_system,
          last_cpu_seconds = stats$last_user + stats$last_system,
          total_user_seconds = stats$total_user,
          total_system_seconds = stats$total_system,
          total_cpu_seconds = total_cpu,
          mean_cpu_seconds = if (stats$calls > 0L) total_cpu / stats$calls else NA_real_,
          max_cpu_seconds = stats$max_cpu
        )
      })
      
      do.call(rbind, rows)
    },
    
    reset_node_times = function() {
      for (node_name in names(private$node_times)) {
        private$node_times[[node_name]] <- list(
          calls        = 0L,
          errors       = 0L,
          last_user    = NA_real_,
          last_system  = NA_real_,
          total_user   = 0,
          total_system = 0,
          max_cpu      = 0
        )
      }
      
      invisible(self)
    }
  ),
  
  active = list(
    knowns = function(value){
      if (missing(value)) {
        c(names(self$nodes), names(self$sources), names(self$params))
      } else { 
        stop("knowns is read-only")
      }
    },
    dataNames = function(value){
      if (missing(value)){
        names(self$sources)
      } else { 
        stop("dataNames is read-only")
      }
    }
  ),
  
  
  ###########
  private = list(
    
    node_implementations = list(),
    node_times = list(),  #for timing

    get_reactive = function(name) {
      lookup_name <- sub("^(to|all)\\.", "", name)
      
      if (lookup_name %in% names(self$sources)) {
        self$sources[[lookup_name]]()
      } else if (lookup_name %in% names(self$nodes)) {
        self$nodes[[lookup_name]]()
      } else if (exists(lookup_name, envir = self$params, inherits = FALSE)) {
        get(lookup_name, envir = self$params, inherits = FALSE)
      } else {
        stop("Unknown dependency: ", name, call. = FALSE)
      }
    },
    
    make_smart_wrapper = function(
    fun,
    fun_name,
    fun_env,
    get_reactive,
    debug = FALSE,
    profile = FALSE,
    record_time = NULL
    ) {
      fun_formals <- names(formals(fun))
      arg_names <- fun_formals[fun_formals != "..."]
      
      function() {
        args <- setNames(lapply(arg_names, get_reactive), arg_names)
        
        if (debug) {
          message("Running node: ", fun_name)
        }
        
        if (!isTRUE(profile)) {
          return(do.call(fun, args))
        }
        
        started <- proc.time()
        failed <- TRUE
        
        on.exit({
          elapsed <- proc.time() - started
          record_time(
            user = elapsed[["user.self"]],
            system = elapsed[["sys.self"]],
            failed = failed
          )
        }, add = TRUE)
        
        result <- do.call(fun, args)
        failed <- FALSE
        result
      }
    }
  )
)