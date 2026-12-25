# =============================================================================
# AUXILIARY GENERAL FUNCTIONS
# =============================================================================

# =============================================================================
# Auxiliary print functions
# =============================================================================
#' @keywords internal

.print_header <- function(title) {
  cat("\n")
  cat(strrep("=", 50), "\n")
  cat(title, "\n")
  cat(strrep("=", 50), "\n")
}

#' @keywords internal
.print_block <- function(title, content, width = 40) {
  cat("\n", title, "\n", sep = "")
  cat(strrep("-", width), "\n")
  content()
  cat(strrep("-", width), "\n")
}

# =============================================================================
# Attach to project
# =============================================================================
#' @keywords internal

.attach_to_project <- function(
    proj,
    obj,
    slot,
    subtype
) {

  valid_slots <- c(
    "input",
    "data",
    "preprocessing",
    "analyses"
  )

  if (!inherits(proj, "metabol_project")) {
    stop("'proj' must be a metabol_project object.")
  }

  if (!slot %in% valid_slots) {
    stop(
      sprintf(
        "Invalid project slot '%s'.",
        slot
      )
    )
  }

  if (is.null(proj[[slot]])) {
    proj[[slot]] <- list()
  }

  proj[[slot]][[subtype]] <- obj

  # Return updated project
  proj

}

# =============================================================================
# Execute code with a temporary random seed
# =============================================================================
#' @keywords internal

.with_seed <- function(seed, code) {

  if (is.null(seed)) {
    return(code())
  }

  had_seed <- exists(
    ".Random.seed",
    envir = .GlobalEnv,
    inherits = FALSE
  )

  if (had_seed) {
    old_seed <- get(
      ".Random.seed",
      envir = .GlobalEnv
    )
  }

  on.exit({

    if (had_seed) {

      assign(
        ".Random.seed",
        old_seed,
        envir = .GlobalEnv
      )

    } else if (exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )) {

      rm(
        ".Random.seed",
        envir = .GlobalEnv
      )

    }

  }, add = TRUE)

  set.seed(seed)

  code()
}

# =============================================================================
# Check dependencies
# =============================================================================
#' @keywords internal

.check_dependencies <- function(pkgs, bioc = FALSE) {

  missing <- pkgs[
    !vapply(pkgs, requireNamespace,
            logical(1), quietly = TRUE)
  ]

  if (length(missing) > 0) {

    if (bioc && !requireNamespace("BiocManager", quietly = TRUE)) {
      stop(
        "Package 'BiocManager' is required to install ",
        "the missing Bioconductor dependencies.\n\n",
        "Install it using:\n",
        "install.packages('BiocManager')",
        call. = FALSE
      )
    }

    installer <- if (bioc) {
      paste0(
        "BiocManager::install(c(",
        paste(sprintf('"%s"', missing), collapse = ", "),
        "))"
      )
    } else {
      paste0(
        "install.packages(c(",
        paste(sprintf('"%s"', missing), collapse = ", "),
        "))"
      )
    }

    stop(
      paste0(
        "Missing required packages: ",
        paste(missing, collapse = ", "),
        "\n\nInstall using:\n",
        installer
      ),
      call. = FALSE
    )
  }
}

# ===============================================
# Safe summary statistics
# ===============================================
#' @keywords internal

.safe_stat <- function(x, fun, min_n = 1L) {

  x <- x[is.finite(x)]

  if (length(x) < min_n) {
    return(NA_real_)
  }

  result <- tryCatch(
    fun(x),
    error = function(e) NA_real_
  )

  if (length(result) != 1L || !is.finite(result)) {
    return(NA_real_)
  }

  as.numeric(result)
}
