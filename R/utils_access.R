# =============================================================================
# INTERNAL HELPERS FOR OBJECT ACCESS
# =============================================================================

# =============================================================================
# General project object accessor
# =============================================================================
#' @keywords internal

.get_project_object <- function(project, slot, subtype, name = NULL) {

  # Project validation
  if (!inherits(project, "metabol_project")) {
    stop("'project' must be a metabol_project object.",
         call. = FALSE)
  }

  # Slot validation
  if (is.null(project[[slot]])) {
    stop(
      sprintf("Project slot '%s' not found.", slot),
      call. = FALSE
    )
  }

  # Subtype validation
  obj <- project[[slot]][[subtype]]

  if (is.null(obj)) {
    stop(
      sprintf("No '%s' object found in project slot '%s'.",
              subtype, slot),
      call. = FALSE
    )
  }

  # Field validation
  if (!is.null(name)) {

    if (!is.list(obj) || !name %in% names(obj)) {
      stop(
        sprintf("Field '%s' not found in '%s'.", name, subtype),
        call. = FALSE
      )
    }

    return(obj[[name]])
  }

  obj
}

# =============================================================================
# Metabolomics data
# =============================================================================
#' @keywords internal

.get_metabol_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data"
  )
}

# =============================================================================
# Feature matrix
# =============================================================================
#' @keywords internal

.get_feature_matrix <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "feature_matrix"
  )
}

# =============================================================================
# Metadata
# =============================================================================
#' @keywords internal

.get_metadata <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "metadata"
  )
}

# =============================================================================
# Sample column
# =============================================================================
#' @keywords internal

.get_sample_col <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "sample_col"
  )
}

# =============================================================================
# Group column
# =============================================================================
#' @keywords internal

.get_group_col <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "group_col"
  )
}

# =============================================================================
# Platform
# =============================================================================
#' @keywords internal

.get_platform_type <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "platform"
  )
}

# =============================================================================
# Measurement type
# =============================================================================
#' @keywords internal

.get_measurement_type <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "measurement_type"
  )
}

# =============================================================================
# Import information
# =============================================================================
#' @keywords internal

.get_import_info <- function(project) {

  .get_project_object(
    project = project,
    slot = "input",
    subtype = "metabol_data",
    name = "import_info"
  )
}

# =============================================================================
# Normalized metabolomics data
# =============================================================================
#' @keywords internal

.get_normalized_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "data",
    subtype = "normalized_data"
  )
}

# =============================================================================
# Comparison data
# =============================================================================
#' @keywords internal

.get_comparison_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "analyses",
    subtype = "comparison"
  )
}

# =============================================================================
# Dimred data
# =============================================================================
#' @keywords internal

.get_dimred_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "analyses",
    subtype = "dimred"
  )
}

# =============================================================================
# PLS-DA data
# =============================================================================
#' @keywords internal

.get_plsda_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "analyses",
    subtype = "plsda"
  )
}

# =============================================================================
# OPLS-DA data
# =============================================================================
#' @keywords internal

.get_oplsda_data <- function(project) {

  .get_project_object(
    project = project,
    slot = "analyses",
    subtype = "oplsda"
  )
}
