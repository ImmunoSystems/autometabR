#' Import metabolomics data into a project
#'
#' @description
#' Imports and standardizes preprocessed metabolomics data from nuclear
#' magnetic resonance (NMR) or mass spectrometry (MS) experiments.
#'
#' The function accepts a quantitative feature matrix in which rows represent
#' samples and columns represent metabolites or analytical features.
#' Input data can be provided as a data frame containing a sample identifier
#' column or as a numeric matrix with sample identifiers stored in row names.
#'
#' Sample metadata can optionally be provided and is matched to the feature
#' matrix using sample identifiers. Metadata rows are automatically reordered
#' to match the sample order in the feature matrix.
#'
#' Feature names can optionally be cleaned to ensure compatibility with
#' downstream functions. Original feature names are preserved in a mapping
#' table.
#'
#' The imported data are stored in the project's input slot as a
#' \code{metabol_data} object.
#'
#' @param project A \code{metabol_project} object created by
#' \code{metabol_project()}.
#'
#' @param feature_matrix A data frame or numeric matrix containing
#' quantitative metabolomics data. Rows must represent samples and columns
#' must represent metabolites or analytical features.
#'
#' For data frames, sample identifiers must be provided in the column
#' specified by \code{sample_col}. All remaining columns must contain
#' numeric measurements.
#'
#' For matrices, sample identifiers must be provided as row names.
#'
#' @param metadata Optional data frame containing sample-level information.
#' Must include the sample identifier column specified by \code{sample_col}.
#' Additional columns may contain experimental groups or other sample
#' characteristics. Metadata is matched by sample identifiers rather than
#' row position.
#'
#' @param sample_col Character. Name of the column containing sample
#' identifiers in both \code{feature_matrix} (when supplied as a data frame)
#' and \code{metadata}. Default is \code{"Sample"}.
#'
#' @param group_col Optional character specifying the metadata column
#' containing experimental group assignments. If \code{NULL} (default),
#' no grouping variable is explicitly defined during import.
#'
#' @param platform Optional character specifying the analytical platform.
#' Accepted values are \code{"NMR"} and \code{"MS"}. If \code{NULL}
#' (default), the platform is not specified.
#'
#' @param measurement_type Optional character describing the type of
#' quantitative measurement, such as \code{"concentration"},
#' \code{"relative_abundance"}, \code{"peak_intensity"}, or
#' \code{"peak_area"}. If \code{NULL} (default), the measurement type
#' is not specified.
#'
#' @param clean_feature_names Logical. If \code{TRUE}, replaces special
#' characters in feature names with underscores and makes duplicated
#' names unique. Original names are preserved in the imported object.
#' Default is \code{FALSE}.
#'
#' @return
#' An updated \code{metabol_project} object containing the imported
#' metabolomics data in \code{project$input$metabol_data}.
#'
#' The imported \code{metabol_data} object includes:
#' \itemize{
#' \item \code{feature_matrix}: Numeric matrix containing the quantitative
#' measurements, with samples in rows and features in columns.
#' \item \code{metadata}: Sample metadata, if provided.
#' \item \code{sample_col}: Name of the sample identifier column.
#' \item \code{group_col}: Name of the grouping variable, if specified.
#' \item \code{platform}: Analytical platform, if specified.
#' \item \code{measurement_type}: Type of quantitative measurement,
#' if specified.
#' \item \code{feature_names}: Mapping between original and imported
#' feature names.
#' \item \code{import_info}: Summary information about the import,
#' including the number of samples, features, missing values, and
#' negative measurements.
#' }
#'
#' @details
#' This function serves as the entry point of the metabolomics analysis
#' workflow.
#'
#' The function is designed to receive preprocessed quantitative data.
#' Initial analytical procedures such as peak detection, alignment,
#' identification, and annotation are expected to be performed externally.
#'
#' The import procedure does not perform normalization, transformation,
#' imputation, or statistical analysis. Original quantitative values are
#' preserved.
#'
#' Missing values (\code{NA}) and negative measurements are allowed.
#' Infinite and \code{NaN} values are not accepted.
#'
#' Metadata is optional, allowing exploratory analyses that do not require
#' experimental group information. Individual downstream functions determine
#' whether metadata or grouping variables are required for their analyses.
#'
#' If metadata contains samples not present in the feature matrix, these
#' samples are excluded with a warning. If samples present in the feature
#' matrix are missing from the metadata, the function returns an error.
#'
#' If the project already contains imported metabolomics data, the existing
#' input is replaced with the new data and a warning is issued.
#'
#' @examples
#' \dontrun{
#' # Initialize a project
#' my_project <- metabol_project()
#'
#' # Import data with metadata
#' my_project <- metabol_import(
#'   project = my_project,
#'   feature_matrix = abundance_matrix,
#'   metadata = metadata,
#'   group_col = "Group"
#' )
#'
#' # Import data without metadata
#' my_project <- metabol_import(
#'   project = my_project,
#'   feature_matrix = abundance_matrix
#' )
#'
#' # Import data specifying the analytical platform
#' my_project <- metabol_import(
#'   project = my_project,
#'   feature_matrix = abundance_matrix,
#'   metadata = metadata,
#'   group_col = "Group",
#'   platform = "MS",
#'   measurement_type = "relative_abundance"
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_project}}
#' \code{\link{metabol_normalize}}
#'
#' @export

metabol_import <- function(
    project,
    feature_matrix,
    metadata = NULL,
    sample_col = "Sample",
    group_col = NULL,
    platform = NULL,
    measurement_type = NULL,
    clean_feature_names = FALSE
) {

# =============================================================================
# 1. Argument validate
# =============================================================================

# Project
if (!inherits(project, "metabol_project")) {
  stop("'project' must be a metabol_project object.", call. = FALSE)
}

# Feature matrix
if (missing(feature_matrix)) {
  stop("'feature_matrix' must be provided.", call. = FALSE)
}

# Sample column
if (!is.character(sample_col) ||
    length(sample_col) != 1L ||
    is.na(sample_col) ||
    !nzchar(trimws(sample_col))) {
  stop("'sample_col' must be a single non-empty character string.",
       call. = FALSE)
}

# Group column
if (!is.null(group_col)) {
  if (!is.character(group_col) ||
      length(group_col) != 1L ||
      is.na(group_col) ||
      !nzchar(trimws(group_col))) {
    stop("'group_col' must be NULL or a single non-empty character string.",
         call. = FALSE)
  }
}

# Platform
  if (!is.null(platform)) {
    platform <- match.arg(
      platform,
      choices = c("NMR", "MS")
    )
  }

# Measurement type
if (!is.null(measurement_type)) {
  if (!is.character(measurement_type) ||
      length(measurement_type) != 1L ||
      is.na(measurement_type) ||
      !nzchar(trimws(measurement_type))) {
    stop("'measurement_type' must be NULL or a single non-empty character string.",
         call. = FALSE)
  }
}

# Clean feature names
if (!is.logical(clean_feature_names) ||
    length(clean_feature_names) != 1L ||
    is.na(clean_feature_names)) {
  stop("'clean_feature_names' must be TRUE or FALSE.",
       call. = FALSE)
}

# =============================================================================
# 2. Input validate and extract
# =============================================================================

if (is.data.frame(feature_matrix)) {

  if (is.null(colnames(feature_matrix)) ||
      anyNA(colnames(feature_matrix)) ||
      any(trimws(colnames(feature_matrix)) == "")) {
    stop("All columns in feature_matrix must have valid names.",
         call. = FALSE)
  }

  # Duplicated columns
  if (sum(colnames(feature_matrix) == sample_col) != 1L) {
    stop(
      sprintf(
        "Column '%s' must occur exactly once in feature_matrix.",
        sample_col
      ),
      call. = FALSE
    )
  }

  if (!sample_col %in% colnames(feature_matrix)) {
    stop(
      sprintf("Column '%s' not found in feature_matrix.", sample_col),
      call. = FALSE
    )
  }

  sample_ids <- as.character(feature_matrix[[sample_col]])

  feature_data <- feature_matrix[
    ,
    setdiff(colnames(feature_matrix), sample_col),
    drop = FALSE
  ]

  if (ncol(feature_data) == 0L) {
    stop("No metabolite features found in feature_matrix.",
         call. = FALSE)
  }

  non_numeric <- names(feature_data)[
    !vapply(feature_data, is.numeric, logical(1))
  ]

  if (length(non_numeric) > 0L) {
    stop(
      paste0(
        "All metabolite columns must be numeric. Non-numeric columns: ",
        paste(non_numeric, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  feature_matrix <- as.matrix(feature_data)

} else if (is.matrix(feature_matrix)) {

  if (!is.numeric(feature_matrix)) {
    stop("'feature_matrix' must be a numeric matrix.",
         call. = FALSE)
  }

  if (is.null(rownames(feature_matrix))) {
    stop(
      "A matrix input must have sample identifiers in its rownames.",
      call. = FALSE
    )
  }

  sample_ids <- rownames(feature_matrix)

} else {

  stop(
    "'feature_matrix' must be a data.frame or numeric matrix.",
    call. = FALSE
  )

}

# =============================================================================
# 3. Matrix and sample validate
# =============================================================================

if (nrow(feature_matrix) == 0L ||
    ncol(feature_matrix) == 0L) {
  stop("'feature_matrix' cannot have zero rows or columns.",
       call. = FALSE)
}

if (anyNA(sample_ids) ||
    any(trimws(sample_ids) == "")) {
  stop("Sample identifiers cannot be missing or empty.",
       call. = FALSE)
}

if (any(trimws(sample_ids) != sample_ids)) {
  stop("Sample identifiers cannot contain leading or trailing spaces.",
       call. = FALSE)
}

if (anyDuplicated(sample_ids)) {
  stop("Duplicated sample identifiers detected.",
       call. = FALSE)
}

# =============================================================================
# 4. Feature validate
# =============================================================================

feature_names <- colnames(feature_matrix)

if (is.null(feature_names) ||
    anyNA(feature_names) ||
    any(trimws(feature_names) == "")) {
  stop("All metabolite features must have valid column names.",
       call. = FALSE)
}

if (any(trimws(feature_names) != feature_names)) {
  stop("Feature names cannot contain leading or trailing spaces.",
       call. = FALSE)
}

if (anyDuplicated(feature_names) &&
    !clean_feature_names) {
  stop(
    paste0(
      "Duplicated feature names detected. ",
      "Set 'clean_feature_names = TRUE' to make them unique."
    ),
    call. = FALSE
  )
}

# =============================================================================
# 5. Feature name handling
# =============================================================================

original_feature_names <- feature_names

if (clean_feature_names) {

  cleaned_names <- gsub(
    "[^A-Za-z0-9_]",
    "_",
    feature_names
  )

  cleaned_names <- make.unique(
    cleaned_names,
    sep = "_"
  )

  colnames(feature_matrix) <- cleaned_names

}

feature_name_map <- data.frame(
  original = original_feature_names,
  imported = colnames(feature_matrix),
  stringsAsFactors = FALSE
)

# =============================================================================
# 6. Numeric value validate
# =============================================================================

if (any(is.nan(feature_matrix))) {
  stop("NaN values detected in feature_matrix.",
       call. = FALSE)
}

if (any(is.infinite(feature_matrix), na.rm = TRUE)) {
  stop("Infinite values detected in feature_matrix.",
       call. = FALSE)
}

# =============================================================================
# 7. Metadata validate
# =============================================================================

if (!is.null(group_col) && is.null(metadata)) {
  stop(
    "'metadata' must be provided when 'group_col' is specified.",
    call. = FALSE
  )
}

if (!is.null(metadata)) {

  if (!is.data.frame(metadata)) {

    if (is.atomic(metadata) && is.null(dim(metadata))) {
      stop(
        "'metadata' must be a data.frame. Check 'drop = FALSE' when subsetting.",
        call. = FALSE
      )
    }

    stop("'metadata' must be a data.frame.",
         call. = FALSE)
  }

  if (is.null(colnames(metadata)) ||
      anyNA(colnames(metadata)) ||
      any(trimws(colnames(metadata)) == "")) {
    stop("All metadata columns must have valid names.",
         call. = FALSE)
  }

  if (anyDuplicated(colnames(metadata))) {
    stop("Duplicated column names detected in metadata.",
         call. = FALSE)
  }

  if (!sample_col %in% colnames(metadata)) {
    stop(
      sprintf("Column '%s' not found in metadata.", sample_col),
      call. = FALSE
    )
  }

  metadata_ids <- as.character(metadata[[sample_col]])

  if (anyNA(metadata_ids) ||
      any(trimws(metadata_ids) == "")) {
    stop("Metadata sample identifiers cannot be missing or empty.",
         call. = FALSE)
  }

  if (any(trimws(metadata_ids) != metadata_ids)) {
    stop("Metadata sample identifiers cannot contain leading or trailing spaces.",
         call. = FALSE)
  }

  if (anyDuplicated(metadata_ids)) {
    stop("Duplicated sample identifiers detected in metadata.",
         call. = FALSE)
  }

  if (!is.null(group_col)) {

    if (!group_col %in% colnames(metadata)) {
      stop(
        sprintf("Column '%s' not found in metadata.", group_col),
        call. = FALSE
      )
    }

    group_values <- metadata[[group_col]]

    missing_groups <- is.na(group_values)

    if (is.character(group_values) || is.factor(group_values)) {
      missing_groups <- missing_groups |
        trimws(as.character(group_values)) == ""
    }

    if (any(missing_groups)) {
      warning(
        sum(missing_groups),
        " sample(s) have missing group assignments.",
        call. = FALSE
      )
    }

  }

  missing_samples <- setdiff(
    sample_ids,
    metadata_ids
  )

  extra_samples <- setdiff(
    metadata_ids,
    sample_ids
  )

  if (length(missing_samples) > 0L) {
    stop(
      paste0(
        "Metadata is missing samples present in feature_matrix: ",
        paste(missing_samples, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  if (length(extra_samples) > 0L) {
    warning(
      length(extra_samples),
      " metadata sample(s) were not found in feature_matrix and will be excluded.",
      call. = FALSE
    )
  }

  metadata <- metadata[
    match(sample_ids, metadata_ids),
    ,
    drop = FALSE
  ]

  rownames(metadata) <- sample_ids

}

# =============================================================================
# 8. Output object
# =============================================================================

rownames(feature_matrix) <- sample_ids

obj <- list(
  timestamp = Sys.time(),
  feature_matrix = feature_matrix,
  metadata = metadata,
  sample_col = sample_col,
  group_col = group_col,
  platform = platform,
  measurement_type = measurement_type,
  feature_names = feature_name_map,

  # Import info
  import_info = list(
    imported = Sys.time(),
    n_samples = nrow(feature_matrix),
    n_features = ncol(feature_matrix),
    n_missing = sum(is.na(feature_matrix)),
    n_negative = sum(feature_matrix < 0, na.rm = TRUE),
    clean_feature_names = clean_feature_names
  )
)

class(obj) <- "metabol_data"

# =============================================================================
# 9. Attach to project
# =============================================================================

if (!is.null(project$input$obj)) {
  warning(
    "Existing metabolomics input will be replaced.",
    call. = FALSE
  )
}

project <- .attach_to_project(
  proj = project,
  obj = obj,
  slot = "input",
  subtype = "metabol_data"
  )

# =============================================================================
# 10. Print summary
# =============================================================================

.print_header("Metabol Import")

.print_block("Import Overview", function() {

  cat("Samples:               ", nrow(feature_matrix), "\n", sep = "")
  cat("Features:              ", ncol(feature_matrix), "\n", sep = "")

  cat("Metadata:              ",
      if (is.null(metadata)) "not provided" else "available",
      "\n", sep = "")

  cat("Grouping variable:     ",
      if (is.null(group_col)) "not defined" else group_col,
      "\n", sep = "")

  cat("Measurement type:      ",
      if (is.null(measurement_type)) {
        "not specified"
      } else {
        measurement_type
      },
      "\n", sep = "")

  cat("Platform:              ",
      if (is.null(platform)) {
        "not specified"
      } else {
        platform
      },
      "\n", sep = "")

  cat("Clean feature names:   ",
      clean_feature_names, "\n", sep = "")

})

.print_block("Data Integrity", function() {

  cat("Missing values:        ", sum(is.na(feature_matrix)), "\n", sep = "")
  cat("Negative values:       ",
      sum(feature_matrix < 0, na.rm = TRUE),
      "\n", sep = "")

})

message("Metabolomics data successfully imported.")

# =============================================================================
# 11. Return project
# =============================================================================

invisible(project)

}

