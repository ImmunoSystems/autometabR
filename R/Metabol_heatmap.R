#' Metabolomics Heatmap
#'
#' Generates a heatmap of normalized metabolomics data using the
#' \pkg{pheatmap} package.
#'
#' Features can be selected manually, ranked by variance across samples,
#' or selected according to their absolute log2 fold changes from a
#' differential abundance analysis. Differential feature selection
#' requires an explicitly defined contrast when more than two
#' experimental groups are present. The resulting heatmap can include
#' sample group annotations and optional feature regulation annotations
#' based on differential abundance results.
#'
#' The heatmap uses the most recently normalized feature matrix available
#' in the project. Z-score transformation can optionally be applied to
#' standardize each feature across samples before visualization.
#'
#' @param project A \code{metabol_project} object containing normalized
#'  metabolomics data.
#'
#' @param contrast Optional character string specifying the contrast used
#'  for differential feature selection or regulation annotation.
#'  If \code{NULL}, the contrast is selected automatically only when
#'  a single contrast is available and no more than two experimental
#'  groups are present. When more than two groups are present, an
#'  explicit contrast must be provided whenever differential feature
#'  selection or regulation annotation is requested.
#'
#' @param features Optional character vector specifying feature identifiers
#'  to include in the heatmap. When provided, manual selection takes
#'  precedence over \code{top_n}. Must contain unique feature identifiers
#'  present in the normalized feature matrix. Cannot be used together
#'  with \code{use_variance = TRUE}.
#'
#' @param use_variance Logical. If \code{TRUE}, selects features according
#'  to their variance across samples, independently of differential
#'  abundance results. If \code{FALSE}, features are selected according
#'  to their absolute log2 fold changes from the specified contrast,
#'  unless manual selection is provided through \code{features}.
#'  Defaults to \code{FALSE}.
#'
#' @param top_n Integer specifying the maximum number of features to
#'  include when features are selected automatically. Depending on
#'  \code{use_variance}, selection is based on variance across samples
#'  or absolute log2 fold changes. Ignored when \code{features} is
#'  provided. Defaults to \code{100}.
#'
#' @param group_col Optional character string specifying the metadata
#'  column containing experimental group assignments. If \code{NULL},
#'  the grouping variable defined during project preparation is used.
#'
#' @param zscore Logical. If \code{TRUE}, applies feature-wise Z-score
#'  transformation across samples before generating the heatmap. If
#'  \code{FALSE}, preserves the scale of the currently normalized
#'  feature matrix. Features with zero or invalid variance are excluded
#'  when Z-score transformation is requested. Defaults to \code{TRUE}.
#'
#' @param cluster_rows Logical. If \code{TRUE}, performs hierarchical
#'  clustering of features. Defaults to \code{TRUE}.
#'
#' @param cluster_cols Logical. If \code{TRUE}, performs hierarchical
#'  clustering of samples. Defaults to \code{TRUE}.
#'
#' @param group_colors Optional character vector specifying colors for
#'  experimental groups. Can be an unnamed vector, in which case colors
#'  are assigned according to the order of the group levels, or a named
#'  vector associating each color with its corresponding group.
#'  If \code{NULL}, colors are generated automatically.
#'
#' @param show_rownames Logical. If \code{TRUE}, displays feature
#'  identifiers alongside heatmap rows. Defaults to \code{FALSE}.
#'
#' @param show_colnames Logical. If \code{TRUE}, displays sample
#'  identifiers alongside heatmap columns. Defaults to \code{FALSE}.
#'
#' @param show_regulation Logical. If \code{TRUE}, adds a row annotation
#'  indicating the direction of differential abundance for each
#'  selected feature, based on the log2 fold changes from the specified
#'  contrast. This annotation can be used independently of the feature
#'  selection strategy, provided that valid differential abundance
#'  results are available. Positive values are classified as
#'  \code{"Increased"}, negative values as \code{"Decreased"}, and zero
#'  values as \code{"No change"}. Features without corresponding
#'  comparison results are classified as \code{"Not available"}.
#'  This annotation describes the direction of the estimated difference
#'  and does not indicate statistical significance. Defaults to
#'  \code{FALSE}.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated heatmap.
#'  The plot is stored in the resulting heatmap object regardless of
#'  this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the
#'  heatmap generation process to the console. Defaults to
#'  \code{TRUE}.
#'
#' @details
#' Feature selection can be performed using three strategies:
#'
#' \itemize{
#'  \item Manual selection: features are specified directly through
#'  the \code{features} argument.
#'  \item Variance-based selection: features are ranked according to
#'  their variance across samples when \code{use_variance = TRUE}.
#'  \item Differential comparison-based selection: features are ranked
#'  according to the absolute magnitude of their log2 fold changes
#'  from a selected contrast.
#' }
#'
#' Manual and variance-based feature selection do not require a
#' \code{metabol_compare} object. Differential comparison-based
#' selection and regulation annotation require valid comparison
#' results generated using \code{metabol_normalize(method = "log2")}
#' followed by \code{metabol_compare()}.
#'
#' When differential feature selection or regulation annotation is
#' requested, the contrast used for these operations must be resolved.
#' If only one contrast is available and no more than two experimental
#' groups are present, it can be selected automatically. When more than
#' two groups are present, the desired contrast must be specified
#' explicitly through \code{contrast}. This ensures that differential
#' feature selection and regulation annotations refer to a clearly
#' defined pairwise comparison.
#'
#' Feature selection and regulation annotation are independent
#' operations. For example, features can be selected according to
#' variance or manually specified, while their regulation annotations
#' are obtained from a selected differential abundance contrast.
#'
#' The comparison results are used independently of the currently
#' normalized feature matrix. Consequently, the heatmap can visualize
#' data normalized using a different method from the one used for
#' differential abundance analysis.
#'
#' When \code{zscore = TRUE}, each feature is centered and scaled
#' independently across samples. This transformation emphasizes
#' relative differences between samples for each feature. When
#' \code{zscore = FALSE}, the values from the current normalized
#' feature matrix are preserved.
#'
#' Features with zero or invalid variance are excluded when Z-score
#' transformation is applied, since their standardized values cannot
#' be calculated. These exclusions are reported in the resulting
#' heatmap object.
#'
#' The input feature matrix must contain complete numerical data.
#' Missing and non-finite values are not imputed or replaced by this
#' function and must be addressed during preprocessing, when appropriate.
#'
#' The heatmap uses a diverging color palette to represent relative
#' feature abundance. When Z-score transformation or centered
#' normalization methods are used, the color scale is centered at zero,
#' with negative and positive values represented by contrasting colors.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' Returns an object of class
#' \code{metabol_heatmap}, containing:
#' \describe{
#'  \item{summary}{General heatmap overview, including the number of
#'  samples, experimental groups, selected features, available
#'  contrasts, selection method and visualization scale.}
#'  \item{features_used}{Identifiers of the features included in
#'  the heatmap.}
#'  \item{heatmap_matrix}{Processed feature matrix used for
#'  visualization, with features in rows and samples in columns.}
#'  \item{annotation_col}{Sample annotations containing experimental
#'  group assignments.}
#'  \item{annotation_row}{Optional feature annotations containing
#'  differential abundance direction.}
#'  \item{comparison}{Label of the differential abundance contrast
#'  used for feature selection or regulation annotation, when applicable.}
#'  \item{processing_info}{Information about the heatmap parameters
#'  and processing configuration.}
#'  \item{excluded_features}{Identifiers of features excluded because
#'  of zero or invalid variance during Z-score transformation.}
#'  \item{plots}{Generated heatmap object.}
#' }
#'
#' @examples
#' \dontrun{
#' # Basic function call
#' my_project <- metabol_heatmap(
#'  project = my_project
#' )
#'
#' # Select features according to variance across samples
#' my_project <- metabol_heatmap(
#'  project = my_project,
#'  use_variance = TRUE,
#'  top_n = 50
#' )
#'
#' # Generate a heatmap using manually selected features
#' my_project <- metabol_heatmap(
#'  project = my_project,
#'  features = c("Metabolite_1", "Metabolite_2", "Metabolite_3")
#' )
#'
#' # Add differential abundance direction annotations
#' my_project <- metabol_heatmap(
#'  project = my_project,
#'  contrast = "Treatment_vs_Control",
#'  show_regulation = TRUE
#' )
#'
#' # Customize clustering and group colors
#' my_project <- metabol_heatmap(
#'  project = my_project,
#'  group_colors = c(
#'    "Control" = "#3B4CC0",
#'    "Treatment" = "#D7191C"
#'  ),
#'  cluster_rows = TRUE,
#'  cluster_cols = FALSE
#' )
#'
#' # Generate and store the heatmap without displaying it
#' my_project <- metabol_heatmap(
#'  project = my_project,
#'  plot = FALSE,
#'  verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_qc}}
#'
#' @export

metabol_heatmap <- function(
    project,
    contrast = NULL,
    features = NULL,
    use_variance = FALSE,
    top_n = 100,
    group_col = NULL,
    zscore = TRUE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    group_colors = NULL,
    show_rownames = FALSE,
    show_colnames = FALSE,
    show_regulation = FALSE,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("pheatmap")

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

# =============================================================================
# 2. Validate input and arguments
# =============================================================================

# Project
if (!inherits(proj, "metabol_project")) {
  stop(
    "'project' must be a metabol_project object.",
    call. = FALSE
  )
}

# Logical arguments
logical_args <- list(
  use_variance = use_variance,
  zscore = zscore,
  cluster_rows = cluster_rows,
  cluster_cols = cluster_cols,
  show_rownames = show_rownames,
  show_colnames = show_colnames,
  show_regulation = show_regulation,
  plot,
  verbose = verbose
)

invalid_logical <- names(logical_args)[
  !vapply(
    logical_args,
    function(x) {
      is.logical(x) && length(x) == 1L && !is.na(x)
    },
    logical(1)
  )
]

if (length(invalid_logical) > 0L) {
  stop(
    paste0(
      "The following arguments must be TRUE or FALSE: ",
      paste(invalid_logical, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

# Top N
if (!is.numeric(top_n) ||
    length(top_n) != 1L ||
    is.na(top_n) ||
    !is.finite(top_n) ||
    top_n < 2 ||
    top_n != floor(top_n)) {

  stop(
    "'top_n' must be a single integer greater than or equal to 2.",
    call. = FALSE
  )
}

top_n <- as.integer(top_n)

# Optional group column
if (!is.null(group_col) &&
    (!is.character(group_col) ||
     length(group_col) != 1L ||
     is.na(group_col) ||
     trimws(group_col) == "")) {

  stop(
    "'group_col' must be a single non-empty column name or NULL.",
    call. = FALSE
  )
}

# Features
if (!is.null(features) &&
    (!is.character(features) ||
     length(features) == 0L ||
     anyNA(features) ||
     any(trimws(features) == "") ||
     anyDuplicated(features))) {

  stop(
    paste0(
      "'features' must be a character vector containing ",
      "unique, non-empty feature identifiers."
    ),
    call. = FALSE
  )
}

# Contrast
if (!is.null(contrast) &&
    (!is.character(contrast) ||
     length(contrast) != 1L ||
     is.na(contrast) ||
     trimws(contrast) == "")) {

  stop(
    "'contrast' must be a single contrast name or NULL.",
    call. = FALSE
  )
}

# Group colors
if (!is.null(group_colors)) {

  if (!is.character(group_colors) ||
      length(group_colors) == 0L ||
      anyNA(group_colors) ||
      any(trimws(group_colors) == "")) {

    stop(
      "'group_colors' must be a non-empty character vector of colors.",
      call. = FALSE
    )
  }

  if (is.null(names(group_colors)) &&
      anyDuplicated(group_colors)) {

    warning(
      "Duplicated colors detected in 'group_colors'.",
      call. = FALSE
    )
  }

  valid_colors <- tryCatch(
    {
      grDevices::col2rgb(group_colors)
      TRUE
    },
    error = function(e) FALSE
  )

  if (!valid_colors) {
    stop(
      "'group_colors' contains invalid color specifications.",
      call. = FALSE
    )
  }
}

# Incompatible selection strategies
if (!is.null(features) && use_variance) {
  stop(
    "'features' and 'use_variance = TRUE' cannot be used together.",
    call. = FALSE
  )
}

# =============================================================================
# 3. Access project data
# =============================================================================

# Retrieve normalized object
normalized_data <- .get_normalized_data(proj)

# Validate normalized object
if (!inherits(normalized_data, "normalized_data")) {
  stop(
    paste0(
      "Invalid normalized data object. ",
      "Expected an object of class 'normalized_data'."
    ),
    call. = FALSE
  )
}

# Retrieve normalized feature matrix
norm_matrix <- normalized_data$feature_matrix

# Retrieve metadata
metadata <- normalized_data$metadata

# Retrieve metadata configuration
sample_col <- normalized_data$sample_col

if (is.null(group_col)) {
  group_col <- normalized_data$group_col
}

# Validate group column
if (is.null(group_col) ||
    !is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    trimws(group_col) == "") {

  stop(
    "A valid 'group_col' must be defined.",
    call. = FALSE
  )
}

# Retrieve normalization information
normalization_method <- normalized_data$normalization_info$method

# Validate normalization method
if (is.null(normalization_method) ||
    !is.character(normalization_method) ||
    length(normalization_method) != 1L ||
    is.na(normalization_method) ||
    trimws(normalization_method) == "") {

  stop(
    paste0(
      "Could not identify the normalization method. ",
      "Please check 'normalization_info$method'."
    ),
    call. = FALSE
  )
}

# =============================================================================
# 4. Resolve comparison
# =============================================================================

# ===============================================
# 4.1. Determine feature selection strategy
# ===============================================

if (!is.null(features)) {

  selection_method <- "manual"

} else if (use_variance) {

  selection_method <- "variance"

} else {

  selection_method <- "differential"

}

# ===============================================
# 4.2. Determine whether comparison is required
# ===============================================

needs_comparison <- (
  selection_method == "differential" ||
    show_regulation
)

# Initialize comparison objects
comp_obj <- NULL
comp_results <- NULL
comparison_label <- NULL
selected_contrast <- NULL

# ===============================================
# 4.3. Retrieve comparison
# ===============================================

if (needs_comparison) {

  comp_obj <- .get_comparison_data(proj)

  if (!inherits(comp_obj, "metabol_compare")) {
    stop(
      "Current comparison is not a valid metabol_compare object.",
      call. = FALSE
    )
  }

  # Validate comparison normalization method
  comparison_method <- comp_obj$summary$overview$normalization_method

  if (!identical(comparison_method, "log2")) {
    stop(
      paste0(
        "The selected comparison was not generated using log2-normalized ",
        "data. Please run metabol_normalize(method = 'log2') and ",
        "metabol_compare() before generating the heatmap."
      ),
      call. = FALSE
    )
  }

  # Retrieve comparison results
  comp_results <- comp_obj$results

  if (!is.data.frame(comp_results) ||
      !all(c("Feature", "contrast", "log2FC") %in%
           colnames(comp_results))) {

    stop(
      paste0(
        "Invalid comparison results. Expected a data.frame ",
        "containing Feature, contrast and log2FC columns."
      ),
      call. = FALSE
    )
  }

  available_contrasts <- unique(
    comp_results$contrast
  )

  # Validate available contrasts
  if (length(available_contrasts) == 0L ||
      anyNA(available_contrasts) ||
      any(trimws(available_contrasts) == "")) {

    stop(
      "No valid contrasts were found in comparison results.",
      call. = FALSE
    )
  }

  # ===============================================
  # 4.4. Determine number of experimental groups
  # ===============================================

  if (is.null(metadata) ||
      !is.data.frame(metadata) ||
      !group_col %in% colnames(metadata)) {

    stop(
      paste0(
        "Could not determine the number of experimental groups. ",
        "Please check the metadata and 'group_col'."
      ),
      call. = FALSE
    )
  }

  current_groups <- as.character(
    metadata[[group_col]]
  )

  if (anyNA(current_groups) ||
      any(trimws(current_groups) == "")) {

    stop(
      "The grouping variable contains missing or empty values.",
      call. = FALSE
    )
  }

  n_groups <- length(unique(current_groups))

  # ===============================================
  # 4.5. Resolve contrast
  # ===============================================

  if (is.null(contrast)) {

    # Multiple groups require explicit contrast
    if (n_groups > 2L) {

      stop(
        paste0(
          "Multiple experimental groups detected (",
          n_groups,
          "). Please specify 'contrast' explicitly ",
          "to define the comparison used for feature selection ",
          "or regulation annotation."
        ),
        call. = FALSE
      )

    }

    # Multiple contrasts also require explicit selection
    if (length(available_contrasts) > 1L) {

      stop(
        paste0(
          "Multiple contrasts are available. Please specify ",
          "'contrast' explicitly. Available contrasts: ",
          paste(available_contrasts, collapse = ", "),
          "."
        ),
        call. = FALSE
      )

    }

    selected_contrast <- available_contrasts[1]

  } else {

    if (!contrast %in% available_contrasts) {

      stop(
        paste0(
          "Contrast '",
          contrast,
          "' was not found. Available contrasts: ",
          paste(available_contrasts, collapse = ", "),
          "."
        ),
        call. = FALSE
      )

    }

    selected_contrast <- contrast

  }

  # ===============================================
  # 4.6. Extract selected contrast
  # ===============================================

  comp_results <- comp_results[
    comp_results$contrast == selected_contrast,
    ,
    drop = FALSE
  ]

  # Validate selected contrast results
  if (nrow(comp_results) == 0L) {
    stop(
      "No comparison results were found for the selected contrast.",
      call. = FALSE
    )
  }

  # Preserve feature identifiers as rownames
  rownames(comp_results) <- comp_results$Feature

  # Prepare comparison label
  comparison_label <- gsub(
    "_vs_",
    " vs ",
    selected_contrast,
    fixed = TRUE
  )

}

# =============================================================================
# 5. Feature selection
# =============================================================================

# ===============================================
# 5.1. Validate normalized feature matrix
# ===============================================

if (!is.matrix(norm_matrix) || !is.numeric(norm_matrix)) {
  stop(
    "'feature_matrix' must be a numeric matrix.",
    call. = FALSE
  )
}

if (nrow(norm_matrix) < 2L || ncol(norm_matrix) < 2L) {
  stop(
    "The normalized feature matrix must contain at least two samples and two features.",
    call. = FALSE
  )
}

if (is.null(rownames(norm_matrix)) ||
    anyNA(rownames(norm_matrix)) ||
    any(trimws(rownames(norm_matrix)) == "") ||
    anyDuplicated(rownames(norm_matrix))) {

  stop(
    "The normalized feature matrix must have valid, unique sample identifiers as rownames.",
    call. = FALSE
  )
}

if (is.null(colnames(norm_matrix)) ||
    anyNA(colnames(norm_matrix)) ||
    any(trimws(colnames(norm_matrix)) == "") ||
    anyDuplicated(colnames(norm_matrix))) {

  stop(
    "The normalized feature matrix must have valid, unique feature identifiers as colnames.",
    call. = FALSE
  )
}

# Invalid numerical values
if (any(is.nan(norm_matrix)) || any(is.infinite(norm_matrix))) {
  stop(
    "The normalized feature matrix contains NaN or infinite values.",
    call. = FALSE
  )
}

# Missing values
if (anyNA(norm_matrix)) {
  stop(
    paste0(
      "The normalized feature matrix contains missing values. ",
      "Please resolve them before generating the heatmap."
    ),
    call. = FALSE
  )
}

# Preserve identifiers
sample_ids <- rownames(norm_matrix)
feature_ids <- colnames(norm_matrix)

# ===============================================
# 5.2. Select features
# ===============================================

selected_features <- NULL

# Manual selection
if (!is.null(features)) {

  unknown_features <- setdiff(features, feature_ids)

  if (length(unknown_features) > 0L) {
    stop(
      paste0(
        "The following features were not found in the normalized matrix: ",
        paste(unknown_features, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  selected_features <- features
  selection_method <- "manual"

}

# Variance-based selection
else if (use_variance) {

  feature_variance <- apply(
    norm_matrix,
    2,
    stats::var
  )

  valid_variance <- is.finite(feature_variance) &
    feature_variance > 0

  if (!any(valid_variance)) {
    stop(
      "No features with positive variance were found.",
      call. = FALSE
    )
  }

  ranked_features <- names(
    sort(
      feature_variance[valid_variance],
      decreasing = TRUE
    )
  )

  selected_features <- utils::head(
    ranked_features,
    top_n
  )

  selection_method <- "variance"

}

# Differential comparison-based selection
else {

  # Validate comparison results
  if (is.null(comp_results)) {
    stop(
      paste0(
        "Differential feature selection requires a valid ",
        "metabol_compare object."
      ),
      call. = FALSE
    )
  }

  # Extract absolute log2FC
  comp_results$abs_log2FC <- abs(comp_results$log2FC)

  # Validate differential results
  if (anyDuplicated(comp_results$Feature)) {
    stop(
      "Duplicate feature identifiers detected in comparison results.",
      call. = FALSE
    )
  }

  if (anyNA(comp_results$log2FC) ||
      any(!is.finite(comp_results$log2FC))) {

    warning(
      "Features with invalid log2FC values were excluded from ranking.",
      call. = FALSE
    )
  }

  # Keep features available in the normalized matrix
  ranked_results <- comp_results[
    comp_results$Feature %in% feature_ids &
      is.finite(comp_results$abs_log2FC),
    ,
    drop = FALSE
  ]

  if (nrow(ranked_results) == 0L) {
    stop(
      "No valid comparison features were found in the normalized matrix.",
      call. = FALSE
    )
  }

  # Rank by absolute log2FC
  ranked_results <- ranked_results[
    order(
      ranked_results$abs_log2FC,
      decreasing = TRUE
    ),
    ,
    drop = FALSE
  ]

  selected_features <- utils::head(
    ranked_results$Feature,
    top_n
  )

  selection_method <- "comparison"

}

# Validate selected features
if (length(selected_features) < 2L) {
  stop(
    paste0(
      "At least two features are required to generate a heatmap. ",
      "Selected features: ",
      length(selected_features),
      "."
    ),
    call. = FALSE
  )
}

# Preserve original feature identifiers
selected_feature_ids <- selected_features

# ===============================================
# 5.3. Prepare selected matrix
# ===============================================

heatmap_data <- norm_matrix[
  ,
  selected_feature_ids,
  drop = FALSE
]

# =============================================================================
# 6. Prepare heatmap matrix
# =============================================================================

# ===============================================
# 6.1. Validate metadata
# ===============================================

if (is.null(metadata) || !is.data.frame(metadata)) {
  stop(
    "A valid metadata data.frame is required.",
    call. = FALSE
  )
}

if (is.null(sample_col) ||
    !is.character(sample_col) ||
    length(sample_col) != 1L ||
    is.na(sample_col) ||
    !sample_col %in% colnames(metadata)) {

  stop(
    "A valid 'sample_col' must be defined in metadata.",
    call. = FALSE
  )
}

metadata_ids <- as.character(metadata[[sample_col]])

if (anyNA(metadata_ids) ||
    any(trimws(metadata_ids) == "") ||
    anyDuplicated(metadata_ids)) {

  stop(
    "Metadata sample identifiers must be non-missing, non-empty and unique.",
    call. = FALSE
  )
}

if (!setequal(sample_ids, metadata_ids)) {
  stop(
    paste0(
      "Sample identifiers in the normalized matrix and metadata ",
      "do not match."
    ),
    call. = FALSE
  )
}

# Align metadata
metadata <- metadata[
  match(sample_ids, metadata_ids),
  ,
  drop = FALSE
]

rownames(metadata) <- sample_ids

# ===============================================
# 6.2. Validate grouping variable
# ===============================================

if (!group_col %in% colnames(metadata)) {
  stop(
    paste0(
      "Column '",
      group_col,
      "' was not found in metadata."
    ),
    call. = FALSE
  )
}

group_vector <- as.character(metadata[[group_col]])

if (anyNA(group_vector) ||
    any(trimws(group_vector) == "")) {

  stop(
    "The grouping variable contains missing or empty values.",
    call. = FALSE
  )
}

group_levels <- if (is.factor(metadata[[group_col]])) {
  levels(droplevels(metadata[[group_col]]))
} else {
  unique(group_vector)
}

# ===============================================
# 6.3. Remove features without variance
# ===============================================

feature_sd <- apply(
  heatmap_data,
  2,
  stats::sd
)

invalid_features <- !is.finite(feature_sd) |
  feature_sd <= 0

excluded_features <- colnames(heatmap_data)[invalid_features]

if (any(invalid_features)) {

  if (zscore) {

    warning(
      paste0(
        length(excluded_features),
        " feature(s) with zero or invalid variance were excluded ",
        "because Z-score transformation cannot be applied."
      ),
      call. = FALSE
    )

    heatmap_data <- heatmap_data[
      ,
      !invalid_features,
      drop = FALSE
    ]

    selected_feature_ids <- colnames(heatmap_data)

  } else {

    # Constant features can be retained without Z-score
    excluded_features <- character(0)

  }
}

if (ncol(heatmap_data) < 2L) {
  stop(
    "Fewer than two valid features remain for heatmap generation.",
    call. = FALSE
  )
}

# ===============================================
# 6.4. Apply Z-score transformation
# ===============================================

if (zscore) {

  heatmap_matrix <- scale(
    heatmap_data,
    center = TRUE,
    scale = TRUE
  )

  visualization_scale <- "zscore"

} else {

  heatmap_matrix <- as.matrix(heatmap_data)

  visualization_scale <- normalization_method

}

# Transpose matrix
heatmap_matrix <- t(heatmap_matrix)

# Preserve feature identifiers
rownames(heatmap_matrix) <- selected_feature_ids

# Preserve sample identifiers
colnames(heatmap_matrix) <- sample_ids

# =============================================================================
# 7. Prepare annotations and colors
# =============================================================================

# ===============================================
# 7.1. Column annotations
# ===============================================

group_factor <- factor(
  group_vector,
  levels = group_levels
)

names(group_factor) <- sample_ids

annotation_col <- data.frame(
  Group = group_factor,
  row.names = sample_ids
)

# ===============================================
# 7.2. Generate group colors
# ===============================================

unique_groups <- levels(group_factor)
n_groups <- length(unique_groups)

annotation_colors <- list()

if (!is.null(group_colors)) {

  if (!is.null(names(group_colors))) {

    missing_colors <- setdiff(
      unique_groups,
      names(group_colors)
    )

    if (length(missing_colors) > 0L) {
      stop(
        paste0(
          "Missing colors for the following groups: ",
          paste(missing_colors, collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }

    annotation_colors[["Group"]] <- group_colors[
      unique_groups
    ]

  } else {

    if (length(group_colors) < n_groups) {
      stop(
        "Insufficient colors provided in 'group_colors' for all groups.",
        call. = FALSE
      )
    }

    group_cols <- group_colors[seq_len(n_groups)]

    names(group_cols) <- unique_groups

    annotation_colors[["Group"]] <- group_cols
  }

} else {

  default_cols <- if (requireNamespace("scales", quietly = TRUE)) {

    scales::hue_pal()(n_groups)

  } else {

    grDevices::hcl(
      h = seq(15, 375, length.out = n_groups + 1L)[
        seq_len(n_groups)
      ],
      l = 65,
      c = 100
    )

  }

  names(default_cols) <- unique_groups

  annotation_colors[["Group"]] <- default_cols
}

# ===============================================
# 7.3. Feature regulation annotation
# ===============================================

annotation_row <- NULL

if (show_regulation) {

  # Validate comparison
  if (is.null(comp_results) ||
      is.null(selected_contrast)) {

    stop(
      paste0(
        "Feature regulation annotation requires a valid ",
        "comparison and an explicitly resolved contrast."
      ),
      call. = FALSE
    )
  }

  # Retrieve log2FC for selected features
  fc_values <- comp_results$log2FC[
    match(
      selected_feature_ids,
      comp_results$Feature
    )
  ]

  # Initialize regulation categories
  regulation <- rep(
    "Not available",
    length(selected_feature_ids)
  )

  # Identify valid fold changes
  valid_fc <- is.finite(fc_values)

  # Classify regulation
  regulation[valid_fc & fc_values > 0] <- "Increased"

  regulation[valid_fc & fc_values < 0] <- "Decreased"

  regulation[valid_fc & fc_values == 0] <- "No change"

  # Build row annotation
  annotation_row <- data.frame(
    Regulation = factor(
      regulation,
      levels = c(
        "Increased",
        "Decreased",
        "No change",
        "Not available"
      )
    ),
    row.names = selected_feature_ids
  )

  # Define annotation colors
  annotation_colors[["Regulation"]] <- c(
    "Increased" = "#D7191C",
    "Decreased" = "#3B4CC0",
    "No change" = "grey70",
    "Not available" = "grey90"
  )

}

# =============================================================================
# 8. Generate heatmap
# =============================================================================

# ===============================================
# 8.1. Define palette
# ===============================================

palette <- grDevices::colorRampPalette(
  c("#3B4CC0", "white", "#d7191c")
)(100)

# Centralize in zero
max_abs <- max(abs(heatmap_matrix))

if (zscore || normalization_method %in% c("pareto", "autoscale")) {

  max_abs <- max(abs(heatmap_matrix))

  breaks <- seq(
    -max_abs,
    max_abs,
    length.out = 101
  )

} else {

  breaks <- NULL

}

# ===============================================
# 8.2. Build heatmap
# ===============================================

p <- pheatmap::pheatmap(
  heatmap_matrix,
  cluster_rows = cluster_rows,
  cluster_cols = cluster_cols,
  show_rownames = show_rownames,
  show_colnames = show_colnames,
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  annotation_colors = annotation_colors,
  annotation_names_col = FALSE,
  annotation_names_row = FALSE,
  color = palette,
  border_color = NA,
  angle_col = 45,
  breaks = breaks,
  main = paste(
    "Metabolomics heatmap:",
    length(selected_feature_ids),
    "features"
  ),
  fontsize = 10
)

# ===============================================
# 8.3. Print heatmap
# ===============================================

if (plot) {
  print(p)
}

# =============================================================================
# 9. Build metabol_heatmap object
# =============================================================================

# ===============================================
# 9.1. General summary
# ===============================================

heatmap_overview <- list(
  n_samples = ncol(heatmap_matrix),
  n_groups = length(group_levels),
  n_features_input = length(feature_ids),
  n_features_selected = length(selected_feature_ids),
  n_features_excluded = length(excluded_features),
  n_contrasts_available = if (is.null(comp_obj)) {
    0L
  } else {
    length(unique(comp_obj$results$contrast))
  },
  selection_method = selection_method,
  normalization_method = normalization_method,
  visualization_scale = visualization_scale,
  comparison = selected_contrast
)

# ===============================================
# 9.2. Processing information
# ===============================================

processing_info <- list(
  group_col = group_col,
  contrast = selected_contrast,
  selection_method = selection_method,
  top_n = if (is.null(features)) top_n else NULL,
  zscore = zscore,
  normalization_method = normalization_method,
  visualization_scale = visualization_scale,
  cluster_rows = cluster_rows,
  cluster_cols = cluster_cols,
  show_rownames = show_rownames,
  show_colnames = show_colnames,
  show_regulation = show_regulation
)

# ===============================================
# 9.3. Build final object
# ===============================================

obj <- list(
  timestamp = Sys.time(),
  summary = list(
    overview = heatmap_overview
  ),
  features_used = selected_feature_ids,
  heatmap_matrix = heatmap_matrix,
  annotation_col = annotation_col,
  annotation_row = annotation_row,
  comparison = comparison_label,
  processing_info = processing_info,
  excluded_features = excluded_features,
  plots = p
  )

class(obj) <- "metabol_heatmap"

# =============================================================================
# 10. Attach to project
# =============================================================================

  proj <- .attach_to_project(
    proj,
    obj,
    slot = "analyses",
    subtype = "heatmap"
  )

# =============================================================================
# 11. Console return
# =============================================================================

if (verbose) {

  .print_header("Metabolomics heatmap")

  .print_block("Heatmap overview", function() {

    cat(
      "Samples:                         ",
      heatmap_overview$n_samples,
      "\n",
      sep = ""
    )

    cat(
      "Features selected:               ",
      heatmap_overview$n_features_selected,
      "\n",
      sep = ""
    )

    cat(
      "Features excluded:               ",
      heatmap_overview$n_features_excluded,
      "\n",
      sep = ""
    )

    cat(
      "Selection method:                ",
      selection_method,
      "\n",
      sep = ""
    )

    cat(
      "Comparison:                      ",
      if (is.null(comparison_label)) "Not used" else comparison_label,
      "\n",
      sep = ""
    )
  })

  .print_block("Visualization settings", function() {

    cat(
      "Normalization:                   ",
      normalization_method,
      "\n",
      sep = ""
    )

    cat(
      "Visualization scale:             ",
      visualization_scale,
      "\n",
      sep = ""
    )

    cat(
      "Z-score:                         ",
      if (zscore) "Yes" else "No",
      "\n",
      sep = ""
    )

    cat(
      "Cluster rows:                    ",
      if (cluster_rows) "Yes" else "No",
      "\n",
      sep = ""
    )

    cat(
      "Cluster columns:                 ",
      if (cluster_cols) "Yes" else "No",
      "\n",
      sep = ""
    )
  })
}

# =============================================================================
# 12. Return updated project
# =============================================================================

return(invisible(proj))

}

# =============================================================================
# Print method for metabol_heatmap objects
# =============================================================================
#' @keywords internal
#' @method print metabol_heatmap
#' @export

print.metabol_heatmap <- function(x, ...) {

  .print_header("Metabolomics Heatmap")

  .print_block("Heatmap information", function() {

    cat(
      "Features used:                   ",
      length(x$features_used),
      "\n",
      sep = ""
    )

    cat(
      "Selection method:                ",
      x$processing_info$selection_method,
      "\n",
      sep = ""
    )

    cat(
      "Normalization:                   ",
      x$processing_info$normalization_method,
      "\n",
      sep = ""
    )

    cat(
      "Visualization scale:             ",
      x$processing_info$visualization_scale,
      "\n",
      sep = ""
    )

    cat(
      "Z-score:                         ",
      x$processing_info$zscore,
      "\n",
      sep = ""
    )

    cat(
      "Comparison:                      ",
      if (is.null(x$comparison)) "Not used" else x$comparison,
      "\n",
      sep = ""
    )
  })

  .print_block("Selected features", function() {
    print(utils::head(x$features_used, 5))
  })

  invisible(x)
}
