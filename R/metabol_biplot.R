#' PCA Biplot of Metabolomics Data
#'
#' @description
#' Generates a principal component analysis (PCA) biplot to explore sample
#' distribution patterns and the contribution of selected metabolite features
#' to the principal component axes.
#'
#' The function combines sample coordinates and metabolite loading vectors
#' in a single visualization, allowing the simultaneous examination of
#' multivariate sample structure and feature contributions.
#'
#' Metabolites can be selected according to their contribution to the
#' selected principal components, their statistical evidence in a differential
#' analysis, or a combination of both criteria.
#'
#' @param project A \code{metabol_project} object containing dimensionality
#' reduction results generated using \code{metabol_dimred()}.
#'
#' @param features Optional character vector specifying metabolite features
#' to be displayed in the biplot. If provided, feature selection is performed
#' manually and \code{top_n} is ignored. All specified features must be
#' available in the PCA loading matrix. If \code{NULL}, features are selected
#' automatically according to the specified \code{style}.
#'
#' @param top_n Positive integer specifying the maximum number of metabolite
#' features selected for visualization when \code{features = NULL}.
#' If fewer eligible features are available, all eligible features are
#' displayed. Defaults to \code{10}.
#'
#' @param pcs Integer vector of length two specifying the principal components
#' used for the biplot axes. Both components must be available in the stored
#' PCA results and have non-zero variance. Defaults to \code{c(1, 2)}.
#'
#' @param style Character string specifying the criterion used for automatic
#' metabolite feature selection. Available options:
#' \itemize{
#'  \item \code{"loading"}: selects features with the largest loading
#'  magnitudes across the two selected principal components.
#'  \item \code{"comparison"}: selects features according to adjusted
#'  p-values from a differential analysis, prioritizing features with
#'  stronger statistical evidence and larger absolute log2 fold changes
#'  when adjusted p-values are tied.
#'  \item \code{"hybrid"}: combines loading magnitude and differential
#'  analysis evidence using equally weighted feature rankings.
#' }
#' Defaults to \code{"loading"}.
#'
#' @param contrast Optional character string specifying the differential
#' analysis contrast used for feature selection when
#' \code{style = "comparison"} or \code{style = "hybrid"}.
#' The contrast must match a contrast available in the stored
#' \code{metabol_compare()} results. If only one contrast is available,
#' it is selected automatically when \code{contrast = NULL}.
#' If multiple contrasts are available, an explicit contrast must be
#' specified. This argument is not required when features are selected
#' manually or when \code{style = "loading"}.
#'
#' @param group_col Optional character string specifying the metadata
#' variable used to annotate samples in the biplot. If \code{NULL},
#' the grouping variable stored in the dimensionality reduction results
#' is used. If no grouping variable is available, samples are displayed
#' without group annotations.
#'
#' @param group_colors Optional character vector specifying the colors used
#' to represent experimental groups. Can be an unnamed vector containing
#' exactly one color per group, assigned according to the order of the
#' grouping variable levels. Alternatively, a named vector can be used,
#' with names corresponding exactly to the grouping variable levels.
#' If \code{NULL}, default ggplot2 colors are used.
#'
#' @param point_size Positive numeric value specifying the size of sample
#' points in the biplot. Defaults to \code{2}.
#'
#' @param label_size Positive numeric value specifying the text size of
#' metabolite feature labels. Defaults to \code{3}.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated PCA biplot.
#' The plot is stored in the resulting object regardless of this setting.
#' Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the biplot
#' generation process, including the number of samples and available
#' features, selected features, PCA components, variance explained,
#' selection strategy and grouping information. Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves PCA results from the current
#' \code{metabol_project} object. Therefore, \code{metabol_dimred()} must
#' be performed before generating a biplot.
#'
#' The biplot combines sample coordinates and feature loading vectors
#' from the stored PCA decomposition. The selected principal components
#' determine the horizontal and vertical axes of the visualization.
#'
#' \strong{Sample coordinates and metabolite loadings}
#'
#' Sample coordinates represent the position of each sample in the selected
#' principal component space. Samples located close to one another have
#' similar projections onto the displayed components.
#'
#' Metabolite loading vectors represent the contribution and direction
#' of each feature in the selected principal component space. Their
#' orientation indicates the direction of association with the corresponding
#' components, while their relative lengths reflect the magnitude of their
#' contributions to the displayed axes.
#'
#' Loading vectors are scaled for visualization so that they can be displayed
#' alongside sample coordinates. This graphical scaling does not modify the
#' underlying PCA loadings or sample coordinates.
#'
#' The resulting biplot is intended for exploratory interpretation.
#' Sample distances and angles between loading vectors should be interpreted
#' in the context of the selected PCA dimensions and the scaling applied
#' to the visualization.
#'
#' \strong{Metabolite feature selection}
#'
#' When \code{features} is provided, the specified features are displayed
#' directly, independently of the automatic selection strategy.
#'
#' When \code{features = NULL}, the \code{style} argument determines
#' how features are selected:
#'
#' \itemize{
#'  \item \strong{Loading-based selection:} features are ranked according
#'  to the Euclidean magnitude of their loadings across the selected
#'  principal components.
#'  \item \strong{Comparison-based selection:} features are ranked
#'  primarily by adjusted p-value from the stored differential analysis.
#'  Absolute log2 fold change is used to prioritize features with tied
#'  adjusted p-values.
#'  \item \strong{Hybrid selection:} features are ranked independently
#'  according to loading magnitude and adjusted p-value. The resulting
#'  normalized rankings are combined with equal weights to obtain a
#'  composite selection score.
#' }
#'
#' Comparison-based and hybrid selection require differential analysis
#' results generated using \code{metabol_compare()}. Only features
#' available in both the PCA loading matrix and the selected differential
#' analysis results are eligible for these selection strategies.
#'
#' Features without finite adjusted p-values are excluded from automatic
#' comparison-based and hybrid selection.
#'
#' When multiple contrasts are available, the contrast used for feature
#' selection must be specified using \code{contrast}. If only one contrast
#' is available, it is selected automatically.
#'
#' The feature selection table is retained in the resulting object,
#' including loading magnitudes, differential analysis statistics when
#' applicable, selection scores and selection status.
#'
#' \strong{Group annotations}
#'
#' When a grouping variable is available, samples are annotated according
#' to their corresponding experimental groups. Missing or empty group
#' assignments are represented as \code{"Not available"}.
#'
#' Custom group colors can be supplied using \code{group_colors}.
#' The same colors are applied consistently to the sample points
#' in the biplot.
#'
#' \strong{Interpretation}
#'
#' The biplot provides a joint exploratory representation of sample
#' distribution and selected metabolite contributions. Features with
#' similar loading directions tend to exhibit similar patterns of
#' association with the displayed principal components, whereas features
#' pointing in opposite directions tend to have opposing loading patterns
#' across these dimensions.
#'
#' The biplot does not constitute a statistical test of group separation
#' or differential abundance. Statistical evidence should be evaluated
#' using the corresponding differential analysis results and appropriate
#' inferential procedures.
#'
#' Importantly, PCA and differential analysis results may originate from
#' different preprocessing configurations. The PCA representation reflects
#' the normalization data used by \code{metabol_dimred()}, whereas
#' comparison statistics reflect the data used by \code{metabol_compare()}.
#' When comparison-based feature selection is used, these results are
#' combined only for exploratory feature prioritization.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' The biplot results are stored in an object of class
#' \code{metabol_biplot}, containing:
#' \describe{
#'  \item{summary}{General biplot overview, including the number of samples,
#'  available and selected features, selected principal components,
#'  variance explained, selection strategy, contrast when applicable,
#'  and grouping variable.}
#'  \item{processing_info}{Information about the biplot configuration,
#'  including the requested number of features, manual or automatic
#'  selection, selected feature names, loading vector scaling factor,
#'  group colors and graphical parameters.}
#'  \item{selection}{Feature selection table containing loading magnitudes,
#'  differential analysis statistics when applicable, selection scores
#'  and indicators identifying selected features.}
#'  \item{data}{A named list containing the sample coordinates and selected
#'  metabolite loading vectors used to construct the biplot.}
#'  \item{plots}{A named list containing the generated PCA biplot
#'  as a ggplot object.}
#' }
#'
#' @examples
#' \dontrun{
#' # Generate a biplot using loading-based feature selection
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   style = "loading",
#'   top_n = 5
#' )
#'
#' # Select features based on differential analysis
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   style = "comparison",
#'   contrast = "Treatment_vs_Control",
#'   top_n = 10
#' )
#'
#' # Combine PCA loadings and differential analysis evidence
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   style = "hybrid",
#'   contrast = "Treatment_vs_Control",
#'   top_n = 10
#' )
#'
#' # Use a different pair of principal components
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   pcs = c(2, 3),
#'   style = "loading"
#' )
#'
#' # Manually select metabolite features
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   features = c("D_Glucose", "L_Lactate", "Alanine", "Citrate")
#' )
#'
#' # Customize group colors and graphical parameters
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   group_colors = c(
#'     "Control" = "#3B4CC0",
#'     "Treatment" = "#D7191C"
#'  ),
#'   point_size = 2.5,
#'   label_size = 3.5
#' )
#'
#' # Generate and store the biplot without displaying it
#' my_project <- metabol_biplot(
#'   project = my_project,
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_dimred}},
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_volcano}}
#'
#' @export

metabol_biplot <- function(
    project,
    features = NULL,
    top_n = 10,
    pcs = c(1, 2),
    style = c("loading", "comparison", "hybrid"),
    contrast = NULL,
    group_col = NULL,
    group_colors = NULL,
    point_size = 2,
    label_size = 3,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies(c("ggplot2", "ggrepel"))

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
  plot = plot,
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

# Biplot style
style <- match.arg(style)

# Number of metabolites
if (!is.numeric(top_n) ||
    length(top_n) != 1L ||
    is.na(top_n) ||
    !is.finite(top_n) ||
    top_n < 1 ||
    top_n != floor(top_n)) {
  stop(
    "'top_n' must be a single positive integer.",
    call. = FALSE
  )
}

# Principal components
if (!is.numeric(pcs) ||
    length(pcs) != 2L ||
    anyNA(pcs) ||
    any(!is.finite(pcs)) ||
    any(pcs < 1) ||
    any(pcs != floor(pcs)) ||
    anyDuplicated(pcs)) {
  stop(
    "'pcs' must contain two distinct positive integers.",
    call. = FALSE
  )
}

pcs <- as.integer(pcs)

# Manual metabolite selection
if (!is.null(features)) {

  if (!is.character(features) ||
      length(features) == 0L ||
      anyNA(features) ||
      any(trimws(features) == "") ||
      anyDuplicated(features)) {
    stop(
      "'features' must be NULL or a vector of unique, non-empty metabolite names.",
      call. = FALSE
    )
  }
}

# Contrast
if (!is.null(contrast)) {

  if (!is.character(contrast) ||
      length(contrast) != 1L ||
      is.na(contrast) ||
      trimws(contrast) == "") {
    stop(
      "'contrast' must be NULL or a single non-empty character string.",
      call. = FALSE
    )
  }
}

# Grouping variable
if (!is.null(group_col)) {

  if (!is.character(group_col) ||
      length(group_col) != 1L ||
      is.na(group_col) ||
      trimws(group_col) == "") {
    stop(
      "'group_col' must be NULL or a single non-empty character string.",
      call. = FALSE
    )
  }
}

# Point size
if (!is.numeric(point_size) ||
    length(point_size) != 1L ||
    is.na(point_size) ||
    !is.finite(point_size) ||
    point_size <= 0) {
  stop(
    "'point_size' must be a single positive finite number.",
    call. = FALSE
  )
}

# Label size
if (!is.numeric(label_size) ||
    length(label_size) != 1L ||
    is.na(label_size) ||
    !is.finite(label_size) ||
    label_size <= 0) {
  stop(
    "'label_size' must be a single positive finite number.",
    call. = FALSE
  )
}

# =============================================================================
# 3. Retrieve dimensionality reduction results
# =============================================================================

dimred <- .get_dimred_data(proj)

# Validate dimensionality reduction object
if (is.null(dimred)) {
  stop(
    "No dimensionality reduction results found. Run metabol_dimred() first.",
    call. = FALSE
  )
}

if (!inherits(dimred, "metabol_dimred")) {
  stop(
    "Invalid dimensionality reduction object found in project.",
    call. = FALSE
  )
}

# Retrieve PCA results
pca_results <- dimred$PCA

if (is.null(pca_results) ||
    is.null(pca_results$model) ||
    is.null(pca_results$loadings) ||
    is.null(pca_results$coordinates)) {
  stop(
    "Incomplete PCA results found in dimensionality reduction object.",
    call. = FALSE
  )
}

# Retrieve PCA model
pca_model <- pca_results$model

# Retrieve PCA loadings
loadings <- pca_results$loadings

# Retrieve PCA coordinates
pca_coordinates <- pca_results$coordinates

# Validate PCA model
if (!inherits(pca_model, "prcomp")) {
  stop(
    "Invalid PCA model found in dimensionality reduction object.",
    call. = FALSE
  )
}

# Validate loadings
if (!is.matrix(loadings) ||
    !is.numeric(loadings)) {
  stop(
    "PCA loadings must be a numeric matrix.",
    call. = FALSE
  )
}

# Validate PCA coordinates
if (!is.matrix(pca_coordinates) ||
    !is.numeric(pca_coordinates)) {
  stop(
    "PCA coordinates must be a numeric matrix.",
    call. = FALSE
  )
}

# Validate requested principal components
if (max(pcs) > ncol(pca_coordinates) ||
    max(pcs) > ncol(loadings) ||
    max(pcs) > length(pca_model$sdev)) {
  stop(
    paste0(
      "Requested principal components are unavailable. ",
      "Check the number of components retained by metabol_dimred()."
    ),
    call. = FALSE
  )
}

# Validate PCA feature identifiers
if (is.null(rownames(loadings)) ||
    anyNA(rownames(loadings)) ||
    any(trimws(rownames(loadings)) == "") ||
    anyDuplicated(rownames(loadings))) {
  stop(
    "PCA loadings must contain valid, unique feature identifiers.",
    call. = FALSE
  )
}

# Validate PCA sample identifiers
if (is.null(rownames(pca_coordinates)) ||
    anyNA(rownames(pca_coordinates)) ||
    any(trimws(rownames(pca_coordinates)) == "") ||
    anyDuplicated(rownames(pca_coordinates))) {
  stop(
    "PCA coordinates must contain valid, unique sample identifiers.",
    call. = FALSE
  )
}

# Validate PCA dimensions
if (nrow(loadings) < 1L ||
    nrow(pca_coordinates) < 2L) {
  stop(
    "Insufficient PCA loadings or sample coordinates available.",
    call. = FALSE
  )
}

# Retrieve sample identifiers
sample_ids <- rownames(pca_coordinates)

# Retrieve feature identifiers
feature_ids <- rownames(loadings)

# Retrieve selected components
pc_x <- pcs[1]
pc_y <- pcs[2]

# Retrieve PCA standard deviations
pca_sdev <- pca_model$sdev

if (any(!is.finite(loadings)) ||
    any(!is.finite(pca_coordinates)) ||
    any(!is.finite(pca_sdev)) ||
    any(pca_sdev < 0)) {
  stop(
    "PCA results contain non-finite or invalid numerical values.",
    call. = FALSE
  )
}

if (sum(pca_sdev^2) <= 0 ||
    any(pca_sdev[pcs] <= 0)) {
  stop(
    "Selected principal components have zero variance.",
    call. = FALSE
  )
}

# =============================================================================
# 4. Retrieve normalized data and metadata
# =============================================================================

normalized_data <- .get_normalized_data(proj)

if (is.null(normalized_data)) {
  stop(
    "No normalized data found in project. Run metabol_normalize() first.",
    call. = FALSE
  )
}

if (!inherits(normalized_data, "normalized_data")) {
  stop(
    "Invalid normalized data object found in project.",
    call. = FALSE
  )
}

# Retrieve metadata
metadata <- normalized_data$metadata

# Resolve grouping variable
if (is.null(group_col)) {
  group_col <- dimred$summary$group_col
}

# Validate metadata
if (!is.null(metadata)) {

  if (!is.data.frame(metadata)) {
    stop(
      "Normalized metadata must be a data.frame or NULL.",
      call. = FALSE
    )
  }

  if (is.null(rownames(metadata)) ||
      anyNA(rownames(metadata)) ||
      any(trimws(rownames(metadata)) == "") ||
      anyDuplicated(rownames(metadata))) {
    stop(
      "Normalized metadata must contain valid, unique sample identifiers in its rownames.",
      call. = FALSE
    )
  }

  # Match metadata to PCA sample order
  missing_samples <- setdiff(
    sample_ids,
    rownames(metadata)
  )

  if (length(missing_samples) > 0L) {
    stop(
      paste0(
        "Some PCA samples were not found in normalized metadata: ",
        paste(missing_samples, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  metadata <- metadata[
    match(sample_ids, rownames(metadata)),
    ,
    drop = FALSE
  ]

  # Confirm sample alignment
  if (!identical(rownames(metadata), sample_ids)) {
    stop(
      "Unable to align normalized metadata with PCA sample coordinates.",
      call. = FALSE
    )
  }
}

# Validate grouping variable
if (!is.null(group_col)) {

  if (!is.character(group_col) ||
      length(group_col) != 1L ||
      is.na(group_col) ||
      trimws(group_col) == "") {
    stop(
      "'group_col' must be NULL or a single non-empty character string.",
      call. = FALSE
    )
  }

  if (is.null(metadata)) {
    stop(
      "A grouping variable was specified, but normalized metadata is unavailable.",
      call. = FALSE
    )
  }

  if (!group_col %in% colnames(metadata)) {
    stop(
      sprintf(
        "Grouping variable '%s' not found in normalized metadata.",
        group_col
      ),
      call. = FALSE
    )
  }

  # Retrieve group information
  group_values <- as.character(metadata[[group_col]])

  group_values[
    is.na(group_values) | trimws(group_values) == ""
  ] <- "Not available"

  group_levels <- unique(group_values)

  groups <- factor(
    group_values,
    levels = group_levels
  )

} else {

  groups <- NULL
  group_levels <- NULL

}

# =============================================================================
# 5. Validate group colors
# =============================================================================

if (!is.null(group_colors)) {

  if (is.null(group_col)) {
    stop(
      "'group_colors' requires a valid grouping variable.",
      call. = FALSE
    )
  }

  if (!is.character(group_colors) ||
      length(group_colors) == 0L ||
      anyNA(group_colors) ||
      any(trimws(group_colors) == "")) {
    stop(
      "'group_colors' must be a non-empty character vector of valid colors.",
      call. = FALSE
    )
  }

  # Validate color specifications
  color_check <- tryCatch(
    {
      grDevices::col2rgb(group_colors)
      TRUE
    },
    error = function(e) FALSE
  )

  if (!color_check) {
    stop(
      "'group_colors' contains invalid color specifications.",
      call. = FALSE
    )
  }

  # Validate named colors
  if (!is.null(names(group_colors))) {

    if (anyNA(names(group_colors)) ||
        any(trimws(names(group_colors)) == "") ||
        anyDuplicated(names(group_colors))) {
      stop(
        "Named group colors must have unique, non-empty group names.",
        call. = FALSE
      )
    }

    if (!setequal(names(group_colors), group_levels)) {
      stop(
        paste0(
          "Named group colors must correspond exactly to the grouping ",
          "variable levels."
        ),
        call. = FALSE
      )
    }

  } else {

    if (length(group_colors) != length(group_levels)) {
      stop(
        paste0(
          "The number of group colors must match the number of groups ",
          "when colors are provided without names."
        ),
        call. = FALSE
      )
    }

    names(group_colors) <- group_levels
  }
}

# =============================================================================
# 6. Retrieve comparison results
# =============================================================================

comp_obj <- NULL
contrast_results <- NULL

if (style %in% c("comparison", "hybrid") && is.null(features)) {

  # ===============================================
  # 6.1. Retrieve comparison object
  # ===============================================

  comp_obj <- .get_comparison_data(proj)

  if (is.null(comp_obj) || !inherits(comp_obj, "metabol_compare")) {
    stop(
      paste0(
        "No valid metabol_compare object found in the project. ",
        "Please run metabol_compare() first."
      ),
      call. = FALSE
    )
  }

  # ===============================================
  # 6.2. Validate comparison results
  # ===============================================

  comparison_results <- comp_obj$results

  if (!is.data.frame(comparison_results) ||
      !all(
        c("Feature", "contrast", "log2FC", "pvalue", "padj") %in%
        colnames(comparison_results)
      )) {

    stop(
      paste0(
        "The comparison object does not contain the expected ",
        "differential analysis results."
      ),
      call. = FALSE
    )
  }

  # ===============================================
  # 6.3. Identify available contrasts
  # ===============================================

  available_contrasts <- unique(
    as.character(comparison_results$contrast)
  )

  if (length(available_contrasts) == 0L ||
      anyNA(available_contrasts)) {

    stop(
      "No valid contrasts were found in the comparison results.",
      call. = FALSE
    )
  }

  # Automatically select a single available contrast
  if (is.null(contrast)) {

    if (length(available_contrasts) == 1L) {

      contrast <- available_contrasts[1]

    } else {

      stop(
        paste0(
          "Multiple contrasts are available in the comparison object. ",
          "Please specify one using the 'contrast' argument. ",
          "Available contrasts: ",
          paste(available_contrasts, collapse = ", "),
          "."
        ),
        call. = FALSE
      )

    }
  }

  # ===============================================
  # 6.4. Validate selected contrast
  # ===============================================

  if (!contrast %in% available_contrasts) {

    stop(
      paste0(
        "Contrast '",
        contrast,
        "' was not found in the comparison object. ",
        "Available contrasts: ",
        paste(available_contrasts, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  # Retrieve selected contrast results
  contrast_results <- comparison_results[
    comparison_results$contrast == contrast,
    ,
    drop = FALSE
  ]

}

# =============================================================================
# 7. Select metabolites for biplot
# =============================================================================

# ===============================================
# 7.1. Calculate loading scores
# ===============================================

loading_scores <- sqrt(
  loadings[, pcs[1]]^2 +
    loadings[, pcs[2]]^2
)

names(loading_scores) <- feature_ids

# ===============================================
# 7.2. Manual feature selection
# ===============================================

if (!is.null(features)) {

  # Validate feature availability
  unknown_features <- setdiff(features, feature_ids)

  if (length(unknown_features) > 0L) {
    stop(
      paste0(
        "The following features were not found in the PCA loadings: ",
        paste(unknown_features, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  selected_features <- features

  selection_table <- data.frame(
    Feature = feature_ids,
    loading_score = unname(loading_scores),
    pvalue = NA_real_,
    padj = NA_real_,
    log2FC = NA_real_,
    selection_score = NA_real_,
    stringsAsFactors = FALSE
  )

  selection_table$selected <- selection_table$Feature %in%
    selected_features

} else {

  # ===============================================
  # 7.3. Prepare candidate features
  # ===============================================

  candidate_features <- feature_ids

  if (style %in% c("comparison", "hybrid")) {

    # Keep features available in both analyses
    candidate_features <- intersect(
      feature_ids,
      as.character(contrast_results$Feature)
    )

    if (length(candidate_features) == 0L) {
      stop(
        paste0(
          "No common features were found between the PCA loadings ",
          "and the selected comparison results."
        ),
        call. = FALSE
      )
    }

    # Match comparison results to PCA feature order
    comparison_idx <- match(
      candidate_features,
      contrast_results$Feature
    )

    candidate_results <- contrast_results[
      comparison_idx,
      ,
      drop = FALSE
    ]

    # Validate numerical comparison fields
    if (!is.numeric(candidate_results$padj) ||
        !is.numeric(candidate_results$log2FC)) {

      stop(
        "Comparison results contain invalid numerical fields.",
        call. = FALSE
      )
    }

    # Remove features without valid adjusted p-values
    valid_padj <- is.finite(candidate_results$padj) &
      candidate_results$padj >= 0 &
      candidate_results$padj <= 1

    candidate_features <- candidate_features[valid_padj]

    candidate_results <- candidate_results[
      valid_padj,
      ,
      drop = FALSE
    ]

    if (length(candidate_features) == 0L) {
      stop(
        paste0(
          "No features with valid adjusted p-values were found ",
          "for contrast '",
          contrast,
          "'."
        ),
        call. = FALSE
      )
    }

  }

  # ===============================================
  # 7.4. Build selection table
  # ===============================================

  candidate_idx <- match(candidate_features, feature_ids)

  selection_table <- data.frame(
    Feature = candidate_features,
    loading_score = unname(loading_scores[candidate_features]),
    pvalue = NA_real_,
    padj = NA_real_,
    log2FC = NA_real_,
    selection_score = NA_real_,
    stringsAsFactors = FALSE
  )

  if (style %in% c("comparison", "hybrid")) {

    selection_table$pvalue <- candidate_results$pvalue
    selection_table$padj <- candidate_results$padj
    selection_table$log2FC <- candidate_results$log2FC

  }

  # ===============================================
  # 7.5. Calculate selection scores
  # ===============================================

  if (style == "loading") {

    selection_table$selection_score <-
      selection_table$loading_score

    selection_order <- order(
      -selection_table$selection_score,
      selection_table$Feature
    )

  } else if (style == "comparison") {

    selection_table$selection_score <-
      selection_table$padj

    selection_order <- order(
      selection_table$selection_score,
      -abs(selection_table$log2FC),
      selection_table$Feature
    )

  } else {

    # Rank-based scores normalized between 0 and 1
    rank_score <- function(x, decreasing = TRUE) {

      n <- length(x)

      if (n == 1L) {
        return(1)
      }

      ranks <- rank(
        x,
        ties.method = "average",
        na.last = "keep"
      )

      if (decreasing) {
        (n - ranks) / (n - 1)
      } else {
        (ranks - 1) / (n - 1)
      }
    }

    loading_rank <- rank_score(
      selection_table$loading_score,
      decreasing = TRUE
    )

    comparison_rank <- rank_score(
      selection_table$padj,
      decreasing = FALSE
    )

    selection_table$selection_score <- (
      loading_rank + comparison_rank
    ) / 2

    selection_order <- order(
      -selection_table$selection_score,
      selection_table$padj,
      -selection_table$loading_score,
      selection_table$Feature
    )

  }

  # ===============================================
  # 7.6. Select top features
  # ===============================================

  n_available <- nrow(selection_table)

  n_selected <- min(top_n, n_available)

  if (top_n > n_available) {
    warning(
      paste0(
        "'top_n' (",
        top_n,
        ") exceeds the number of available features (",
        n_available,
        "). Selecting all available features."
      ),
      call. = FALSE
    )
  }

  selected_idx <- selection_order[
    seq_len(n_selected)
  ]

  selected_features <- selection_table$Feature[
    selected_idx
  ]

  selection_table$selected <- selection_table$Feature %in%
    selected_features

}

# =============================================================================
# 8. Prepare sample coordinates
# =============================================================================

# ===============================================
# 8.1. Extract selected PCA coordinates
# ===============================================

sample_data <- data.frame(
  Sample = sample_ids,
  PC_x = as.numeric(pca_coordinates[, pc_x]),
  PC_y = as.numeric(pca_coordinates[, pc_y]),
  stringsAsFactors = FALSE
)

# ===============================================
# 8.2. Add group information
# ===============================================

if (!is.null(groups)) {
  sample_data$Group <- groups
}

# ===============================================
# 8.3. Calculate explained variance
# ===============================================

pca_variance <- pca_sdev^2 / sum(pca_sdev^2)

variance_x <- 100 * pca_variance[pc_x]
variance_y <- 100 * pca_variance[pc_y]

# ===============================================
# 8.4. Prepare axis labels
# ===============================================

pc_x_label <- paste0(
  "PC",
  pc_x,
  " (",
  round(variance_x, 1),
  "%)"
)

pc_y_label <- paste0(
  "PC",
  pc_y,
  " (",
  round(variance_y, 1),
  "%)"
)

# =============================================================================
# 9. Prepare metabolite loading vectors
# =============================================================================

# ===============================================
# 9.1. Extract selected loadings
# ===============================================

selected_loadings <- loadings[
  selected_features,
  pcs,
  drop = FALSE
]

# ===============================================
# 9.2. Scale loadings by PCA standard deviations
# ===============================================

metabolite_vectors <- data.frame(
  Feature = selected_features,
  PC_x = selected_loadings[, 1] * pca_sdev[pc_x],
  PC_y = selected_loadings[, 2] * pca_sdev[pc_y],
  stringsAsFactors = FALSE
)

# ===============================================
# 9.3. Calculate common arrow scaling factor
# ===============================================

max_score_x <- max(abs(sample_data$PC_x))
max_score_y <- max(abs(sample_data$PC_y))

max_vector_x <- max(abs(metabolite_vectors$PC_x))
max_vector_y <- max(abs(metabolite_vectors$PC_y))

scale_candidates <- c(
  if (max_vector_x > 0) max_score_x / max_vector_x,
  if (max_vector_y > 0) max_score_y / max_vector_y
)

if (length(scale_candidates) == 0L ||
    any(!is.finite(scale_candidates)) ||
    any(scale_candidates <= 0)) {

  stop(
    paste0(
      "Could not calculate a valid scaling factor for metabolite ",
      "loading vectors. Please check the selected PCA components ",
      "and loading values."
    ),
    call. = FALSE
  )
}

arrow_scale <- 0.8 * min(scale_candidates)

# ===============================================
# 9.4. Apply arrow scaling
# ===============================================

metabolite_vectors$PC_x_scaled <-
  metabolite_vectors$PC_x * arrow_scale

metabolite_vectors$PC_y_scaled <-
  metabolite_vectors$PC_y * arrow_scale

# =============================================================================
# 10. Build PCA biplot
# =============================================================================

# ===============================================
# 10.1. Initialize plot
# ===============================================

p_biplot <- ggplot2::ggplot()

# ===============================================
# 10.2. Add sample coordinates
# ===============================================

if (!is.null(group_col)) {

  p_biplot <- p_biplot +
    ggplot2::geom_point(
      data = sample_data,
      ggplot2::aes(
        x = .data$PC_x,
        y = .data$PC_y,
        color = .data$Group
      ),
      size = point_size,
      alpha = 0.8
    )

  if (!is.null(group_colors)) {
    p_biplot <- p_biplot +
      ggplot2::scale_color_manual(
        values = group_colors,
        drop = FALSE
      )
  }

} else {

  p_biplot <- p_biplot +
    ggplot2::geom_point(
      data = sample_data,
      ggplot2::aes(
        x = .data$PC_x,
        y = .data$PC_y
      ),
      size = point_size,
      alpha = 0.8,
      color = "grey40"
    )

}

# ===============================================
# 10.3. Add metabolite vectors
# ===============================================

p_biplot <- p_biplot +
  ggplot2::geom_segment(
    data = metabolite_vectors,
    ggplot2::aes(
      x = 0,
      y = 0,
      xend = .data$PC_x_scaled,
      yend = .data$PC_y_scaled
    ),
    color = "grey40",
    linewidth = 0.6,
    arrow = grid::arrow(
      length = grid::unit(0.18, "cm"),
      type = "closed"
    )
  )

# ===============================================
# 10.4. Add metabolite labels
# ===============================================

p_biplot <- p_biplot +
  ggrepel::geom_text_repel(
    data = metabolite_vectors,
    ggplot2::aes(
      x = .data$PC_x_scaled,
      y = .data$PC_y_scaled,
      label = .data$Feature
    ),
    size = label_size,
    color = "grey40",
    max.overlaps = Inf,
    min.segment.length = 0
  )

# ===============================================
# 10.5. Finalize plot
# ===============================================

p_biplot <- p_biplot +
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey75",
    linewidth = 0.4
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey75",
    linewidth = 0.4
  ) +
  ggplot2::labs(
    title = "PCA biplot",
    subtitle = paste0(
      "Feature selection: ",
      style,
      if (!is.null(contrast) &&
          style %in% c("comparison", "hybrid")) {
        paste0(" | Contrast: ", contrast)
      } else {
        ""
      }
    ),
    x = pc_x_label,
    y = pc_y_label,
    color = group_col
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
    ),
    legend.title = ggplot2::element_text(
    )
  )

# =============================================================================
# 11. Display biplot
# =============================================================================

if(plot) {
print(p_biplot)
}

# =============================================================================
# 12. Build metabol_biplot object
# =============================================================================

# ===============================================
# 12.1. General summary
# ===============================================

biplot_summary <- list(
  timestamp = Sys.time(),
  n_samples = nrow(sample_data),
  n_features_available = length(feature_ids),
  n_features_selected = length(selected_features),
  pcs = pcs,
  variance_explained = c(
    PC_x = variance_x,
    PC_y = variance_y
  ),
  style = style,
  contrast = if (style %in% c("comparison", "hybrid")) {
    contrast
  } else {
    NULL
  },
  group_col = group_col
)

# ===============================================
# 12.2. Processing information
# ===============================================

processing_info <- list(
  top_n = top_n,
  manual_selection = !is.null(features),
  selected_features = selected_features,
  arrow_scale = arrow_scale,
  group_colors = group_colors,
  point_size = point_size,
  label_size = label_size
)

# ===============================================
# 12.3. Build final object
# ===============================================

obj <- list(
  summary = biplot_summary,
  selection = selection_table,
  data = list(
    samples = sample_data,
    metabolites = metabolite_vectors
  ),
  processing_info = processing_info,
  plots = list(
    biplot = p_biplot
  )
)

class(obj) <- "metabol_biplot"

# =============================================================================
# 13. Attach to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "biplot"
)

# =============================================================================
# 14. Console return
# =============================================================================

if (verbose) {

  .print_header("Metabolomics PCA biplot")

  # ===============================================
  # 14.1. Project overview
  # ===============================================

  .print_block("Project overview", function() {

    cat(
      "Samples:                       ",
      biplot_summary$n_samples,
      "\n",
      sep = ""
    )

    cat(
      "Available features:            ",
      biplot_summary$n_features_available,
      "\n",
      sep = ""
    )

    cat(
      "Selected features:             ",
      biplot_summary$n_features_selected,
      "\n",
      sep = ""
    )

    cat(
      "Principal components:          ",
      paste0("PC", pcs[1], " / PC", pcs[2]),
      "\n",
      sep = ""
    )

  })

  # ===============================================
  # 14.2. Feature selection
  # ===============================================

  .print_block("Feature selection", function() {

    cat(
      "Selection method:              ",
      style,
      "\n",
      sep = ""
    )

    if (!is.null(biplot_summary$contrast)) {
      cat(
        "Contrast:                      ",
        contrast,
        "\n",
        sep = ""
      )
    }

    cat(
      "Manual selection:              ",
      if (is.null(features)) "No" else "Yes",
      "\n",
      sep = ""
    )

  })

  # ===============================================
  # 14.3. PCA information
  # ===============================================

  .print_block("PCA information", function() {

    cat(
      "PC",
      pcs[1],
      " variance explained:        ",
      round(variance_x, 2),
      "%\n",
      sep = ""
    )

    cat(
      "PC",
      pcs[2],
      " variance explained:        ",
      round(variance_y, 2),
      "%\n",
      sep = ""
    )

    cat(
      "Total variance explained:      ",
      round(variance_x + variance_y, 2),
      "%\n",
      sep = ""
    )

    cat(
      "Grouping variable:             ",
      if (is.null(group_col)) "Not used" else group_col,
      "\n",
      sep = ""
    )

  })

}

# =============================================================================
# 15. Return
# =============================================================================

return(invisible(proj))

}
