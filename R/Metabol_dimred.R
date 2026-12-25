#' Dimensionality Reduction of Metabolomics Data
#'
#' Performs unsupervised dimensionality reduction of normalized metabolomics
#' data using principal component analysis (PCA), uniform manifold
#' approximation and projection (UMAP), and t-distributed stochastic neighbor
#' embedding (t-SNE).
#'
#' The function provides complementary approaches for exploring multivariate
#' metabolomics datasets, allowing the identification of major sources of
#' variation, sample distribution patterns and potential group separation.
#'
#' PCA is always performed and provides a linear representation of the original
#' feature space. UMAP and t-SNE can optionally be performed to generate
#' nonlinear two-dimensional embeddings that emphasize local sample
#' relationships.
#'
#' When a grouping variable is available, samples are represented according
#' to their experimental groups. Optional confidence ellipses can be added
#' to the PCA, UMAP and t-SNE visualizations to illustrate group distributions.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data generated using \code{metabol_normalize()}.
#'
#' @param group_col Optional character string specifying the grouping variable
#' used to annotate samples in the generated visualizations. If \code{NULL},
#' the grouping variable stored in the normalized data object is used.
#' If no grouping variable is available, dimensionality reduction is
#' performed without group annotations.
#'
#' @param run_umap Logical. If \code{TRUE}, performs UMAP dimensionality
#' reduction and generates a corresponding two-dimensional visualization.
#' Defaults to \code{TRUE}.
#'
#' @param run_tsne Logical. If \code{TRUE}, performs t-SNE dimensionalit
#' reduction and generates a corresponding two-dimensional visualization.
#' Defaults to \code{FALSE}.
#'
#' @param add_ellipse Logical. If \code{TRUE}, adds confidence ellipses
#' to the PCA, UMAP and t-SNE visualizations for groups with sufficient
#' observations and two-dimensional variation. Requires a valid grouping
#' variable. Defaults to \code{FALSE}.
#'
#' @param ellipse_level Numeric value between 0 and 1 specifying the
#' confidence level used to construct group ellipses.
#' Defaults to \code{0.95}.
#'
#' @param group_colors Optional character vector specifying the colors used to
#' represent experimental groups in the generated plots. Can be an unnamed
#' vector containing exactly one color per group, assigned according to the
#' order of the grouping variable levels. Alternatively, a named vector can be
#' used, with names corresponding exactly to the grouping variable levels.
#' If \code{NULL}, default ggplot2 colors are used.
#'
#' @param n_neighbors Optional positive integer specifying the number of
#' neighboring samples considered during UMAP dimensionality reduction.
#' Must be greater than 1 and cannot exceed the number of samples minus one.
#' If \code{NULL}, the value is automatically determined as the smaller of
#' 15 or the number of samples minus one. Values exceeding the maximum allowed
#' number of neighbors are automatically reduced with a corresponding message.
#' Defaults to \code{NULL}.
#'
#' @param tsne_perplexity Positive numeric value specifying the perplexity
#' parameter used by t-SNE. Perplexity controls the effective number of
#' neighboring samples considered during the embedding procedure. The value is
#' automatically adjusted when necessary to satisfy the sample-size requirements
#' of the t-SNE implementation. Defaults to \code{30}.
#'
#' @param use_pca_preprocessing Logical. If \code{TRUE}, the selected PCA scores
#' are used as input for UMAP and t-SNE, reducing the dimensionality of the
#' original feature space before nonlinear embedding. If \code{FALSE},
#' the normalized feature matrix is used directly as input. PCA is performed
#' regardless of this setting. Defaults to \code{TRUE}.
#'
#' @param pca_method Character string specifying the strategy used to determine
#' the number of principal components retained for downstream analysis and
#' visualization. Available options:
#' \itemize{
#'  \item \code{"auto"}: selects enough components to reach the specified
#'  cumulative variance threshold, while respecting the minimum and maximum
#'  component limits.
#'  \item \code{"variance"}: selects the minimum number of components required
#'  to reach the specified cumulative variance threshold, subject to the
#'  maximum component limit.
#'  \item \code{"fixed"}: retains the maximum number of components allowed by
#'  \code{pca_max_dims}.
#' }
#' Defaults to \code{"auto"}.
#'
#' @param pca_var_threshold Numeric value greater than 0 and up to 1 specifying
#' the target cumulative proportion of variance explained used by the
#' \code{"auto"} and \code{"variance"} PCA selection strategies. Defaults to
#' \code{0.80}.
#'
#' @param pca_max_dims Positive integer specifying the maximum number of
#' principal components that can be retained. The effective maximum is also
#' constrained by the available non-zero PCA components. Defaults to \code{50}.
#'
#' @param pca_min_dims Positive integer specifying the minimum number of
#' principal components retained by the \code{"auto"} selection strategy,
#' provided that the effective maximum number of available components allows it.
#' Defaults to \code{10}.
#'
#' @param point_size Positive numeric value specifying the size of sample points
#' in the generated visualizations. Defaults to \code{2}.
#'
#' @param seed Optional non-negative integer specifying the random seed used by
#' UMAP and t-SNE to improve reproducibility. If \code{NULL}, the current
#' random number generator state is used. The original random number generator
#' state is preserved after execution. Defaults to \code{NULL}.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated PCA, UMAP and
#' t-SNE plots, depending on which methods are enabled. All generated plots are
#' stored in the resulting dimensionality reduction object regardless of
#' this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the
#' dimensionality reduction process, including dataset dimensions, normalization
#' method, selected PCA components, variance explained, methods performed and
#' grouping information. Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves normalized metabolomics data from the current
#' \code{metabol_project} object. Therefore, \code{metabol_normalize()} must be
#' performed before dimensionality reduction.
#'
#' The normalized feature matrix must contain numeric values with samples
#' represented in rows and metabolite features represented in columns. Missing
#' and infinite values are not allowed. Missing values must be resolved during
#' preprocessing using \code{metabol_normalize()}.
#'
#' Features with zero or non-finite variance are automatically removed before
#' dimensionality reduction. At least two variable features must remain after
#' this procedure.
#'
#' \strong{Principal component analysis}
#'
#' PCA is always performed using centered normalized feature values without
#' additional variance scaling. The original normalization method is therefore
#' preserved, and no additional normalization or scaling is applied by
#' this function.
#'
#' The effective number of available principal components is determined from
#' the non-zero singular values of the PCA decomposition. The selected number
#' of components is constrained by the available components and the
#' \code{pca_min_dims} and \code{pca_max_dims} parameters.
#'
#' The selected PCA scores and loadings are stored in the resulting object.
#' Variance explained and cumulative variance are also calculated for the
#' available components. Feature loadings are ranked by absolute magnitude to
#' facilitate the identification of features contributing most strongly to each
#' retained component.
#'
#' \strong{UMAP and t-SNE}
#'
#' UMAP and t-SNE are optional nonlinear dimensionality reduction methods that
#' generate two-dimensional representations of sample relationships.
#'
#' When \code{use_pca_preprocessing = TRUE}, the selected PCA scores are used
#' as input to both methods. This can reduce computational requirements and
#' limit the influence of redundant or highly correlated features.
#'
#' When \code{use_pca_preprocessing = FALSE}, the normalized feature matrix is
#' used directly as input. In this case, PCA is still performed independently
#' and retained in the resulting object.
#'
#' For UMAP, the number of neighbors is automatically adjusted when the
#' requested value exceeds the maximum allowed by the sample size.
#'
#' For t-SNE, perplexity is automatically reduced when necessary to satisfy
#' the sample-size requirements of the underlying implementation.
#'
#' Both nonlinear methods use two-dimensional embeddings. Their resulting
#' coordinates are intended for exploratory visualization and should not be
#' interpreted as direct measures of global distances or statistical evidence
#' of group separation.
#'
#' \strong{Group annotations and confidence ellipses}
#'
#' When a grouping variable is available, samples are annotated according to
#' their corresponding experimental groups. Missing or empty group assignments
#' are represented as \code{"Not available"}.
#'
#' When \code{add_ellipse = TRUE}, confidence ellipses are generated
#' independently for each group in the PCA, UMAP and t-SNE visualizations.
#'
#' Ellipses are only generated for groups containing at least three
#' observations and sufficient two-dimensional variation. Groups that do not
#' satisfy these requirements are omitted from ellipse visualization,
#' while their sample points remain represented in the plots.
#'
#' The specified \code{ellipse_level} controls the confidence level used by the
#' normal-theory ellipse calculation. Ellipses are descriptive visualization
#' elements and should not be interpreted as formal tests of group differences.
#'
#' Custom group colors can be supplied using the \code{group_colors} argument.
#' The same colors are applied consistently across PCA, UMAP and t-SNE
#' visualizations.
#'
#' \strong{Reproducibility}
#'
#' When a random seed is specified, it is passed to the nonlinear dimensionality
#' reduction procedures. The original random number generator state is restored
#' after execution, preventing the function from modifying the user's
#' subsequent random number generation sequence.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' The dimensionality reduction results are stored in an object of class
#' \code{metabol_dimred}, containing:
#' \describe{
#'  \item{summary}{General dimensionality reduction overview, including the
#'  number of samples, features, retained PCA components, normalization method,
#'  grouping variable and methods performed.}
#'  \item{preprocessing}{Information about the preprocessing configuration,
#'  including the normalization method, PCA preprocessing strategy, PCA
#'  selection method, number of retained components, removed zero-variance
#'  features, input dimensions and random seed.}
#'  \item{PCA}{PCA results, including the fitted model, variance explained,
#'  cumulative variance, scree data, retained loadings, ranked feature
#'  contributions and sample coordinates.}
#'  \item{UMAP}{UMAP results, including the fitted model, sample coordinates
#'  and analysis parameters. Returns \code{NULL} when UMAP is not performed.}
#'  \item{tSNE}{t-SNE results, including the fitted model, sample coordinates
#'  and analysis parameters. Returns \code{NULL} when t-SNE is not performed.}
#'  \item{plots}{A named list containing the generated PCA, UMAP and t-SNE
#'  ggplot objects. Plots corresponding to methods that were not performed
#'  are stored as \code{NULL}.}
#' }
#'
#' @examples
#' \dontrun{
#' # Perform PCA and UMAP using default settings
#' my_project <- metabol_dimred(
#'  project = my_project
#' )
#'
#' # Perform PCA, UMAP and t-SNE
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   run_umap = TRUE,
#'   run_tsne = TRUE
#' )
#'
#' # Customize PCA component selection
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   pca_method = "variance",
#'   pca_var_threshold = 0.90
#' )
#'
#' # Use a fixed number of PCA components
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   pca_method = "fixed",
#'   pca_max_dims = 20
#' )
#'
#' # Perform nonlinear dimensionality reduction without PCA preprocessing
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   use_pca_preprocessing = FALSE
#' )
#'
#' # Add group annotations and confidence ellipses
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   group_col = "Group",
#'   add_ellipse = TRUE,
#'   ellipse_level = 0.95
#' )
#'
#' # Customize group colors
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   group_colors = c(
#'     "Control" = "#3B4CC0",
#'     "Treatment" = "#D7191C"
#'  )
#' )
#'
#' # Adjust UMAP and t-SNE parameters
#' my_project <- metabol_dimred(
#'   project = my_project,
#'   n_neighbors = 10,
#'   tsne_perplexity = 20,
#'   seed = 123
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_volcano}},
#' \code{\link{metabol_plsda}}
#'
#' @export

metabol_dimred <- function(
    project,
    group_col = NULL,
    run_umap = TRUE,
    run_tsne = FALSE,
    add_ellipse = FALSE,
    ellipse_level = 0.95,
    group_colors = NULL,
    n_neighbors = NULL,
    tsne_perplexity = 30,
    use_pca_preprocessing = TRUE,
    pca_method = "auto",
    pca_var_threshold = 0.80,
    pca_max_dims = 50,
    pca_min_dims = 10,
    point_size = 2,
    seed = NULL,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("ggplot2")


if (run_umap) {
  .check_dependencies("umap")
}

if (run_tsne) {
  .check_dependencies("Rtsne")
}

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
  run_umap = run_umap,
  run_tsne = run_tsne,
  add_ellipse = add_ellipse,
  use_pca_preprocessing = use_pca_preprocessing,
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

# PCA preprocessing method
valid_pca_methods <- c("auto", "variance", "fixed")

if (!is.character(pca_method) ||
    length(pca_method) != 1L ||
    is.na(pca_method) ||
    !pca_method %in% valid_pca_methods) {
  stop(
    "'pca_method' must be one of: ",
    paste(valid_pca_methods, collapse = ", "),
    ".",
    call. = FALSE
  )
}

# Ellipse confidence level
if (!is.numeric(ellipse_level) ||
    length(ellipse_level) != 1L ||
    is.na(ellipse_level) ||
    !is.finite(ellipse_level) ||
    ellipse_level <= 0 ||
    ellipse_level >= 1) {
  stop(
    "'ellipse_level' must be a single number between 0 and 1.",
    call. = FALSE
  )
}

# PCA variance threshold
if (!is.numeric(pca_var_threshold) ||
    length(pca_var_threshold) != 1L ||
    is.na(pca_var_threshold) ||
    !is.finite(pca_var_threshold) ||
    pca_var_threshold <= 0 ||
    pca_var_threshold > 1) {
  stop(
    "'pca_var_threshold' must be a number greater than 0 and up to 1.",
    call. = FALSE
  )
}

# PCA dimensions
pca_dimensions <- list(
  pca_max_dims = pca_max_dims,
  pca_min_dims = pca_min_dims
)

invalid_dimensions <- names(pca_dimensions)[
  !vapply(
    pca_dimensions,
    function(x) {
      is.numeric(x) &&
        length(x) == 1L &&
        !is.na(x) &&
        is.finite(x) &&
        x >= 1 &&
        x == floor(x)
    },
    logical(1)
  )
]

if (length(invalid_dimensions) > 0L) {
  stop(
    paste0(
      "The following arguments must be positive integers: ",
      paste(invalid_dimensions, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

if (pca_min_dims > pca_max_dims) {
  stop(
    "'pca_min_dims' cannot be greater than 'pca_max_dims'.",
    call. = FALSE
  )
}

# t-SNE perplexity
if (!is.numeric(tsne_perplexity) ||
    length(tsne_perplexity) != 1L ||
    is.na(tsne_perplexity) ||
    !is.finite(tsne_perplexity) ||
    tsne_perplexity <= 0) {
  stop(
    "'tsne_perplexity' must be a single positive finite number.",
    call. = FALSE
  )
}

# UMAP neighbors
if (!is.null(n_neighbors)) {
  if (!is.numeric(n_neighbors) ||
      length(n_neighbors) != 1L ||
      is.na(n_neighbors) ||
      !is.finite(n_neighbors) ||
      n_neighbors < 2 ||
      n_neighbors != floor(n_neighbors)) {
    stop(
      "'n_neighbors' must be NULL or a positive integer greater than 1.",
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

# Seed
if (!is.null(seed)) {
  if (!is.numeric(seed) ||
      length(seed) != 1L ||
      is.na(seed) ||
      !is.finite(seed) ||
      seed < 0 ||
      seed != floor(seed) ||
      seed > .Machine$integer.max) {
    stop(
      "'seed' must be NULL or a single non-negative integer.",
      call. = FALSE
    )
  }
}

# =============================================================================
# 3. Retrieve normalized data
# =============================================================================

if (is.null(proj$data$normalized_data)) {
  stop(
    "No normalized metabolomics data found. Run metabol_normalize() first.",
    call. = FALSE
  )
}

# Retrieve normalized object
normalized_data <- .get_normalized_data(proj)

if (!inherits(normalized_data, "normalized_data")) {
  stop(
    "Invalid normalized data object found in project.",
    call. = FALSE
  )
}

# Retrieve normalized matrix
feature_matrix <- normalized_data$feature_matrix

# Retrieve aligned metadata and configuration
metadata <- normalized_data$metadata
sample_col <- normalized_data$sample_col

# Resolve grouping variable
if (is.null(group_col)) {
  group_col <- normalized_data$group_col
}

# Retrieve normalization method
normalization_method <- normalized_data$processing_info$method

if (!is.character(normalization_method) ||
    length(normalization_method) != 1L ||
    is.na(normalization_method) ||
    trimws(normalization_method) == "") {
  stop(
    "Invalid normalization method found in normalized data.",
    call. = FALSE
  )
}

# =============================================================================
# 4. Validate normalized data
# =============================================================================

# Feature matrix
if (!is.matrix(feature_matrix) ||
    !is.numeric(feature_matrix)) {
  stop(
    "Normalized feature_matrix must be a numeric matrix.",
    call. = FALSE
  )
}

if (nrow(feature_matrix) < 2L ||
    ncol(feature_matrix) < 2L) {
  stop(
    "Normalized feature_matrix must contain at least two samples and two features.",
    call. = FALSE
  )
}

# Sample identifiers
sample_ids <- rownames(feature_matrix)

if (is.null(sample_ids) ||
    anyNA(sample_ids) ||
    any(trimws(sample_ids) == "") ||
    anyDuplicated(sample_ids)) {
  stop(
    "Normalized feature_matrix must contain valid, unique sample identifiers in its rownames.",
    call. = FALSE
  )
}

# Feature identifiers
feature_ids <- colnames(feature_matrix)

if (is.null(feature_ids) ||
    anyNA(feature_ids) ||
    any(trimws(feature_ids) == "") ||
    anyDuplicated(feature_ids)) {
  stop(
    "Normalized feature_matrix must contain valid, unique feature names.",
    call. = FALSE
  )
}

# Numeric values
if (any(is.nan(feature_matrix))) {
  stop(
    "NaN values detected in normalized feature_matrix.",
    call. = FALSE
  )
}

if (any(is.infinite(feature_matrix), na.rm = TRUE)) {
  stop(
    "Infinite values detected in normalized feature_matrix.",
    call. = FALSE
  )
}

# Metadata
if (!is.null(metadata)) {

  if (!is.data.frame(metadata)) {
    stop(
      "Normalized metadata must be a data.frame or NULL.",
      call. = FALSE
    )
  }

  if (nrow(metadata) != nrow(feature_matrix)) {
    stop(
      "Normalized metadata and feature_matrix have different numbers of samples.",
      call. = FALSE
    )
  }

  if (!is.null(sample_col) &&
      !sample_col %in% colnames(metadata)) {
    stop(
      sprintf(
        "Sample identifier column '%s' not found in normalized metadata.",
        sample_col
      ),
      call. = FALSE
    )
  }

  if (is.null(rownames(metadata)) ||
      !identical(rownames(metadata), sample_ids)) {
    stop(
      paste0(
        "Normalized metadata rownames must match the sample identifiers ",
        "and order in feature_matrix."
      ),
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
}

# Ellipse requirement
if (add_ellipse && is.null(group_col)) {
  stop(
    "'add_ellipse' requires a valid grouping variable.",
    call. = FALSE
  )
}

# =============================================================================
# 5. Validate missing values
# =============================================================================

if (anyNA(feature_matrix)) {

  n_missing <- sum(is.na(feature_matrix))

  stop(
    sprintf(
      paste0(
        "The normalized feature matrix contains %d missing values. ",
        "Resolve missing values using metabol_normalize() ",
        "before running metabol_dimred()."
      ),
      n_missing
    ),
    call. = FALSE
  )
}

# =============================================================================
# 6. Remove zero-variance features
# =============================================================================

feature_variance <- apply(feature_matrix, 2, stats::var)

zero_variance_features <- names(feature_variance)[
  !is.finite(feature_variance) | feature_variance == 0
]

if (length(zero_variance_features) > 0) {

  feature_matrix <- feature_matrix[
    ,
    !colnames(feature_matrix) %in% zero_variance_features,
    drop = FALSE
  ]

  if (verbose) {

    message(
      sprintf(
        "%d zero-variance features removed.",
        length(zero_variance_features)
      )
    )
  }
}

if (ncol(feature_matrix) < 2) {

  stop(
    paste0(
      "At least two variable features are required for dimensional ",
      "reduction after removing zero-variance features."
    ),
    call. = FALSE
  )
}

# =============================================================================
# 7. Record matrix dimensions
# =============================================================================

n_samples <- nrow(feature_matrix)
n_features <- ncol(feature_matrix)

sample_ids <- rownames(feature_matrix)
feature_ids <- colnames(feature_matrix)

# =============================================================================
# 8. Run PCA
# =============================================================================

pca_model <- stats::prcomp(
  x = feature_matrix,
  center = TRUE,
  scale. = FALSE
)

# Check effective PCA rank
pca_tolerance <- max(pca_model$sdev) * sqrt(.Machine$double.eps)

n_components_available <- sum(
  pca_model$sdev > pca_tolerance
)

if (n_components_available < 2L) {
  stop(
    paste0(
      "PCA requires at least two non-zero components. ",
      "The normalized data may have insufficient independent variation."
    ),
    call. = FALSE
  )
}

# Retrieve PCA variance
pca_variance <- pca_model$sdev^2

variance_explained <- pca_variance / sum(pca_variance)

cumulative_variance <- cumsum(variance_explained)

# Maximum number of components allowed
max_components <- min(
  pca_max_dims,
  n_components_available
)

# Minimum number of components allowed
min_components <- min(
  pca_min_dims,
  max_components
)

# =============================================================================
# 9. Select PCA dimensions
# =============================================================================

target_components <- which(
  cumulative_variance[seq_len(n_components_available)] >=
    pca_var_threshold
)[1]

if (is.na(target_components)) {
  target_components <- n_components_available
}

if (pca_method == "fixed") {

  n_components <- max_components

} else if (pca_method == "variance") {

  n_components <- min(
    target_components,
    max_components
  )

} else {

  n_components <- max(
    target_components,
    min_components
  )

  n_components <- min(
    n_components,
    max_components
  )
}

# PCA coordinates
pca_coordinates <- pca_model$x[
  , seq_len(n_components),
  drop = FALSE
]

# PCA loadings
pca_loadings <- pca_model$rotation[
  , seq_len(n_components),
  drop = FALSE
]

# =============================================================================
# 10. Calculate PCA summaries
# =============================================================================

pca_scree <- data.frame(
  Component = paste0("PC", seq_len(n_components_available)),
  Variance_explained = variance_explained,
  Cumulative_variance = cumulative_variance,
  stringsAsFactors = FALSE
)

# Top contributing features
top_loadings <- lapply(
  seq_len(n_components),
  function(i) {

    component_loadings <- pca_loadings[, i]

    loading_table <- data.frame(
      Feature = names(component_loadings),
      Loading = as.numeric(component_loadings),
      Absolute_loading = abs(as.numeric(component_loadings)),
      stringsAsFactors = FALSE
    )

    loading_table <- loading_table[
      order(loading_table$Absolute_loading, decreasing = TRUE),
      ,
      drop = FALSE
    ]

    rownames(loading_table) <- NULL

    loading_table
  }
)

names(top_loadings) <- colnames(pca_loadings)

# =============================================================================
# 11. Prepare PCA coordinates
# =============================================================================

pca_plot_data <- data.frame(
  Sample = rownames(pca_coordinates),
  PC1 = pca_coordinates[, 1],
  PC2 = pca_coordinates[, 2],
  stringsAsFactors = FALSE
)

# Add grouping information
if (!is.null(group_col)) {

  group_values <- as.character(metadata[[group_col]])

  group_values[
    is.na(group_values) | trimws(group_values) == ""
  ] <- "Not available"

  group_levels <- unique(group_values)

  pca_plot_data$Group <- factor(
    group_values,
    levels = group_levels
  )
}

# =============================================================================
# 12. Validate group colors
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
        any(names(group_colors) == "") ||
        anyDuplicated(names(group_colors))) {
      stop(
        "Named group_colors must have unique, non-empty group names.",
        call. = FALSE
      )
    }

    if (!setequal(names(group_colors), levels(pca_plot_data$Group))) {
      stop(
        paste0(
          "Named group_colors must correspond exactly to the grouping ",
          "variable levels."
        ),
        call. = FALSE
      )
    }

  } else {

    if (length(group_colors) != nlevels(pca_plot_data$Group)) {
      stop(
        paste0(
          "The number of group_colors must match the number of groups ",
          "when group_colors are provided without names."
        ),
        call. = FALSE
      )
    }

    names(group_colors) <- levels(pca_plot_data$Group)
  }
}

# =============================================================================
# 13. Prepare confidence ellipses
# =============================================================================

ellipse_data <- NULL

if (add_ellipse) {

  group_data <- split(
    pca_plot_data,
    pca_plot_data$Group
  )

  valid_ellipse_groups <- names(
    Filter(
      function(group_df) {

        if (nrow(group_df) < 3L) {
          return(FALSE)
        }

        group_coordinates <- as.matrix(
          group_df[, c("PC1", "PC2"), drop = FALSE]
        )

        centered_coordinates <- sweep(
          group_coordinates,
          2,
          colMeans(group_coordinates),
          "-"
        )

        qr(centered_coordinates)$rank >= 2L
      },
      group_data
    )
  )

  if (length(valid_ellipse_groups) > 0L) {

    ellipse_data <- pca_plot_data[
      pca_plot_data$Group %in% valid_ellipse_groups,
      ,
      drop = FALSE
    ]

  } else if (verbose) {

    message(
      "No groups had sufficient observations and variation for confidence ellipses."
    )
  }
}

# =============================================================================
# 14. Build PCA plot
# =============================================================================

pca_plot <- ggplot2::ggplot(
  pca_plot_data,
  ggplot2::aes(
    x = .data$PC1,
    y = .data$PC2
  )
)

# Add confidence ellipses
if (!is.null(ellipse_data)) {

  pca_plot <- pca_plot +
    ggplot2::stat_ellipse(
      data = ellipse_data,
      ggplot2::aes(
        color = .data$Group,
        fill = .data$Group,
        group = .data$Group
      ),
      type = "norm",
      level = ellipse_level,
      geom = "polygon",
      alpha = 0.12,
      linewidth = 0.7,
      show.legend = FALSE
    )
}

# Add sample points
if (!is.null(group_col)) {

  pca_plot <- pca_plot +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$Group),
      size = point_size,
      alpha = 0.85
    )

} else {

  pca_plot <- pca_plot +
    ggplot2::geom_point(
      size = point_size,
      alpha = 0.85
    )
}

# Custom colors
if (!is.null(group_colors)) {

  pca_plot <- pca_plot +
    ggplot2::scale_color_manual(
      values = group_colors
    )

  if (!is.null(ellipse_data)) {

    pca_plot <- pca_plot +
      ggplot2::scale_fill_manual(
        values = group_colors
      )

  }
}

# Plot labels and theme
pca_plot <- pca_plot +
  ggplot2::labs(
    title = "Principal Component Analysis",
    x = sprintf(
      "PC1 (%.1f%%)",
      variance_explained[1] * 100
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      variance_explained[2] * 100
    ),
    color = group_col
  ) +
  ggplot2::theme_minimal(
    base_size = 12
  ) +
  ggplot2::theme(
    legend.title = ggplot2::element_text(
    )
  )

# =============================================================================
# 15 Display PCA plot
# =============================================================================

if (plot) {
  print(pca_plot)
}

# =============================================================================
# 16. Prepare dimensionality reduction input
# =============================================================================

if (use_pca_preprocessing) {

  reduction_matrix <- pca_coordinates

} else {

  reduction_matrix <- feature_matrix
}

# Preserve sample identifiers
rownames(reduction_matrix) <- sample_ids

# Record preprocessing information
preprocessing_info <- list(
  normalization_method = normalization_method,
  use_pca_preprocessing = use_pca_preprocessing,
  pca_method = pca_method,
  pca_components = n_components,
  removed_zero_variance = zero_variance_features,
  input_dimensions = dim(reduction_matrix),
  seed = seed
)

# =============================================================================
# 17. Prepare ellipse data
# =============================================================================

get_ellipse_data <- function(plot_data) {

  if (!add_ellipse || is.null(group_col)) {
    return(NULL)
  }

  group_data <- split(
    plot_data,
    plot_data$Group
  )

  valid_groups <- names(
    Filter(
      function(group_df) {

        if (nrow(group_df) < 3L) {
          return(FALSE)
        }

        coordinates <- as.matrix(
          group_df[, 2:3, drop = FALSE]
        )

        centered <- sweep(
          coordinates,
          2,
          colMeans(coordinates),
          "-"
        )

        qr(centered)$rank >= 2L
      },
      group_data
    )
  )

  if (length(valid_groups) == 0L) {
    return(NULL)
  }

  plot_data[
    plot_data$Group %in% valid_groups,
    ,
    drop = FALSE
  ]
}

# =============================================================================
# 18. Run UMAP
# =============================================================================

umap_model <- NULL
umap_coordinates <- NULL
umap_plot_data <- NULL
umap_plot <- NULL
umap_neighbors_used <- NULL

if (run_umap) {

  # Validate sample size
  if (n_samples < 3L) {
    stop(
      "UMAP requires at least three samples.",
      call. = FALSE
    )
  }

  # Determine number of neighbors
  if (is.null(n_neighbors)) {

    umap_neighbors_used <- min(15L, n_samples - 1L)

  } else if (n_neighbors >= n_samples) {

    umap_neighbors_used <- n_samples - 1L

    message(
      sprintf(
        paste0(
          "'n_neighbors' was reduced from %d to %d ",
          "because it cannot exceed the number of samples minus one."
        ),
        n_neighbors,
        umap_neighbors_used
      )
    )

  } else {

    umap_neighbors_used <- as.integer(n_neighbors)

  }

  if (umap_neighbors_used < 2L) {
    stop(
      "UMAP requires at least two neighbors.",
      call. = FALSE
    )
  }

  # Configure UMAP
  umap_config <- umap::umap.defaults

  umap_config$n_neighbors <- umap_neighbors_used
  umap_config$n_components <- 2L

  # Set random state
  if (!is.null(seed)) {
    umap_config$random_state <- as.integer(seed)
  }

  # Run UMAP
  umap_model <- .with_seed(
    seed,
    function() {
      umap::umap(
        d = reduction_matrix,
        config = umap_config
      )
    }
  )

  # Extract coordinates
  umap_coordinates <- umap_model$layout

  rownames(umap_coordinates) <- sample_ids

  colnames(umap_coordinates) <- c(
    "UMAP1",
    "UMAP2"
  )

  # Build plotting data
  umap_plot_data <- data.frame(
    Sample = sample_ids,
    UMAP1 = umap_coordinates[, 1],
    UMAP2 = umap_coordinates[, 2],
    stringsAsFactors = FALSE
  )

  if (!is.null(group_col)) {
    umap_plot_data$Group <- pca_plot_data$Group
  }

  # Build UMAP plot
  umap_plot <- ggplot2::ggplot(
    umap_plot_data,
    ggplot2::aes(
      x = .data$UMAP1,
      y = .data$UMAP2
    )
  )

  # Add confidence ellipses
  umap_ellipse_data <- get_ellipse_data(umap_plot_data)

  # Add confidence ellipses
  if (!is.null(umap_ellipse_data)) {

    umap_plot <- umap_plot +
      ggplot2::stat_ellipse(
        data = umap_ellipse_data,
        ggplot2::aes(
          color = .data$Group,
          fill = .data$Group,
          group = .data$Group
        ),
        type = "norm",
        level = ellipse_level,
        geom = "polygon",
        alpha = 0.12,
        linewidth = 0.7,
        show.legend = FALSE
      )
  }

  # Add sample points
  if (!is.null(group_col)) {

    umap_plot <- umap_plot +
      ggplot2::geom_point(
        ggplot2::aes(color = .data$Group),
        size = point_size,
        alpha = 0.85
      )

  } else {

    umap_plot <- umap_plot +
      ggplot2::geom_point(
        size = point_size,
        alpha = 0.85
      )
  }

  # Custom colors
  if (!is.null(group_colors)) {

    umap_plot <- umap_plot +
      ggplot2::scale_color_manual(
        values = group_colors
      )

    if (!is.null(umap_ellipse_data)) {

      umap_plot <- umap_plot +
        ggplot2::scale_fill_manual(
          values = group_colors
        )
    }
  }

  # Plot labels and theme
  umap_plot <- umap_plot +
    ggplot2::labs(
      title = "UMAP",
      x = "UMAP1",
      y = "UMAP2",
      color = group_col
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.title = ggplot2::element_text()
    )

  # Display UMAP
  if (plot) {
    print(umap_plot)
  }
}

# =============================================================================
# 19. Run t-SNE
# =============================================================================

tsne_model <- NULL
tsne_coordinates <- NULL
tsne_plot_data <- NULL
tsne_plot <- NULL
tsne_perplexity_used <- NULL

if (run_tsne) {

  # Validate sample size
  if (n_samples < 4L) {
    stop(
      "t-SNE requires at least four samples.",
      call. = FALSE
    )
  }

  # Determine valid perplexity
  max_perplexity <- (n_samples - 1) / 3

  tsne_perplexity_used <- min(
    tsne_perplexity,
    max_perplexity - 0.001
  )

  if (tsne_perplexity_used <= 0) {
    stop(
      "Unable to determine a valid t-SNE perplexity for this dataset.",
      call. = FALSE
    )
  }

  if (tsne_perplexity_used < tsne_perplexity) {

    message(
      sprintf(
        "t-SNE perplexity adjusted from %.2f to %.2f based on sample size.",
        tsne_perplexity,
        tsne_perplexity_used
      )
    )
  }

  # Run t-SNE
  tsne_model <- .with_seed(
    seed,
    function() {
      Rtsne::Rtsne(
        X = as.matrix(reduction_matrix),
        dims = 2,
        perplexity = tsne_perplexity_used,
        pca = FALSE,
        max_iter = 1000,
        check_duplicates = TRUE,
        verbose = FALSE
      )
    }
  )

  # Extract coordinates
  tsne_coordinates <- tsne_model$Y

  rownames(tsne_coordinates) <- sample_ids

  colnames(tsne_coordinates) <- c(
    "t-SNE1",
    "t-SNE2"
  )

  # Build plotting data
  tsne_plot_data <- data.frame(
    Sample = sample_ids,
    tSNE1 = tsne_coordinates[, 1],
    tSNE2 = tsne_coordinates[, 2],
    stringsAsFactors = FALSE
  )

  if (!is.null(group_col)) {
    tsne_plot_data$Group <- pca_plot_data$Group
  }

  # Build t-SNE plot
  tsne_plot <- ggplot2::ggplot(
    tsne_plot_data,
    ggplot2::aes(
      x = .data$tSNE1,
      y = .data$tSNE2
    )
  )

  # Add confidence ellipses
  tsne_ellipse_data <- get_ellipse_data(tsne_plot_data)

  if (!is.null(tsne_ellipse_data)) {

    tsne_plot <- tsne_plot +
      ggplot2::stat_ellipse(
        data = tsne_ellipse_data,
        ggplot2::aes(
          color = .data$Group,
          fill = .data$Group,
          group = .data$Group
        ),
        type = "norm",
        level = ellipse_level,
        geom = "polygon",
        alpha = 0.12,
        linewidth = 0.7,
        show.legend = FALSE
      )
  }

  if (!is.null(group_col)) {

    tsne_plot <- tsne_plot +
      ggplot2::geom_point(
        ggplot2::aes(color = .data$Group),
        size = point_size,
        alpha = 0.85
      )

  } else {

    tsne_plot <- tsne_plot +
      ggplot2::geom_point(
        size = point_size,
        alpha = 0.85
      )
  }

  # Custom colors
  if (!is.null(group_colors)) {

    tsne_plot <- tsne_plot +
      ggplot2::scale_color_manual(
        values = group_colors
      )

    if (!is.null(tsne_ellipse_data)) {

      tsne_plot <- tsne_plot +
        ggplot2::scale_fill_manual(
          values = group_colors
        )
    }
  }

  # Plot labels and theme
  tsne_plot <- tsne_plot +
    ggplot2::labs(
      title = "t-SNE",
      x = "t-SNE1",
      y = "t-SNE2",
      color = group_col
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.title = ggplot2::element_text(
      )
    )

  # Display t-sne
  if (plot) {
    print(tsne_plot)
  }
}

# =============================================================================
# 20. Organize dimensionality reduction results
# =============================================================================

dimred_summary <- list(
  n_samples = n_samples,
  n_features = n_features,
  n_components = n_components,
  normalization_method = normalization_method,
  group_col = group_col,
  methods = c(
    "PCA",
    if (run_umap) "UMAP",
    if (run_tsne) "t-SNE"
  )
)

# PCA results
pca_results <- list(
  model = pca_model,
  variance_explained = variance_explained,
  cumulative_variance = cumulative_variance,
  scree = pca_scree,
  loadings = pca_loadings,
  top_loadings = top_loadings,
  coordinates = pca_coordinates
)

# UMAP results
umap_results <- NULL

if (run_umap) {

  umap_results <- list(
    model = umap_model,
    coordinates = umap_coordinates,
    parameters = list(
      n_neighbors = umap_neighbors_used,
      n_components = 2L,
      input_dimensions = ncol(reduction_matrix),
      seed = seed
    )
  )
}

# t-SNE results
tsne_results <- NULL

if (run_tsne) {

  tsne_results <- list(
    model = tsne_model,
    coordinates = tsne_coordinates,
    parameters = list(
      dimensions = 2L,
      perplexity = tsne_perplexity_used,
      pca = FALSE,
      max_iter = 1000L,
      seed = seed
    )
  )
}

# =============================================================================
# 21. Organize plots
# =============================================================================

dimred_plots <- list(
  PCA = pca_plot,
  UMAP = umap_plot,
  tSNE = tsne_plot
)

# =============================================================================
# 22. Build dimensionality reduction object
# =============================================================================

obj <- list(
  timestamp = Sys.time(),
  summary = dimred_summary,
  preprocessing = preprocessing_info,
  PCA = pca_results,
  UMAP = umap_results,
  tSNE = tsne_results,
  plots = dimred_plots
)

class(obj) <- "metabol_dimred"

# =============================================================================
# 23. Attach results to project
# =============================================================================

proj <- .attach_to_project(
  proj = proj,
  obj = obj,
  slot = "analyses",
  subtype = "dimred"
)

# =============================================================================
# 24. Print summary
# =============================================================================

if (verbose) {

  .print_header("Dimensionality Reduction")

  # ===============================================
  # 24.1. Analysis summary
  # ===============================================

  .print_block("Analysis Summary", function() {

    cat("Samples:                    ", n_samples, "\n")
    cat("Features:                   ", n_features, "\n")
    cat("Normalization:              ", normalization_method, "\n")
    cat("PCA components:             ", n_components, "\n")
    cat(
      "Cumulative variance:        ",
      sprintf("%.1f%%", cumulative_variance[n_components] * 100),
      "\n"
    )

  })

  # ===============================================
  # 24.2. Methods performed
  # ===============================================

  .print_block("Methods Performed", function() {

    cat("PCA\n")

    if (run_umap) {
      cat(
        "UMAP  (n_neighbors = ",
        umap_neighbors_used,
        ")\n",
        sep = ""
      )
    }

    if (run_tsne) {
      cat(
        "t-SNE (perplexity = ",
        sprintf("%.2f", tsne_perplexity_used),
        ")\n",
        sep = ""
      )
    }
  })

  # ===============================================
  # 24.3. Preprocessing
  # ===============================================

  if (length(zero_variance_features) > 0L) {

    .print_block("Preprocessing", function() {

      cat(
        "Zero-variance features removed: ",
        length(zero_variance_features),
        "\n"
      )

    })
  }

  # ===============================================
  # 24.4. Grouping
  # ===============================================

  if (!is.null(group_col)) {

    .print_block("Grouping", function() {

      cat("Grouping variable:         ", group_col, "\n")
      cat("Groups:                    ", nlevels(pca_plot_data$Group), "\n")

    })
  }
}

# =============================================================================
# 25. Return updated project
# =============================================================================

invisible(proj)

}
