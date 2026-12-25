#' Differential Abundance Analysis
#'
#' Performs differential abundance analysis on normalized metabolomics
#' data using linear models and empirical Bayes moderation from the
#' \pkg{limma} package.
#'
#' The function compares explicitly defined experimental groups and
#' estimates log2 fold changes for each feature. Optional batch
#' adjustment can be included in the design matrix.
#'
#' Differential analysis requires data normalized using
#' \code{metabol_normalize(method = "log2")}.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data.
#'
#' @param contrast A character vector of length two defining a single
#' comparison, or a list of character vectors defining multiple
#' comparisons. Each pair must contain the test group first and the
#' reference group second. For example,
#' \code{c("Treatment", "Control")}.
#'
#' @param group_col Optional character string specifying the metadata
#' column containing experimental group assignments. If \code{NULL},
#' the grouping variable defined during project preparation is used.
#'
#' @param batch_col Optional character string specifying a metadata
#' column containing batch information. When provided, batch is
#' included as an adjustment factor in the linear model.
#'
#' @param adjust_method Character string specifying the multiple testing
#' correction method. Must be one of the methods available in
#' \code{\link[stats]{p.adjust.methods}}. Defaults to \code{"BH"}.
#'
#' @param alpha Numeric significance threshold used to classify
#' statistically significant features in the summary and diagnostic
#' plot. Must be between 0 and 1. Defaults to \code{0.05}.
#'
#' @param store_model Logical. If \code{TRUE}, stores the complete
#' empirical Bayes model fitted by \pkg{limma} in the returned
#' comparison object. If \code{FALSE}, only the model design,
#' contrast matrix and residual degrees of freedom are retained.
#' Defaults to \code{FALSE}.
#'
#' @param plot Logical. If \code{TRUE}, displays the differential
#' abundance diagnostic plot. The plot is stored in the comparison
#' object regardless of this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the
#' differential analysis to the console. Defaults to \code{TRUE}.
#'
#' @details
#' The analysis uses feature-wise linear models fitted with
#' \code{\link[limma]{lmFit}}, followed by contrast estimation with
#' \code{\link[limma]{contrasts.fit}} and empirical Bayes moderation
#' with \code{\link[limma]{eBayes}}.
#'
#' The input feature matrix must contain complete numerical data.
#' Missing values are not imputed by this function and must be addressed
#' during preprocessing, when appropriate.
#'
#' Features with zero or invalid variance are excluded from model
#' fitting. The number of excluded features is reported in the analysis
#' summary.
#'
#' Multiple testing correction is performed independently for each
#' contrast. The \code{alpha} parameter is used to identify significant
#' features in the summary and does not modify model fitting or
#' p-value adjustment.
#'
#' The resulting \code{log2FC} values represent the estimated difference
#' in log2 abundance between the test and reference groups. Positive
#' values indicate higher abundance in the test group, whereas negative
#' values indicate lower abundance.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' Returns an object of class
#' \code{metabol_compare}, containing:
#' \describe{
#'  \item{summary}{General analysis overview and summary statistics
#'  for each contrast.}
#'  \item{results}{Feature-level differential abundance results,
#'  including log2 fold changes, test statistics, p-values and
#'  adjusted p-values.}
#'  \item{model}{Model information, including the design matrix,
#'  contrast matrix, residual degrees of freedom and, optionally,
#'  the complete fitted model.}
#'  \item{processing_info}{Information about the analysis parameters
#'  and processing configuration.}
#'  \item{excluded_features}{Identifiers of features excluded from
#'  model fitting.}
#'  \item{plots}{Diagnostic plots generated during the analysis.}
#' }
#'
#' @examples
#' \dontrun{
#' # Perform differential abundance analysis
#' my_project <- metabol_compare(
#'   project = my_project,
#'   contrast = c("Treatment", "Control")
#' )
#'
#' # Adjust for batch effects
#' my_project <- metabol_compare(
#'   project = my_project,
#'   contrast = c("Treatment", "Control"),
#'   batch_col = "Batch"
#' )
#'
#' # Perform multiple comparisons
#' my_project <- metabol_compare(
#'   project = my_project,
#'   contrast = list(
#'     c("Treatment", "Control"),
#'     c("Dose_High", "Dose_Low")
#' )
#' )
#'
#' # Generate and store results without displaying plots
#' my_project <- metabol_compare(
#'   project = my_project,
#'   contrast = c("Treatment", "Control"),
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#'
#' # Return results directly without modifying the project
#' my_project <- metabol_compare(
#'   project = my_project,
#'   contrast = c("Treatment", "Control")
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_qc}}
#'
#' @export

metabol_compare <- function(
    project,
    contrast = NULL,
    group_col = NULL,
    batch_col = NULL,
    adjust_method = "BH",
    alpha = 0.05,
    store_model = FALSE,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("ggplot2")
.check_dependencies("limma", bioc = TRUE)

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
  store_model = store_model,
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

# Adjustment method
if (!is.character(adjust_method) ||
    length(adjust_method) != 1L ||
    is.na(adjust_method) ||
    !adjust_method %in% stats::p.adjust.methods) {

  stop(
    paste0(
      "'adjust_method' must be one of: ",
      paste(stats::p.adjust.methods, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

# Significance threshold
if (!is.numeric(alpha) ||
    length(alpha) != 1L ||
    is.na(alpha) ||
    !is.finite(alpha) ||
    alpha <= 0 ||
    alpha >= 1) {

  stop(
    "'alpha' must be a single numeric value between 0 and 1.",
    call. = FALSE
  )
}

# Optional metadata columns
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

if (!is.null(batch_col) &&
    (!is.character(batch_col) ||
     length(batch_col) != 1L ||
     is.na(batch_col) ||
     trimws(batch_col) == "")) {

  stop(
    "'batch_col' must be a single non-empty column name or NULL.",
    call. = FALSE
  )
}

# =============================================================================
# 3. Access normalized data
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

# Retrieve normalization information
normalization_method <- normalized_data$normalization_info$method

# Validate normalization method
if (is.null(normalization_method) ||
    !is.character(normalization_method) ||
    length(normalization_method) != 1L ||
    is.na(normalization_method)) {

  stop(
    paste0(
      "Could not identify the normalization method used to generate ",
      "'normalized_data'. Please check 'normalization_info$method'."
    ),
    call. = FALSE
  )
}

if (!identical(normalization_method, "log2")) {
  stop(
    paste0(
      "Differential analysis requires data normalized with ",
      "method = 'log2'. Current method: '",
      normalization_method,
      "'. Please run metabol_normalize(method = 'log2') ",
      "before metabol_compare()."
    ),
    call. = FALSE
  )
}

# =============================================================================
# 4. Validate and prepare data
# =============================================================================

# ===============================================
# 4.1. Validate normalized feature matrix
# ===============================================

# Matrix structure
if (!is.matrix(norm_matrix) || !is.numeric(norm_matrix)) {
  stop(
    "'feature_matrix' must be a numeric matrix.",
    call. = FALSE
  )
}

if (nrow(norm_matrix) < 4L) {
  stop(
    "At least four samples are required for differential analysis.",
    call. = FALSE
  )
}

if (ncol(norm_matrix) < 1L) {
  stop(
    "At least one feature is required for differential analysis.",
    call. = FALSE
  )
}

# Sample identifiers
if (is.null(rownames(norm_matrix)) ||
    anyNA(rownames(norm_matrix)) ||
    any(trimws(rownames(norm_matrix)) == "") ||
    anyDuplicated(rownames(norm_matrix))) {

  stop(
    paste0(
      "The normalized feature matrix must have valid, ",
      "unique sample identifiers as rownames."
    ),
    call. = FALSE
  )
}

# Feature identifiers
if (is.null(colnames(norm_matrix)) ||
    anyNA(colnames(norm_matrix)) ||
    any(trimws(colnames(norm_matrix)) == "") ||
    anyDuplicated(colnames(norm_matrix))) {

  stop(
    paste0(
      "The normalized feature matrix must have valid, ",
      "unique feature identifiers as colnames."
    ),
    call. = FALSE
  )
}

# Invalid numerical values
if (any(is.nan(norm_matrix)) || any(is.infinite(norm_matrix))) {
  stop(
    paste0(
      "The normalized feature matrix contains NaN or infinite values. ",
      "Please check the preprocessing results."
    ),
    call. = FALSE
  )
}


# Missing values
n_missing <- sum(is.na(norm_matrix))

if (n_missing > 0L) {

  missing_by_feature <- sum(
    colSums(is.na(norm_matrix)) > 0L
  )

  missing_by_sample <- sum(
    rowSums(is.na(norm_matrix)) > 0L
  )

  stop(
    paste0(
      "The normalized feature matrix contains ",
      format(n_missing, big.mark = ","),
      " missing values across ",
      missing_by_feature,
      " features and ",
      missing_by_sample,
      " samples.\n\n",
      "Differential analysis requires a complete feature matrix. ",
      "Please inspect the missing values and, if appropriate, ",
      "run metabol_normalize() with a suitable imputation method ",
      "before calling metabol_compare()."
    ),
    call. = FALSE
  )
}

# Preserve identifiers
sample_ids <- rownames(norm_matrix)
feature_ids <- colnames(norm_matrix)

# ===============================================
# 4.2. Validate and align metadata
# ===============================================

if (is.null(metadata) || !is.data.frame(metadata)) {
  stop(
    "A valid metadata data.frame is required for differential analysis.",
    call. = FALSE
  )
}

# Validate sample column
if (is.null(sample_col) ||
    !is.character(sample_col) ||
    length(sample_col) != 1L ||
    is.na(sample_col) ||
    !sample_col %in% colnames(metadata)) {

  stop(
    paste0(
      "A valid 'sample_col' must be defined in metadata ",
      "to identify samples."
    ),
    call. = FALSE
  )
}

# Validate metadata sample identifiers
metadata_ids <- as.character(metadata[[sample_col]])

if (anyNA(metadata_ids) ||
    any(trimws(metadata_ids) == "") ||
    anyDuplicated(metadata_ids)) {

  stop(
    paste0(
      "Metadata sample identifiers must be non-missing, ",
      "non-empty and unique."
    ),
    call. = FALSE
  )
}

# Check correspondence between matrix and metadata
if (!setequal(sample_ids, metadata_ids)) {
  stop(
    paste0(
      "Sample identifiers in the normalized matrix and metadata ",
      "do not match. Please check missing or extra samples."
    ),
    call. = FALSE
  )
}

# Align metadata to matrix sample order
metadata <- metadata[
  match(sample_ids, metadata_ids),
  ,
  drop = FALSE
]

rownames(metadata) <- sample_ids

# ===============================================
# 4.3. Validate grouping variable
# ===============================================

if (is.null(group_col) ||
    !is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    !group_col %in% colnames(metadata)) {

  stop(
    paste0(
      "A valid 'group_col' must be defined in metadata ",
      "to identify experimental groups."
    ),
    call. = FALSE
  )
}

group_vector <- as.character(metadata[[group_col]])

if (anyNA(group_vector) || any(trimws(group_vector) == "")) {
  stop(
    paste0(
      "The grouping variable contains missing or empty values. ",
      "Please resolve these before differential analysis."
    ),
    call. = FALSE
  )
}

group_levels <- if (is.factor(metadata[[group_col]])) {
  levels(droplevels(metadata[[group_col]]))
} else {
  unique(group_vector)
}

if (length(group_levels) < 2L) {
  stop(
    "At least two experimental groups are required.",
    call. = FALSE
  )
}

# ===============================================
# 4.4. Validate contrasts
# ===============================================

if (is.null(contrast)) {
  stop(
    paste0(
      "'contrast' must be explicitly defined. ",
      "Use c('Test', 'Reference') or a list of such pairs."
    ),
    call. = FALSE
  )
}

# Convert a single contrast to a list
if (is.character(contrast) && length(contrast) == 2L) {
  contrast_list <- list(contrast)
} else if (is.list(contrast) && length(contrast) > 0L) {
  contrast_list <- contrast
} else {
  stop(
    paste0(
      "'contrast' must be a character vector of length two ",
      "or a list containing character vectors of length two."
    ),
    call. = FALSE
  )
}

# Validate each contrast
valid_contrasts <- vapply(
  contrast_list,
  function(x) {
    is.character(x) &&
      length(x) == 2L &&
      !anyNA(x) &&
      all(trimws(x) != "") &&
      x[1] != x[2]
  },
  logical(1)
)

if (!all(valid_contrasts)) {
  stop(
    paste0(
      "Each contrast must contain exactly two distinct, ",
      "non-empty group names: test and reference."
    ),
    call. = FALSE
  )
}

# Check that all contrast groups exist
contrast_groups <- unique(unlist(contrast_list))

unknown_groups <- setdiff(contrast_groups, group_levels)

if (length(unknown_groups) > 0L) {
  stop(
    paste0(
      "The following contrast groups were not found in '",
      group_col,
      "': ",
      paste(unknown_groups, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

# Check minimum replication for each contrast
for (i in seq_along(contrast_list)) {

  current_groups <- contrast_list[[i]]

  group_counts <- table(
    factor(
      group_vector,
      levels = current_groups
    )
  )

  if (any(group_counts < 2L)) {
    stop(
      paste0(
        "Each group in a contrast must contain at least two samples. ",
        "Insufficient replication in contrast: ",
        paste(current_groups, collapse = " vs "),
        "."
      ),
      call. = FALSE
    )
  }
}

# Generate contrast names
contrast_names <- vapply(
  contrast_list,
  function(x) {
    paste0(x[1], "_vs_", x[2])
  },
  character(1)
)

if (anyDuplicated(contrast_names)) {
  stop(
    "Contrast names must be unique.",
    call. = FALSE
  )
}

names(contrast_list) <- contrast_names

# ===============================================
# 4.5. Validate optional batch variable
# ===============================================

if (!is.null(batch_col)) {

  if (!batch_col %in% colnames(metadata)) {
    stop(
      paste0(
        "Column '",
        batch_col,
        "' was not found in metadata."
      ),
      call. = FALSE
    )
  }

  batch_vector <- metadata[[batch_col]]

  if (anyNA(batch_vector) ||
      any(trimws(as.character(batch_vector)) == "")) {

    stop(
      paste0(
        "The batch variable contains missing or empty values. ",
        "Please resolve these before differential analysis."
      ),
      call. = FALSE
    )
  }

  batch_vector <- droplevels(as.factor(batch_vector))

  if (nlevels(batch_vector) < 2L) {
    stop(
      "The batch variable must contain at least two levels.",
      call. = FALSE
    )
  }
}

# ===============================================
# 4.6. Prepare design matrix
# ===============================================

# Create syntactically valid internal group labels
safe_group_levels <- make.unique(
  make.names(group_levels)
)

group_map <- stats::setNames(
  safe_group_levels,
  group_levels
)

# Prepare design data
design_data <- data.frame(
  .group = factor(
    group_vector,
    levels = group_levels,
    labels = safe_group_levels
  )
)

# Add batch variable when requested
if (!is.null(batch_col)) {
  design_data$.batch <- batch_vector
}

# Build design matrix
if (is.null(batch_col)) {

  design <- stats::model.matrix(
    ~ 0 + .group,
    data = design_data
  )

} else {

  design <- stats::model.matrix(
    ~ 0 + .group + .batch,
    data = design_data
  )

}

# Validate design matrix rank
if (qr(design)$rank < ncol(design)) {
  stop(
    paste0(
      "The design matrix is not full rank. ",
      "This may indicate confounding between group and batch, ",
      "or redundant model terms."
    ),
    call. = FALSE
  )
}

# Check residual degrees of freedom
residual_df <- nrow(design) - qr(design)$rank

if (residual_df < 1L) {
  stop(
    "The design matrix has no residual degrees of freedom.",
    call. = FALSE
  )
}

# ===============================================
# 4.7. Build contrast matrix
# ===============================================

contrast_matrix <- matrix(
  0,
  nrow = ncol(design),
  ncol = length(contrast_list),
  dimnames = list(
    colnames(design),
    contrast_names
  )
)

for (i in seq_along(contrast_list)) {

  current_contrast <- contrast_list[[i]]

  test_label <- unname(
    group_map[current_contrast[1]]
  )

  reference_label <- unname(
    group_map[current_contrast[2]]
  )

  test_coefficient <- paste0(".group", test_label)
  reference_coefficient <- paste0(".group", reference_label)

  if (!all(c(test_coefficient, reference_coefficient) %in%
           colnames(design))) {

    stop(
      paste0(
        "Could not identify the design coefficients for contrast '",
        contrast_names[i],
        "'."
      ),
      call. = FALSE
    )
  }

  contrast_matrix[
    test_coefficient,
    i
  ] <- 1

  contrast_matrix[
    reference_coefficient,
    i
  ] <- -1
}

# =============================================================================
# 5. Fit differential models
# =============================================================================

# ===============================================
# 5.1. Identify features with zero variance
# ===============================================

feature_variance <- apply(
  norm_matrix,
  2,
  stats::var
)

valid_features <- is.finite(feature_variance) &
  feature_variance > 0

n_excluded_features <- sum(!valid_features)

if (!any(valid_features)) {
  stop(
    "All features have zero or invalid variance. Differential analysis cannot proceed.",
    call. = FALSE
  )
}

if (n_excluded_features > 0L) {
  warning(
    paste0(
      n_excluded_features,
      " feature(s) with zero or invalid variance were excluded ",
      "from differential analysis."
    ),
    call. = FALSE
  )
}

# Keep only features suitable for modeling
model_matrix <- norm_matrix[
  ,
  valid_features,
  drop = FALSE
]

# ===============================================
# 5.2. Fit linear models
# ===============================================

# Ensure design rows match sample identifiers
rownames(design) <- sample_ids

# Fit feature-wise linear models
fit <- limma::lmFit(
  t(model_matrix),
  design
)

# Apply contrasts
fit_contrasts <- limma::contrasts.fit(
  fit,
  contrast_matrix
)

# Empirical Bayes moderation
fit_ebayes <- limma::eBayes(
  fit_contrasts
)

# ===============================================
# 5.3. Extract results for each contrast
# ===============================================

results_list <- vector(
  "list",
  length(contrast_list)
)

names(results_list) <- contrast_names

for (i in seq_along(contrast_list)) {

  current_results <- limma::topTable(
    fit_ebayes,
    coef = i,
    number = Inf,
    sort.by = "none",
    adjust.method = adjust_method
  )

  results_list[[i]] <- data.frame(
    Feature = rownames(current_results),
    contrast = contrast_names[i],
    log2FC = current_results$logFC,
    AveExpr = current_results$AveExpr,
    t = current_results$t,
    pvalue = current_results$P.Value,
    padj = current_results$adj.P.Val,
    log_odds = current_results$B,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

# Combine all contrast results
comparison_results <- do.call(
  rbind,
  results_list
)

rownames(comparison_results) <- NULL

# =============================================================================
# 6. Summarize comparison results
# =============================================================================

comparison_summary <- do.call(
  rbind,
  lapply(
    split(comparison_results, comparison_results$contrast),
    function(current_results) {

      significant <- (
        !is.na(current_results$padj) &
          current_results$padj < alpha
      )

      data.frame(
        contrast = unique(current_results$contrast),
        n_features = nrow(current_results),
        n_significant = sum(significant),
        n_increased = sum(
          significant & current_results$log2FC > 0
        ),
        n_decreased = sum(
          significant & current_results$log2FC < 0
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)

rownames(comparison_summary) <- NULL

# =============================================================================
# 7. Generate diagnostic plot
# =============================================================================

# ===============================================
# 7.1. Prepare plotting data
# ===============================================

plot_data <- comparison_results

plot_data$neg_log10_padj <- -log10(
  pmax(
    plot_data$padj,
    .Machine$double.xmin
  )
)

plot_data <- plot_data[
  is.finite(plot_data$log2FC) &
    is.finite(plot_data$neg_log10_padj),
  ,
  drop = FALSE
]

# ===============================================
# 7.2. Build diagnostic plot
# ===============================================

p_diagnostic <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = .data$log2FC,
    y = .data$neg_log10_padj
  )
) +
  ggplot2::geom_point(
    alpha = 0.7,
    size = 2
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(alpha),
    linetype = "dashed"
  ) +
  ggplot2::facet_wrap(
    ~contrast,
    scales = "free_y"
  ) +
  ggplot2::labs(
    title = "Differential abundance overview",
    x = "log2 fold change",
    y = "-log10 adjusted p-value"
  ) +
  ggplot2::theme_bw()

# ===============================================
# 7.3. Print diagnostic plot
# ===============================================

if (plot) {
  print(p_diagnostic)
}

# =============================================================================
# 8. Build metabol_compare object
# =============================================================================

# ===============================================
# 8.1. General summary
# ===============================================

comparison_overview <- list(
  n_samples = nrow(norm_matrix),
  n_groups = length(group_levels),
  n_features_input = ncol(norm_matrix),
  n_features_tested = sum(valid_features),
  n_features_excluded = sum(!valid_features),
  n_contrasts = length(contrast_names),
  normalization_method = normalization_method
)

# ===============================================
# 8.2. Model information
# ===============================================

comparison_model <- list(
  method = "limma",
  design = design,
  contrast_matrix = contrast_matrix,
  residual_df = residual_df,
  fit = if (store_model) {
    fit_ebayes
  } else {
    NULL
  }
)

# ===============================================
# 8.3. Processing information
# ===============================================

processing_info <- list(
  group_col = group_col,
  batch_col = batch_col,
  group_levels = group_levels,
  contrast = contrast_names,
  adjust_method = adjust_method,
  alpha = alpha,
  store_model = store_model
)

# ===============================================
# 8.4. Build final object
# ===============================================

obj <- list(
  timestamp = Sys.time(),
  summary = list(
    overview = comparison_overview,
    by_contrast = comparison_summary
  ),
  results = comparison_results,
  model = comparison_model,
  processing_info = processing_info,
  excluded_features = feature_ids[!valid_features],
  plots = list(
    diagnostic = p_diagnostic
  )
)

class(obj) <- "metabol_compare"

# =============================================================================
# 9. Attach to project
# =============================================================================

  proj <- .attach_to_project(
    proj,
    obj,
    slot = "analyses",
    subtype = "comparison"
  )

# =============================================================================
# 10. Console return
# =============================================================================

if (verbose) {

  .print_header("Metabolomics differential comparison")

  # ===============================================
  # 10.1. Prepare console metrics
  # ===============================================

  format_number <- function(x, digits = 3L) {

    if (length(x) != 1L || !is.finite(x)) {
      return("NA")
    }

    formatC(x, format = "f", digits = digits)
  }

  # ===============================================
  # 10.2. Project overview
  # ===============================================

  .print_block("Project overview", function() {

    cat(
      "Samples:                         ",
      comparison_overview$n_samples,
      "\n",
      sep = ""
    )

    cat(
      "Groups:                          ",
      comparison_overview$n_groups,
      "\n",
      sep = ""
    )

    cat(
      "Features (input):                ",
      comparison_overview$n_features_input,
      "\n",
      sep = ""
    )

    cat(
      "Features tested:                 ",
      comparison_overview$n_features_tested,
      "\n",
      sep = ""
    )

    cat(
      "Features excluded:               ",
      comparison_overview$n_features_excluded,
      "\n",
      sep = ""
    )

    cat(
      "Contrasts:                       ",
      comparison_overview$n_contrasts,
      "\n",
      sep = ""
    )
  })

  # ===============================================
  # 10.3. Differential abundance
  # ===============================================

  .print_block("Differential abundance", function() {

    if (length(contrast_list) == 1L) {

      cat(
        sprintf(
          "%-33s%s\n",
          "Test group:",
          contrast_list[[1]][1]
        )
      )

      cat(
        sprintf(
          "%-33s%s\n",
          "Reference group:",
          contrast_list[[1]][2]
        )
      )

    cat(
      "Significance threshold (alpha):  ",
      format_number(alpha),
      "\n",
      sep = ""
    )

    cat(
      "Multiple testing correction:     ",
      adjust_method,
      "\n",
      sep = ""
    )

      cat("\n")
    }

    print(
      comparison_summary,
      row.names = FALSE
    )
  })

  # ===============================================
  # 10.4. Model information
  # ===============================================

  .print_block("Model information", function() {

    cat(
      "Method:                          ",
      comparison_model$method,
      "\n",
      sep = ""
    )

    cat(
      "Normalization:                   ",
      normalization_method,
      "\n",
      sep = ""
    )

    cat(
      "Batch correction:                ",
      if (is.null(batch_col)) "Not included" else batch_col,
      "\n",
      sep = ""
    )

    cat(
      "Model stored:                    ",
      if (store_model) "Yes" else "No",
      "\n",
      sep = ""
    )

    cat(
      "Residual degrees of freedom:     ",
      comparison_model$residual_df,
      "\n",
      sep = ""
    )
  })
}

# =============================================================================
# 11. Return
# =============================================================================

return(invisible(proj))

return(obj)

}
