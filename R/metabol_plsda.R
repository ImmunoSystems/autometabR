#' Partial Least Squares Discriminant Analysis of Metabolomics Data
#'
#' Performs supervised classification of metabolomics data using partial
#' least squares discriminant analysis (PLS-DA).
#'
#' The function uses the PLS-DA implementation from \code{mixOmics} to
#' identify multivariate patterns associated with predefined experimental
#' groups. Model performance is assessed through stratified training/test
#' partitioning and repeated cross-validation, with an independent test set
#' reserved for final evaluation.
#'
#' Classification metrics, optional permutation testing and variable
#' importance in projection (VIP) scores are provided to characterize model
#' performance and the contribution of metabolite features.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data generated using \code{metabol_normalize()}.
#'
#' @param group_col Optional character string specifying the grouping variable
#' used for classification. If \code{NULL}, the grouping variable stored in
#' the normalized data is used. At least two distinct groups are required.
#'
#' @param ncomp Positive integer specifying the number of PLS-DA components.
#' Defaults to \code{2}.
#'
#' @param train_fraction Numeric value between 0 and 1 specifying the
#' proportion of samples assigned to the training set within each group.
#' Remaining samples are reserved for independent testing. Partitioning is
#' stratified by group. Defaults to \code{0.7}.
#'
#' @param n_folds Integer greater than or equal to 2 specifying the number of
#' folds used in repeated stratified cross-validation. Each group must contain
#' sufficient training samples to support the requested number of folds.
#' Defaults to \code{5}.
#'
#' @param n_repeats Positive integer specifying the number of cross-validation
#' repetitions. Defaults to \code{10}.
#'
#' @param n_permutations Non-negative integer specifying the number of label
#' permutations used in the permutation test. If \code{NULL}, permutation testing
#' is disabled. Defaults to \code{NULL}.
#'
#' @param scale Logical. If \code{TRUE}, features are additionally scaled
#' during PLS-DA model fitting according to the \code{mixOmics} implementation.
#' If \code{FALSE}, feature values retain their scales after preprocessing.
#' Defaults to \code{TRUE}.
#'
#' @param group_colors Optional character vector specifying the colors used
#' to represent experimental groups in the plots. Can be unnamed, with one
#' color per group in factor-level order, or named using the grouping variable
#' levels. If \code{NULL}, default ggplot2 colors are used.
#'
#' @param seed Optional non-negative integer specifying the random seed used
#' for data partitioning, cross-validation and permutation procedures.
#' If \code{NULL}, the current random number generator state is used without
#' explicitly setting a seed. The original RNG state is preserved after
#' execution. Defaults to \code{NULL}.
#'
#' @param plot Logical. If \code{TRUE}, generates the PLS-DA score plot,
#' independent test confusion matrix, cross-validation performance plot and,
#' when applicable, permutation distribution. Individual plots and the
#' combined evaluation panel are stored in the analysis object.
#' Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints an analysis summary,
#' including dataset dimensions, partitioning, classification performance
#' and permutation results when available. Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves normalized data from the \code{metabol_project}
#' object. The feature matrix must contain numeric values, with samples in
#' rows and metabolite features in columns, and cannot contain missing or
#' infinite values. A valid grouping variable with at least two groups and
#' non-missing assignments is required. Features with zero or non-finite
#' variance are removed before model fitting and independently checked within
#' cross-validation training folds.
#'
#' \strong{Model fitting and evaluation}
#'
#' The PLS-DA model is fitted using the training set, with the number of
#' latent components controlled by \code{ncomp}. The \code{scale} argument
#' determines whether additional feature scaling is applied during model
#' fitting; therefore, the preprocessing and normalization strategy should
#' be considered when interpreting the results.
#'
#' Samples are assigned to training and independent test sets using stratified
#' sampling. Repeated stratified cross-validation is performed exclusively
#' within the training set, with performance summarized across repetitions
#' using the mean and standard deviation of accuracy, balanced accuracy,
#' balanced error rate (BER) and macro-averaged F1-score.
#'
#' The independent test set is not involved in model fitting or
#' cross-validation and is reserved for final performance evaluation.
#' Classification metrics, group-specific results and a confusion matrix
#' are calculated from its predictions. Each group must provide sufficient
#' observations for the requested number of training folds and at least one
#' independent test sample.
#'
#' \strong{Permutation testing}
#'
#' When \code{n_permutations > 0}, group labels are randomly permuted in the
#' training set, and repeated stratified cross-validation is performed for
#' each permuted dataset. Empirical p-values are calculated by comparing the
#' observed cross-validation metrics with their respective permutation
#' distributions. Upper-tail probabilities are used for metrics where higher
#' values indicate better performance, whereas the lower tail is used for
#' BER.
#'
#' This procedure evaluates whether the observed cross-validation performance
#' exceeds that expected under randomly permuted training labels. It does not
#' replace independent test evaluation or establish the biological relevance
#' of selected features.
#'
#' \strong{Variable importance and visualization}
#'
#' Variable importance in projection (VIP) scores are calculated from the
#' final fitted model using \code{mixOmics::vip()}. Scores are provided for
#' each retained component and stored as both a feature-by-component matrix
#' and a long-format table. A VIP score of approximately 1 is commonly used
#' as a descriptive reference for relative feature importance, but VIP scores
#' are not measures of statistical significance or independent evidence of
#' biomarker relevance.
#'
#' When \code{plot = TRUE}, the function generates score, confusion matrix,
#' cross-validation and optional permutation plots. The score plot provides
#' an exploratory representation of group separation, which alone should not
#' be interpreted as evidence of predictive performance.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly, with PLS-DA
#' results stored under the \code{"plsda"} analysis subtype as an object of
#' class \code{metabol_plsda}, containing:
#' \describe{
#'  \item{model}{The fitted PLS-DA model generated using
#'  \code{mixOmics::plsda()}.}
#'  \item{model_info}{Information describing the fitted model.}
#'  \item{performance}{Classification results, including cross-validation
#'  metrics, pooled predictions, confusion matrices and independent test
#'  evaluation.}
#'  \item{permutation}{Permutation test results, including empirical
#'  p-values and null distributions. Returns \code{NULL} when permutation
#'  testing is disabled.}
#'  \item{vip}{Variable importance results, including feature-by-component
#'  scores and a long-format table.}
#'  \item{processing_info}{Analysis configuration, including grouping
#'  variable, normalization method, data partitioning, retained dimensions,
#'  removed features and model parameters.}
#'  \item{plots}{Named list of generated plots, including the score plot,
#'  independent test confusion matrix, cross-validation performance plot,
#'  optional permutation plot and combined evaluation panel. Empty when
#'  \code{plot = FALSE}.}
#' }
#'
#' @examples
#' \dontrun{
#' # Fit a PLS-DA model using default settings
#' my_project <- metabol_plsda(
#'   project = my_project)
#'
#' # Customize model complexity and cross-validation
#' my_project <- metabol_plsda(
#'   project = my_project,
#'   ncomp = 3,
#'   n_folds = 5,
#'   n_repeats = 20
#' )
#'
#' # Adjust the training/test partition and enable permutation testing
#' my_project <- metabol_plsda(
#'   project = my_project,
#'   train_fraction = 0.8,
#'   n_permutations = 100
#' )
#'
#' # Customize group colors and disable additional scaling
#' my_project <- metabol_plsda(
#'   project = my_project,
#'   scale = FALSE,
#'   group_colors = c(
#'     "Control" = "#3B4CC0",
#'     "Treatment" = "#D7191C"
#'   )
#' )
#'
#' # Run the analysis without generating plots
#' my_project <- metabol_plsda(
#'   project = my_project,
#'   plot = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_dimred}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_volcano}}
#'
#' @export

metabol_plsda <- function(
    project,
    group_col = NULL,
    ncomp = 2,
    train_fraction = 0.7,
    n_folds = 5,
    n_repeats = 10,
    n_permutations = NULL,
    scale = TRUE,
    group_colors = NULL,
    seed = NULL,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("mixOmics", bioc = TRUE)
.check_dependencies("ggplot2")

if (plot) {
  .check_dependencies("patchwork")
}

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

# =============================================================================
# 2. Validate input and arguments
# =============================================================================

# Logical arguments
logical_args <- list(
  scale = scale,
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

# Integer arguments
integer_args <- list(
  ncomp = ncomp,
  n_folds = n_folds,
  n_repeats = n_repeats
)

invalid_integer <- names(integer_args)[
  !vapply(
    integer_args,
    function(x) {
      is.numeric(x) &&
        length(x) == 1L &&
        !is.na(x) &&
        is.finite(x) &&
        x == floor(x) &&
        x >= 0 &&
        x <= .Machine$integer.max
    },
    logical(1)
  )
]

if (length(invalid_integer) > 0L) {
  stop(
    paste0(
      "The following arguments must be non-negative integers: ",
      paste(invalid_integer, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

if (ncomp < 1L) {
  stop(
    "'ncomp' must be a positive integer.",
    call. = FALSE
  )
}

if (n_folds < 2L) {
  stop(
    "'n_folds' must be an integer greater than or equal to 2.",
    call. = FALSE
  )
}

if (n_repeats < 1L) {
  stop(
    "'n_repeats' must be a positive integer.",
    call. = FALSE
  )
}

# Convert validated arguments to integer
ncomp <- as.integer(ncomp)
n_folds <- as.integer(n_folds)
n_repeats <- as.integer(n_repeats)
if (!is.null(seed)) {
  seed <- as.integer(seed)
}

# Training fraction
if (!is.numeric(train_fraction) ||
    length(train_fraction) != 1L ||
    is.na(train_fraction) ||
    !is.finite(train_fraction) ||
    train_fraction <= 0 ||
    train_fraction >= 1) {
  stop(
    "'train_fraction' must be a single finite number between 0 and 1.",
    call. = FALSE
  )
}

# Permutation testing
if (!is.null(n_permutations)) {

  valid_permutations <- is.numeric(n_permutations) &&
    length(n_permutations) == 1L &&
    !is.na(n_permutations) &&
    is.finite(n_permutations) &&
    n_permutations == floor(n_permutations) &&
    n_permutations >= 0 &&
    n_permutations <= .Machine$integer.max

  if (!valid_permutations) {
    stop(
      "'n_permutations' must be NULL or a non-negative integer.",
      call. = FALSE
    )
  }

  n_permutations <- as.integer(n_permutations)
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

# Seed
if (!is.null(seed)) {

  valid_seed <- is.numeric(seed) &&
    length(seed) == 1L &&
    !is.na(seed) &&
    is.finite(seed) &&
    seed == floor(seed) &&
    seed >= 0 &&
    seed <= .Machine$integer.max

  if (!valid_seed) {
    stop(
      "'seed' must be NULL or a single non-negative integer.",
      call. = FALSE
    )
  }
}

# =============================================================================
# 3. Prepare normalized data
# =============================================================================

model_data <- .prepare_metabol_model_data(
  project = proj,
  group_col = group_col
)

# =============================================================================
# 4. Retrieve normalized data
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
# 5. Validate normalized data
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
if (is.null(metadata) || !is.data.frame(metadata)) {
  stop(
    "PLS-DA requires normalized metadata containing the grouping variable.",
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

# =============================================================================
# 6. Validate grouping variable
# =============================================================================

if (is.null(group_col)) {
  stop(
    paste0(
      "No grouping variable specified. Provide 'group_col' or define ",
      "a grouping variable during metabol_import()."
    ),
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

# Retrieve group labels
group_values <- as.character(metadata[[group_col]])

if (anyNA(group_values) ||
    any(trimws(group_values) == "")) {
  stop(
    paste0(
      "The grouping variable contains missing or empty values. ",
      "Resolve these observations before running metabol_plsda()."
    ),
    call. = FALSE
  )
}

# Convert grouping variable to factor
group_values <- factor(
  group_values,
  levels = unique(group_values)
)

group_levels <- levels(group_values)

n_groups <- length(group_levels)

if (n_groups < 2L) {
  stop(
    "PLS-DA requires at least two distinct groups.",
    call. = FALSE
  )
}

# Group sizes
group_counts <- table(group_values)

# Group distribution
group_distribution <- data.frame(
  Group = names(group_counts),
  N = as.integer(group_counts),
  stringsAsFactors = FALSE
)

# Group colors
group_colors <- .match_metabol_group_colors(
  group_colors = group_colors,
  group_levels = group_levels
)

# =============================================================================
# 7. Validate missing values and training feasibility
# =============================================================================

# Missing values
if (anyNA(feature_matrix)) {

  n_missing <- sum(is.na(feature_matrix))

  stop(
    sprintf(
      paste0(
        "The normalized feature matrix contains %d missing values. ",
        "Resolve missing values using metabol_normalize() ",
        "before running metabol_plsda()."
      ),
      n_missing
    ),
    call. = FALSE
  )
}

# Calculate expected training and test sizes
group_train_sizes <- floor(
  as.numeric(group_counts) * train_fraction
)

group_test_sizes <- as.numeric(group_counts) - group_train_sizes

# Check whether each class supports stratified splitting and cross-validation
invalid_groups <- names(group_counts)[
  group_train_sizes < n_folds | group_test_sizes < 1L
]

if (length(invalid_groups) > 0L) {

  invalid_group_info <- data.frame(
    Group = names(group_counts),
    Total = as.integer(group_counts),
    Training = group_train_sizes,
    Test = group_test_sizes,
    stringsAsFactors = FALSE
  )

  invalid_group_info <- invalid_group_info[
    invalid_group_info$Group %in% invalid_groups,
    ,
    drop = FALSE
  ]

  stop(
    paste0(
      "Insufficient samples for stratified train/test splitting and ",
      "cross-validation in the following groups:\n",
      paste(
        utils::capture.output(print(invalid_group_info, row.names = FALSE)),
        collapse = "\n"
      ),
      "\nEach group must have at least n_folds samples in the training ",
      "set and at least one sample in the test set. Consider reducing ",
      'n_folds or adjusting train_fraction.'
    ),
    call. = FALSE
  )
}

# Record dataset dimensions
n_samples <- nrow(feature_matrix)
n_features <- ncol(feature_matrix)

# Record original feature identifiers
original_feature_ids <- colnames(feature_matrix)

# =============================================================================
# 8. Stratified train/test split
# =============================================================================

split_indices <- .with_seed(
  seed,
  function() {

    unlist(
      lapply(
        group_levels,
        function(group) {

          group_indices <- which(group_values == group)

          n_train <- floor(
            length(group_indices) * train_fraction
          )

          sample(
            group_indices,
            size = n_train,
            replace = FALSE
          )
        }
      ),
      use.names = FALSE
    )
  }
)

# Sort indices to preserve original sample order
train_indices <- sort(split_indices)

test_indices <- setdiff(
  seq_len(n_samples),
  train_indices
)

# Split feature matrix
train_matrix <- feature_matrix[
  train_indices,
  ,
  drop = FALSE
]

test_matrix <- feature_matrix[
  test_indices,
  ,
  drop = FALSE
]

# Split group labels
train_groups <- droplevels(
  group_values[train_indices]
)

test_groups <- factor(
  group_values[test_indices],
  levels = group_levels
)

# Record split distribution
split_distribution <- data.frame(
  Group = group_levels,
  Total = as.integer(group_counts[group_levels]),
  Training = as.integer(table(
    factor(train_groups, levels = group_levels)
  )),
  Test = as.integer(table(
    factor(test_groups, levels = group_levels)
  )),
  stringsAsFactors = FALSE
)

# =============================================================================
# 9. Remove zero-variance features
# =============================================================================

feature_variance <- apply(
  train_matrix,
  2,
  stats::var
)

zero_variance_features <- names(feature_variance)[
  !is.finite(feature_variance) |
    feature_variance <= 0
]

if (length(zero_variance_features) > 0L) {

  retained_features <- setdiff(
    colnames(train_matrix),
    zero_variance_features
  )

  train_matrix <- train_matrix[
    ,
    retained_features,
    drop = FALSE
  ]

  test_matrix <- test_matrix[
    ,
    retained_features,
    drop = FALSE
  ]

  if (verbose) {
    message(
      sprintf(
        "%d zero-variance features removed from the training data.",
        length(zero_variance_features)
      )
    )
  }
}

if (ncol(train_matrix) < 2L) {
  stop(
    paste0(
      "At least two variable features are required for PLS-DA ",
      "after removing zero-variance features from the training set."
    ),
    call. = FALSE
  )
}

# Record retained features
retained_feature_ids <- colnames(train_matrix)

n_features_retained <- ncol(train_matrix)

# =============================================================================
# 10. Validate number of components
# =============================================================================

max_components <- min(
  ncol(train_matrix),
  nrow(train_matrix) - 1L
)

if (ncomp > max_components) {
  stop(
    sprintf(
      paste0(
        "'ncomp' (%d) exceeds the maximum number of components ",
        "supported by the training data (%d)."
      ),
      ncomp,
      max_components
    ),
    call. = FALSE
  )
}

# =============================================================================
# 11. Fit PLS-DA model
# =============================================================================

plsda_model <- mixOmics::plsda(
  X = train_matrix,
  Y = train_groups,
  ncomp = ncomp,
  scale = scale
)

# =============================================================================
# 12. Record model information
# =============================================================================

model_info <- list(
  method = "PLS-DA",
  package = "mixOmics",
  ncomp = ncomp,
  scale = scale,
  train_fraction = train_fraction,
  n_train = nrow(train_matrix),
  n_test = nrow(test_matrix),
  n_groups = n_groups,
  group_levels = group_levels,
  n_features_input = n_features,
  n_features_retained = n_features_retained,
  removed_zero_variance = zero_variance_features,
  normalization_method = normalization_method,
  seed = seed
)

# =============================================================================
# 13. Run repeated stratified cross-validation
# =============================================================================

cv_results <- .run_repeated_plsda_cv(
  X = train_matrix,
  Y = train_groups,
  ncomp = ncomp,
  n_folds = n_folds,
  n_repeats = n_repeats,
  scale = scale,
  seed = seed
)

# Retrieve cross-validation results
cv_predictions <- cv_results$predictions
cv_metrics <- cv_results$metrics
cv_confusion_matrices <- cv_results$confusion_matrices

# =============================================================================
# 14. Summarize cross-validation performance
# =============================================================================

cv_metrics_table <- do.call(
  rbind,
  cv_metrics
)

rownames(cv_metrics_table) <- paste0(
  "Repeat_",
  seq_len(n_repeats)
)

cv_performance <- data.frame(
  Metric = colnames(cv_metrics_table),
  Mean = vapply(
    cv_metrics_table,
    mean,
    numeric(1),
    na.rm = TRUE
  ),
  SD = vapply(
    cv_metrics_table,
    stats::sd,
    numeric(1),
    na.rm = TRUE
  ),
  stringsAsFactors = FALSE
)

# Create named cross-validation summary
cv_summary <- list(
  Mean = stats::setNames(
    cv_performance$Mean,
    cv_performance$Metric
  ),
  SD = stats::setNames(
    cv_performance$SD,
    cv_performance$Metric
  )
)

# Aggregate confusion matrices
cv_confusion_matrix <- Reduce(
  `+`,
  cv_confusion_matrices
)

# Calculate pooled cross-validation performance
cv_pooled_performance <- .calculate_metrics(
  reference = rep(
    train_groups,
    times = n_repeats
  ),
  predicted = as.vector(cv_predictions),
  levels = group_levels
)

# =============================================================================
# 15. Evaluate independent test set
# =============================================================================

# Predict test samples
test_prediction <- stats::predict(
  plsda_model,
  newdata = test_matrix,
  dist = "max.dist"
)

test_predicted_classes <- .extract_plsda_classes(
  prediction = test_prediction,
  ncomp = ncomp,
  n_samples = nrow(test_matrix)
)

# Calculate test performance
test_performance <- .calculate_metrics(
  reference = test_groups,
  predicted = test_predicted_classes,
  levels = group_levels
)

test_metrics <- test_performance$metrics

test_confusion_matrix <- test_performance$confusion_matrix

test_class_metrics <- test_performance$class_metrics

# =============================================================================
# 16. Organize performance results
# =============================================================================

performance_results <- list(

  cross_validation = list(
    metrics = cv_performance,
    pooled_metrics = cv_pooled_performance$metrics,
    class_metrics = cv_pooled_performance$class_metrics,
    confusion_matrix = cv_confusion_matrix,
    confusion_matrices_by_repeat = cv_confusion_matrices,
    predictions = cv_predictions,
    metrics_by_repeat = cv_metrics_table,
    parameters = list(
      folds = n_folds,
      repeats = n_repeats
    )
  ),

  test = list(
    metrics = test_metrics,
    class_metrics = test_class_metrics,
    confusion_matrix = test_confusion_matrix,
    predictions = data.frame(
      Sample = rownames(test_matrix),
      Reference = as.character(test_groups),
      Predicted = test_predicted_classes,
      stringsAsFactors = FALSE
    )
  )
)

# =============================================================================
# 17. Permutation test
# =============================================================================

permutation_results <- NULL

if (!is.null(n_permutations) &&
    n_permutations > 0L) {

  # Define observed cross-validation performance
  observed_cv_metrics <- do.call(
    rbind,
    cv_metrics
  )

  observed_cv_summary <- colMeans(
    observed_cv_metrics,
    na.rm = TRUE
  )

  metric_names <- names(observed_cv_summary)

  # Generate independent random seeds for label permutation and CV
  permutation_seeds <- .with_seed(
    seed,
    function() {
      sample.int(
        .Machine$integer.max,
        size = 2 * n_permutations,
        replace = FALSE
      )
    }
  )

  # Initialize permutation distribution
  permutation_distribution <- matrix(
    NA_real_,
    nrow = n_permutations,
    ncol = length(metric_names),
    dimnames = list(
      paste0("Permutation_", seq_len(n_permutations)),
      metric_names
    )
  )

  # Run permutation iterations
  for (permutation_idx in seq_len(n_permutations)) {

    # Randomly permute training labels
    permuted_groups <- .with_seed(
      permutation_seeds[2L * permutation_idx - 1L],
      function() {
        train_groups[
          sample.int(length(train_groups))
        ]
      }
    )

    # Re-run repeated cross-validation
    permuted_cv <- .run_repeated_plsda_cv(
      X = train_matrix,
      Y = permuted_groups,
      ncomp = ncomp,
      n_folds = n_folds,
      n_repeats = n_repeats,
      scale = scale,
      seed = permutation_seeds[2L * permutation_idx]
    )

    # Summarize performance across repetitions
    permuted_metrics <- do.call(
      rbind,
      permuted_cv$metrics
    )

    permutation_distribution[permutation_idx, ] <-
      colMeans(
        permuted_metrics,
        na.rm = TRUE
      )
  }

  # Calculate empirical permutation p-values
  permutation_p_values <- vapply(
    metric_names,
    function(metric) {

      observed_value <- observed_cv_summary[[metric]]
      null_values <- permutation_distribution[, metric]

      if (metric == "BER") {

        p_value <- (
          1 + sum(null_values <= observed_value)
        ) / (n_permutations + 1)

      } else {

        p_value <- (
          1 + sum(null_values >= observed_value)
        ) / (n_permutations + 1)
      }

      p_value
    },
    numeric(1)
  )

  # Organize permutation test results
  permutation_summary <- data.frame(
    Metric = metric_names,
    Observed = as.numeric(observed_cv_summary),
    P_value = as.numeric(permutation_p_values),
    Direction = ifelse(
      metric_names == "BER",
      "Lower",
      "Higher"
    ),
    row.names = NULL
  )

  permutation_results <- list(
    summary = permutation_summary,
    distribution = as.data.frame(
      permutation_distribution
    ),
    parameters = list(
      n_permutations = n_permutations,
      primary_metric = "Balanced_accuracy",
      seed = seed
    )
  )
}

# ===============================================
# 17.1. Extract permutation test summary
# ===============================================

observed_balanced_accuracy <- NULL
permutation_p_value <- NULL

if (!is.null(permutation_results)) {

  balanced_accuracy_index <- match(
    "Balanced_accuracy",
    permutation_results$summary$Metric
  )

  if (is.na(balanced_accuracy_index)) {
    stop(
      "Balanced Accuracy was not found in permutation results.",
      call. = FALSE
    )
  }

  observed_balanced_accuracy <-
    permutation_results$summary$Observed[
      balanced_accuracy_index
    ]

  permutation_p_value <-
    permutation_results$summary$P_value[
      balanced_accuracy_index
    ]

}

# =============================================================================
# 18. Calculate VIP scores
# =============================================================================

# Calculate VIP scores from the final PLS-DA model
vip_matrix <- mixOmics::vip(
  plsda_model
)

# Validate VIP dimensions
if (!is.matrix(vip_matrix) ||
    nrow(vip_matrix) != n_features_retained ||
    ncol(vip_matrix) != ncomp) {
  stop(
    "Unexpected VIP dimensions returned by mixOmics.",
    call. = FALSE
  )
}

# Validate feature identifiers
if (is.null(rownames(vip_matrix)) ||
    !setequal(rownames(vip_matrix), retained_feature_ids)) {
  stop(
    "VIP feature identifiers do not match the retained training features.",
    call. = FALSE
  )
}

# Reorder VIP scores to match the retained feature matrix
vip_matrix <- vip_matrix[
  retained_feature_ids,
  ,
  drop = FALSE
]

# Validate VIP values
if (any(!is.finite(vip_matrix))) {
  stop(
    "Non-finite VIP scores detected.",
    call. = FALSE
  )
}

# Convert VIP scores to a long-format table
vip_table <- data.frame(
  Feature = rep(
    rownames(vip_matrix),
    times = ncol(vip_matrix)
  ),
  Component = rep(
    colnames(vip_matrix),
    each = nrow(vip_matrix)
  ),
  VIP = as.vector(vip_matrix),
  stringsAsFactors = FALSE
)

# Organize VIP results
vip_results <- list(
  scores = vip_matrix,
  table = vip_table,
  parameters = list(
    ncomp = ncomp,
    method = "mixOmics::vip",
    reference_threshold = 1
  )
)

# =============================================================================
# 19. Organize PLS-DA results
# =============================================================================

obj <- list(

  # Model
  model = plsda_model,
  model_info = model_info,
  performance = performance_results,
  permutation = permutation_results,
  vip = vip_results,

  # Model info
  processing_info = list(
    group_col = group_col,
    sample_col = sample_col,
    group_colors = group_colors,
    normalization_method = normalization_method,
    train_fraction = train_fraction,
    split_distribution = split_distribution,
    original_dimensions = c(
      samples = n_samples,
      features = n_features
    ),

    retained_dimensions = c(
      training_samples = nrow(train_matrix),
      test_samples = nrow(test_matrix),
      features = n_features_retained
    ),

    removed_features = zero_variance_features,

    # Parameters
    parameters = list(
      timestamp = Sys.time(),
      ncomp = ncomp,
      n_folds = n_folds,
      n_repeats = n_repeats,
      n_permutations = n_permutations,
      scale = scale,
      seed = seed
    )
  ),

  plots = list()
)

# Assign result class
class(obj) <- c(
  "metabol_plsda",
  "list"
)

# =============================================================================
# 20. Prepare PLS-DA scores
# =============================================================================

if (plot) {

  # Extract training scores
  train_scores <- as.matrix(
    plsda_model$variates$X
  )

  # Extract test scores from the existing prediction
  test_scores <- as.matrix(
    test_prediction$variates
  )

  # Validate score dimensions
  if (
    nrow(train_scores) != nrow(train_matrix) ||
    nrow(test_scores) != nrow(test_matrix)
  ) {
    stop(
      "Could not recover PLS-DA scores for all samples.",
      call. = FALSE
    )
  }

  if (
    ncol(train_scores) < ncomp ||
    ncol(test_scores) < ncomp
  ) {
    stop(
      "The number of extracted score components is smaller than ncomp.",
      call. = FALSE
    )
  }

  # Keep the requested components
  train_scores <- train_scores[
    , seq_len(ncomp),
    drop = FALSE
  ]

  test_scores <- test_scores[
    , seq_len(ncomp),
    drop = FALSE
  ]

  # Standardize component names before data.frame construction
  component_names <- paste0(
    "Component_",
    seq_len(ncomp)
  )

  colnames(train_scores) <- component_names
  colnames(test_scores) <- component_names

  # Build training score data
  train_score_data <- data.frame(
    Sample = rownames(train_matrix),
    Group = factor(
      as.character(train_groups),
      levels = group_levels
    ),
    Dataset = factor(
      rep("Training", nrow(train_matrix)),
      levels = c("Training", "Test")
    ),
    train_scores,
    check.names = FALSE
  )

  # Build test score data
  test_score_data <- data.frame(
    Sample = rownames(test_matrix),
    Group = factor(
      as.character(test_groups),
      levels = group_levels
    ),
    Dataset = factor(
      rep("Test", nrow(test_matrix)),
      levels = c("Training", "Test")
    ),
    test_scores,
    check.names = FALSE
  )

  # Combine training and test scores
  score_data <- rbind(
    train_score_data,
    test_score_data
  )

}

# =============================================================================
# 21. Generate PLS-DA score plot
# =============================================================================

if (plot) {

  if (ncomp >= 2) {

    score_plot <- ggplot2::ggplot(
      score_data,
      ggplot2::aes(
        x = .data$Component_1,
        y = .data$Component_2,
        color = .data$Group,
        shape = .data$Dataset
      )
    ) +
      ggplot2::geom_point(
        size = 3,
        alpha = 0.85
      ) +
      ggplot2::scale_shape_manual(
        values = c(
          Training = 16,
          Test = 17
        )
      ) +
      ggplot2::labs(
        title = "PLS-DA score plot",
        x = "Component 1",
        y = "Component 2",
        color = "Group",
        shape = "Dataset"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(),
        legend.position = "right"
      )

  } else {

    score_plot <- ggplot2::ggplot(
      score_data,
      ggplot2::aes(
        x = .data$Component_1,
        y = .data$Group,
        color = .data$Group,
        shape = .data$Dataset
      )
    ) +
      ggplot2::geom_point(
        size = 3,
        alpha = 0.85,
        position = ggplot2::position_jitter(
          height = 0.12,
          width = 0
        )
      ) +
      ggplot2::scale_shape_manual(
        values = c(
          Training = 16,
          Test = 17
        )
      ) +
      ggplot2::labs(
        title = "PLS-DA score plot",
        x = "Component 1",
        y = "Group",
        color = "Group",
        shape = "Dataset"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(),
        legend.position = "right"
      )

  }

  # ===============================================
  # 21.1. Custom colors
  # ===============================================

  if (!is.null(group_colors)) {

    score_plot <- score_plot +
      ggplot2::scale_color_manual(
        values = group_colors
      )
  }

  # ===============================================
  # 21.2. Attach to object
  # ===============================================

  obj$plots$score <- score_plot

}

# =============================================================================
# 22. Generate independent test confusion matrix plot
# =============================================================================

if (plot) {

  # Convert confusion matrix into plotting data
  confusion_data <- as.data.frame(
    as.table(test_confusion_matrix)
  )

  colnames(confusion_data) <- c(
    "Reference",
    "Predicted",
    "Count"
  )

  confusion_data$Reference <- factor(
    confusion_data$Reference,
    levels = group_levels
  )

  confusion_data$Predicted <- factor(
    confusion_data$Predicted,
    levels = group_levels
  )

  # Generate confusion matrix plot
  confusion_plot <- ggplot2::ggplot(
    confusion_data,
    ggplot2::aes(
      x = .data$Predicted,
      y = .data$Reference,
      fill = .data$Count
    )
  ) +
    ggplot2::geom_tile(
      color = "white",
      linewidth = 0.8
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$Count),
      size = 4
    ) +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "steelblue"
    ) +
    ggplot2::scale_x_discrete(
      limits = group_levels,
      drop = FALSE
    ) +
    ggplot2::scale_y_discrete(
      limits = rev(group_levels),
      drop = FALSE
    ) +
    ggplot2::labs(
      title = "Confusion matrix",
      x = "Predicted group",
      y = "Reference group",
      fill = "Samples"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
      ),
      panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(
        color = "black"
      ),
      legend.position = "none"
    )

  obj$plots$confusion_matrix <- confusion_plot

}

# =============================================================================
# 23. Prepare cross-validation and permutation data
# =============================================================================

if (plot) {

  cv_metrics_data <- as.data.frame(
    performance_results$cross_validation$metrics_by_repeat
  )

  # Normalize metric names for matching
  normalize_metric_name <- function(x) {
    tolower(gsub("[^[:alnum:]]", "", x))
  }

  metric_map <- c(
    Accuracy = "accuracy",
    Balanced_accuracy = "balancedaccuracy",
    BER = "ber",
    Macro_F1 = "macrof1"
  )

  available_metrics <- normalize_metric_name(
    colnames(cv_metrics_data)
  )

  selected_metrics <- vapply(
    metric_map,
    function(x) {
      match(x, available_metrics, nomatch = 0L)
    },
    integer(1)
  )

  selected_metrics <- selected_metrics[
    selected_metrics > 0L
  ]

  if (length(selected_metrics) == 0L) {
    stop(
      "No recognized cross-validation metrics were found.",
      call. = FALSE
    )
  }

  # Convert metrics into long format
  cv_plot_data <- do.call(
    rbind,
    lapply(names(selected_metrics), function(metric) {

      data.frame(
        Repeat = seq_len(nrow(cv_metrics_data)),
        Metric = metric,
        Value = cv_metrics_data[[selected_metrics[[metric]]]]
      )

    })
  )

  cv_plot_data$Metric <- factor(
    cv_plot_data$Metric,
    levels = names(selected_metrics)
  )

}

# =============================================================================
# 24. Generate cross-validation performance plot
# =============================================================================

if (plot) {

  cv_plot <- .plot_plsda_cv(
    cv_plot_data = cv_plot_data,
    n_folds = n_folds,
    n_repeats = n_repeats
  )

  obj$plots$cross_validation <- cv_plot

}

# =============================================================================
# 25. Prepare permutation test data
# =============================================================================

if (plot && !is.null(permutation_results)) {

  permutation_data <- as.data.frame(
    permutation_results$distribution
  )

  permutation_plot_data <- data.frame(
    Balanced_accuracy = permutation_data$Balanced_accuracy
  )
}

# =============================================================================
# 26. Generate permutation test plot
# =============================================================================

if (plot && !is.null(permutation_results)) {

  permutation_plot <- .plot_plsda_permutation(
    permutation_accuracy = permutation_results$distribution$Balanced_accuracy,
    observed_accuracy = observed_balanced_accuracy,
    p_value = permutation_p_value,
    n_permutations = permutation_results$parameters$n_permutations
  )

  obj$plots$permutation <- permutation_plot

}

# =============================================================================
# 27. Assemble PLS-DA evaluation panel
# =============================================================================

if (plot) {

  if (!is.null(permutation_results)) {

    evaluation_panel <- patchwork::wrap_plots(
      score_plot,
      confusion_plot,
      cv_plot,
      permutation_plot,
      ncol = 2,
      guides = "keep"
    )

  } else {

    evaluation_panel <- patchwork::wrap_plots(
      score_plot,
      confusion_plot,
      cv_plot,
      ncol = 2,
      guides = "keep"
    )

  }

  # Build plot panel
  evaluation_panel <- evaluation_panel +
    patchwork::plot_annotation(
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = 12
        )
      )
    )

  obj$plots$validation <- evaluation_panel

}

# =============================================================================
# 28. Display PLS-DA plots
# =============================================================================

if (plot) {

  print(evaluation_panel)

}

# =============================================================================
# 29. Attach results to project
# =============================================================================

proj <- .attach_to_project(
  proj = proj,
  obj = obj,
  slot = "analyses",
  subtype = "plsda"
)

# =============================================================================
# 30. Print summary
# =============================================================================

if (verbose) {

  .print_header("PLS-DA Analysis")

  # ===============================================
  # 30.1. Analysis summary
  # ===============================================

  .print_block("Analysis Summary", function() {

    cat("Samples:                    ", nrow(train_matrix) + nrow(test_matrix), "\n")
    cat("Features:                   ", n_features_retained, "\n")
    cat("Components:                 ", ncomp, "\n")
    cat("Groups:                     ", n_groups, "\n")
    cat("Normalization:              ", normalization_method, "\n")
    cat("Scaling:                    ", if (scale) "Yes" else "No", "\n")

  })

  # ===============================================
  # 30.2. Data partitioning
  # ===============================================

  .print_block("Data Partitioning", function() {

    cat("Training samples:           ", nrow(train_matrix), "\n")
    cat("Test samples:               ", nrow(test_matrix), "\n")

    cat(
      "Training fraction:          ",
      sprintf("%.1f%%", train_fraction * 100),
      "\n"
    )

  })

  # ===============================================
  # 30.3. Cross-validation
  # ===============================================

  .print_block("Cross-validation", function() {

    cat("Folds:                      ", n_folds, "\n")
    cat("Repeats:                    ", n_repeats, "\n")

    cat(
      "Balanced accuracy:          ",
      sprintf(
        "%.3f +/- %.3f",
        unname(cv_summary$Mean["Balanced_accuracy"]),
        unname(cv_summary$SD["Balanced_accuracy"])
      ),
      "\n"
    )

    cat(
      "Macro-F1:                   ",
      sprintf(
        "%.3f +/- %.3f",
        unname(cv_summary$Mean["Macro_F1"]),
        unname(cv_summary$SD["Macro_F1"])
      ),
      "\n"
    )

  })

  # ===============================================
  # 30.4. Independent test
  # ===============================================

  .print_block("Independent Test", function() {

    cat(
      "Accuracy:                   ",
      sprintf("%.3f", test_metrics$Accuracy),
      "\n"
    )

    cat(
      "Balanced accuracy:          ",
      sprintf("%.3f", test_metrics$Balanced_accuracy),
      "\n"
    )

    cat(
      "BER:                        ",
      sprintf("%.3f", test_metrics$BER),
      "\n"
    )

    cat(
      "Macro-F1:                   ",
      sprintf("%.3f", test_metrics$Macro_F1),
      "\n"
    )

  })

  # ===============================================
  # 30.5. Permutation test
  # ===============================================

  if (!is.null(permutation_results)) {

    .print_block("Permutation Test", function() {

      cat(
        "Permutations:               ",
        permutation_results$parameters$n_permutations,
        "\n"
      )

      cat(
        "Observed balanced accuracy: ",
        sprintf("%.3f", observed_balanced_accuracy),
        "\n"
      )

      cat(
        "Empirical p-value:          ",
        format.pval(
          permutation_p_value,
          digits = 3
        ),
        "\n"
      )

    })

  }

  # ===============================================
  # 30.6. Preprocessing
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
}

# =============================================================================
# 31. Return updated project
# =============================================================================

return(invisible(proj))

}
