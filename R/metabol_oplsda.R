#' Orthogonal Partial Least Squares Discriminant Analysis of Metabolomics Data
#'
#' Performs supervised multivariate analysis of metabolomics data using
#' orthogonal partial least squares discriminant analysis (OPLS-DA).
#'
#' The function uses the OPLS-DA implementation from \code{ropls} to identify
#' variation associated with predefined experimental groups while separating
#' predictive variation from structured variation unrelated to the grouping
#' variable.
#'
#' Model performance is characterized using cumulative explained variation
#' (\eqn{R^2X} and \eqn{R^2Y}), cross-validated predictive ability
#' (\eqn{Q^2}), and root mean squared error of estimation (RMSEE).
#' Optional permutation testing provides empirical p-values for the model
#' performance metrics.
#'
#' Predictive and orthogonal scores, as well as their corresponding variable
#' importance in projection (VIP) scores, are provided to characterize
#' sample-level patterns and feature contributions.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data generated using \code{metabol_normalize()}.
#'
#' @param group_col Optional character string specifying the grouping variable
#' used for OPLS-DA. If \code{NULL}, the grouping variable stored in the
#' normalized data is used. At least two distinct groups are required.
#'
#' @param orthoI Integer specifying the number of orthogonal components.
#' If \code{NA}, the number of orthogonal components is automatically
#' determined by the \code{ropls} implementation. Positive integers specify
#' a fixed number of orthogonal components. A value of zero is not allowed,
#' as a model without orthogonal components corresponds to PLS-DA.
#' Defaults to \code{NA}.
#'
#' @param crossvalI Integer greater than or equal to 2 specifying the number
#' of folds used for cross-validation during model fitting. Cannot exceed
#' the total number of samples. Defaults to \code{5}.
#'
#' @param permI Optional non-negative integer specifying the number of
#' permutations used to evaluate model performance. If \code{NULL} or
#' \code{0}, permutation testing is disabled. When enabled, empirical
#' p-values for \eqn{R^2Y} and \eqn{Q^2} are obtained from the permutation
#' procedure implemented in \code{ropls}. Defaults to \code{NULL}.
#'
#' @param scale_method Character string specifying the additional feature
#' scaling method applied during OPLS-DA model fitting. Available options
#' are \code{"none"}, \code{"center"}, \code{"pareto"} and
#' \code{"standard"}. This scaling is applied after the preprocessing and
#' normalization performed by \code{metabol_normalize()}. Defaults to
#' \code{"none"}.
#'
#' @param group_colors Optional character vector specifying the colors used
#' to represent experimental groups in the plots. Can be unnamed, with one
#' color per group in factor-level order, or named using the grouping
#' variable levels. If \code{NULL}, default ggplot2 colors are used.
#'
#' @param seed Optional non-negative integer specifying the random seed used
#' during model fitting and permutation procedures. If \code{NULL}, the
#' current random number generator state is used without explicitly setting
#' a seed. The original RNG state is preserved after execution.
#' Defaults to \code{NULL}.
#'
#' @param plot Logical. If \code{TRUE}, generates the predictive score
#' distribution plot and the orthogonal score plot. When at least one
#' orthogonal component is available, the latter displays predictive versus
#' orthogonal scores, with confidence ellipses when the group-specific score
#' distributions support their estimation. If no orthogonal component is
#' selected, a one-dimensional predictive score plot is generated instead.
#' Individual plots and the combined evaluation panel are stored in the
#' analysis object. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints an analysis summary,
#' including dataset dimensions, group distribution, model configuration,
#' performance metrics and permutation results when available.
#' Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves normalized data from the \code{metabol_project}
#' object. The feature matrix must contain numeric values, with samples in
#' rows and metabolite features in columns. A valid grouping variable with
#' at least two groups and non-missing assignments is required.
#' Features with zero or non-finite variance are removed before model
#' fitting. Missing values may be handled by the underlying \code{ropls}
#' implementation.
#'
#' \strong{Model fitting and component selection}
#'
#' OPLS-DA separates the variation in the feature matrix into predictive
#' components, which are associated with the response variable, and
#' orthogonal components, which describe systematic variation unrelated
#' to the response.
#'
#' The model is fitted using \code{ropls::opls()}, with one predictive
#' component specified for the discriminant analysis. The number of
#' orthogonal components is controlled by \code{orthoI}. When
#' \code{orthoI = NA}, component selection is performed automatically
#' according to the internal criteria implemented in \code{ropls}.
#' Alternatively, a fixed number of orthogonal components can be specified.
#'
#' Automatic component selection may result in no model being built when
#' the predictive component does not meet the internal significance
#' criteria. In such cases, the function reports that the model could not
#' be fitted rather than forcing a model with unsupported predictive
#' structure. Specifying a fixed number of orthogonal components does not
#' guarantee that the resulting model has meaningful predictive ability.
#'
#' \strong{Model performance and cross-validation}
#'
#' Model performance is summarized using the following metrics:
#'
#' \describe{
#'   \item{\eqn{R^2X}}{Cumulative proportion of variation in the feature
#'   matrix explained by the fitted model.}
#'   \item{\eqn{R^2Y}}{Cumulative proportion of variation in the response
#'   variable explained by the model.}
#'   \item{\eqn{Q^2}}{Cross-validated measure of predictive ability,
#'   reflecting how well the model predicts the response in held-out
#'   cross-validation observations. Negative values indicate poor
#'   predictive performance under the cross-validation procedure.}
#'   \item{RMSEE}{Root mean squared error of estimation, describing the
#'   residual estimation error of the fitted model.}
#' }
#'
#' These metrics describe different aspects of model fit and should not be
#' interpreted interchangeably. In particular, high \eqn{R^2X} or
#' \eqn{R^2Y} values do not necessarily indicate good predictive ability.
#' The cross-validated \eqn{Q^2} provides complementary information about
#' predictive performance.
#'
#' \strong{Permutation testing}
#'
#' When \code{permI > 0}, the \code{ropls} implementation performs
#' permutation testing by randomly permuting group labels and refitting
#' the model. Empirical p-values for \eqn{R^2Y} and \eqn{Q^2} are obtained
#' by comparing the observed model metrics with their corresponding
#' permutation distributions.
#'
#' The resulting \code{pR2Y} and \code{pQ2} values provide complementary
#' assessments of model performance relative to the permuted data.
#' These tests do not establish biological relevance, identify causal
#' relationships or independently validate the model in an external
#' dataset.
#'
#' \strong{Variable importance and visualization}
#'
#' Variable importance in projection (VIP) scores are extracted separately
#' for predictive and orthogonal components using \code{ropls}.
#' Predictive VIP scores describe the contribution of features to the
#' variation associated with the grouping variable, whereas orthogonal
#' VIP scores describe their contribution to the orthogonal variation.
#' Orthogonal VIP scores are returned as unavailable when no orthogonal
#' component is present.
#'
#' VIP scores are descriptive measures of relative feature contribution
#' and should not be interpreted as measures of statistical significance
#' or independent evidence of biomarker relevance.
#'
#' When \code{plot = TRUE}, the function generates a predictive score
#' distribution plot and an orthogonal score plot. The latter represents
#' the relationship between predictive and orthogonal score dimensions.
#' Confidence ellipses are displayed only for groups with sufficient
#' observations and non-degenerate score distributions.
#'
#' Score plots provide an exploratory representation of group-associated
#' variation. Visual separation alone should not be interpreted as evidence
#' of predictive performance or generalizability, particularly when
#' cross-validated \eqn{Q^2} indicates limited predictive ability.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly, with
#' OPLS-DA results stored under the \code{"oplsda"} analysis subtype as
#' an object of class \code{metabol_oplsda}, containing:
#'
#' \describe{
#'   \item{model}{The fitted OPLS-DA model generated using
#'   \code{ropls::opls()}.}
#'   \item{metrics}{A data frame containing model performance metrics,
#'   including \eqn{R^2X}, \eqn{R^2Y}, \eqn{Q^2}, RMSEE, the number of
#'   predictive and orthogonal components, and permutation p-values
#'   when available.}
#'   \item{model_overview}{The component-level model overview returned
#'   by \code{ropls}.}
#'   \item{model_summary}{The model summary returned by
#'   \code{ropls}, including cumulative performance metrics and
#'   permutation results when available.}
#'   \item{scores}{A combined sample-level data frame containing
#'   predictive and orthogonal scores, together with sample identifiers
#'   and group assignments.}
#'   \item{predictive_scores}{A sample-level data frame containing
#'   predictive scores and group assignments.}
#'   \item{orthogonal_scores}{A sample-level data frame containing
#'   orthogonal scores and group assignments. May contain no score
#'   dimensions when no orthogonal component is selected.}
#'   \item{vip}{A feature-level data frame containing predictive and
#'   orthogonal VIP scores. Orthogonal VIP values are set to
#'   \code{NA} when no orthogonal component is available.}
#'   \item{permutation_results}{The permutation results returned by
#'   \code{ropls}, including the observed model and permuted models.
#'   Returns \code{NULL} when permutation testing is disabled.}
#'   \item{group_distribution}{The number of samples assigned to each
#'   experimental group.}
#'   \item{retained_features}{Character vector containing the feature
#'   identifiers retained for model fitting.}
#'   \item{removed_zero_variance_features}{Character vector containing
#'   the identifiers of features removed due to zero or non-finite
#'   variance.}
#'   \item{parameters}{List containing the analysis configuration,
#'   including grouping variable, group levels, requested number of
#'   orthogonal components, cross-validation folds, permutation settings,
#'   scaling method, normalization method, random seed and timestamp.}
#'   \item{plots}{Named list containing the predictive score plot,
#'   orthogonal score plot and combined evaluation panel. Empty when
#'   \code{plot = FALSE}.}
#' }
#'
#' @examples
#' \dontrun{
#' # Fit an OPLS-DA model using automatic orthogonal component selection
#' my_project <- metabol_oplsda(
#'   project = my_project)
#'
#' # Specify a fixed number of orthogonal components
#' my_project <- metabol_oplsda(
#'   project = my_project,
#'   orthoI = 1
#' )
#'
#' # Enable permutation testing
#' my_project <- metabol_oplsda(
#'   project = my_project,
#'   permI = 100
#' )
#'
#' # Customize cross-validation and scaling
#' my_project <- metabol_oplsda(
#'   project = my_project,
#'   crossvalI = 7,
#'   scale_method = "pareto"
#' )
#'
#' # Customize group colors
#' my_project <- metabol_oplsda(
#'   project = my_project,
#'   group_colors = c(
#'     "Control" = "#3B4CC0",
#'     "Treatment" = "#D7191C"
#'   )
#' )
#'
#' # Run the analysis without generating plots
#' my_project <- metabol_oplsda(
#'   project = my_project,
#'   plot = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_plsda}},
#' \code{\link{metabol_dimred}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_volcano}}
#'
#' @export

metabol_oplsda <- function(
  project,
  group_col = NULL,
  orthoI = NA,
  crossvalI = 5,
  permI = NULL,
  scale_method = c("none", "center", "pareto", "standard"),
  group_colors = NULL,
  seed = NULL,
  plot = TRUE,
  verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("ropls", bioc = TRUE)

if (plot) {
  .check_dependencies("ggplot2")
  .check_dependencies("patchwork")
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
  crossvalI = crossvalI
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

if (crossvalI < 2L) {
  stop(
    "'crossvalI' must be an integer greater than or equal to 2.",
    call. = FALSE
  )
}

# Permutation testing
if (!is.null(permI)) {

  valid_permI <- is.numeric(permI) &&
    length(permI) == 1L &&
    !is.na(permI) &&
    is.finite(permI) &&
    permI == floor(permI) &&
    permI >= 0 &&
    permI <= .Machine$integer.max

  if (!valid_permI) {
    stop(
      "'permI' must be NULL or a non-negative integer.",
      call. = FALSE
    )
  }

  permI <- as.integer(permI)
}

# Convert validated arguments
crossvalI <- as.integer(crossvalI)

# Internal ropls configuration
permI_ropls <- if (is.null(permI)) 0L else permI

# Orthogonal components
valid_orthoI <- (
  is.numeric(orthoI) &&
    length(orthoI) == 1L &&
    !is.na(orthoI) &&
    is.finite(orthoI) &&
    orthoI >= 1 &&
    orthoI == floor(orthoI) &&
    orthoI <= .Machine$integer.max
) || (
  length(orthoI) == 1L &&
    is.na(orthoI)
)

if (!valid_orthoI) {
  stop(
    "'orthoI' must be NA or a positive integer (>= 1).",
    call. = FALSE
  )
}

if (!is.na(orthoI)) {
  orthoI <- as.integer(orthoI)
}

# Scaling method
scale_method <- match.arg(scale_method)


# Grouping variable
if (!is.null(group_col)) {
  if (
    !is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    trimws(group_col) == ""
  ) {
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

  seed <- as.integer(seed)
}

# =============================================================================
# 3. Prepare normalized data
# =============================================================================

model_data <- .prepare_metabol_model_data(
  project = proj,
  group_col = group_col
)

# ===============================================
# 3.1. Retrieve prepared data
# ===============================================

# Data
normalized_data <- model_data$normalized_data
feature_matrix <- model_data$feature_matrix
metadata <- model_data$metadata
sample_col <- model_data$sample_col

# Group features
group_col <- model_data$group_col
group_values <- model_data$group_values
group_levels <- model_data$group_levels
group_counts <- model_data$group_counts
group_distribution <- model_data$group_distribution

# Parameters
normalization_method <- model_data$normalization_method
sample_ids <- model_data$sample_ids
feature_ids <- model_data$feature_ids
n_samples <- model_data$n_samples
n_features <- model_data$n_features

# =============================================================================
# 4. Validate and map group colors
# =============================================================================

group_colors <- .match_metabol_group_colors(
  group_colors = group_colors,
  group_levels = group_levels
)

# =============================================================================
# 5. Validate model feasibility
# =============================================================================

# Cross-validation feasibility
if (crossvalI > n_samples) {
  stop(
    sprintf(
      paste0(
        "'crossvalI' (%d) cannot exceed the number of samples (%d)."
      ),
      crossvalI,
      n_samples
    ),
    call. = FALSE
  )
}

# Remove zero-variance features
feature_variance <- apply(
  feature_matrix,
  2,
  stats::var,
  na.rm = TRUE
)

zero_variance_features <- names(feature_variance)[
  !is.finite(feature_variance) |
    feature_variance <= 0
]

if (length(zero_variance_features) > 0L) {

  feature_matrix <- feature_matrix[
    ,
    !colnames(feature_matrix) %in% zero_variance_features,
    drop = FALSE
  ]

  if (verbose) {
    message(
      sprintf(
        "%d zero-variance features removed before OPLS-DA fitting.",
        length(zero_variance_features)
      )
    )
  }
}

if (ncol(feature_matrix) < 2L) {
  stop(
    paste0(
      "At least two variable features are required for OPLS-DA ",
      "after removing zero-variance features."
    ),
    call. = FALSE
  )
}

# Validate fixed orthogonal component configuration
if (!is.na(orthoI)) {

  max_components <- min(
    n_samples,
    ncol(feature_matrix)
  )

  if ((1L + orthoI) > max_components) {
    stop(
      sprintf(
        paste0(
          "The requested OPLS-DA model requires %d components ",
          "(1 predictive + %d orthogonal), but the data support ",
          "at most %d components."
        ),
        1L + orthoI,
        orthoI,
        max_components
      ),
      call. = FALSE
    )
  }
}

# Record retained features
retained_feature_ids <- colnames(feature_matrix)
n_features_retained <- ncol(feature_matrix)

# Prepare scaling configuration
scaleC <- scale_method

# =============================================================================
# 6. Fit OPLS-DA model
# =============================================================================

if (verbose) {
  cat("Fitting OPLS-DA model...\n")
}

oplsda_model <- tryCatch(

  .with_seed(seed, function() {
    ropls::opls(
      x = feature_matrix,
      y = group_values,
      predI = 1,
      orthoI = orthoI,
      crossvalI = crossvalI,
      permI = permI_ropls,
      scaleC = scaleC,
      fig.pdfC = "none",
      info.txtC = "none"
    )
  }),

  error = function(e) {

    error_message <- conditionMessage(e)

    if (grepl(
      "No model was built because the first predictive component",
      error_message,
      fixed = TRUE
    )) {
      stop(
        "OPLS-DA model could not be fitted because the ",
        "predictive component did not meet the internal ",
        "significance criteria. No model results are available.",
        call. = FALSE
      )
    }

    stop(error_message, call. = FALSE)
  }
)

# =============================================================================
# 7. Validate fitted model
# =============================================================================

if (is.null(oplsda_model)) {
  stop(
    "The OPLS-DA model could not be fitted. ",
    "The ropls function returned NULL.",
    call. = FALSE
  )
}

if (!methods::is(oplsda_model, "opls")) {
  stop(
    "The fitted object is not a valid 'opls' object.",
    call. = FALSE
  )
}

if (!"modelDF" %in% methods::slotNames(oplsda_model)) {
  stop(
    "The fitted OPLS-DA object does not contain the expected modelDF slot.",
    call. = FALSE
  )
}

model_overview <- methods::slot(oplsda_model, "modelDF")

if (!is.data.frame(model_overview) ||
    nrow(model_overview) == 0L) {
  stop(
    "No valid OPLS-DA model was built by ropls. ",
    "The predictive component may not have passed the internal ",
    "model significance criteria. Consider inspecting the data ",
    "or using a different modeling strategy.",
    call. = FALSE
  )
}

# =============================================================================
# 8. Extract OPLS-DA model results
# =============================================================================

if (verbose) {
  message("Extracting OPLS-DA model results...")
}

# ===============================================
# 8.1. Model overview
# ===============================================

model_overview <- methods::slot(
  oplsda_model,
  "modelDF"
)
# ===============================================
# 8.2. Model summary
# ===============================================

model_summary <- tryCatch(
  ropls::getSummaryDF(oplsda_model),
  error = function(e) {
    stop(
      "Could not extract the OPLS-DA model summary: ",
      conditionMessage(e),
      call. = FALSE
    )
  }
)

if (!is.data.frame(model_summary) ||
    nrow(model_summary) == 0L) {
  stop(
    "The fitted OPLS-DA model did not provide a valid summary.",
    call. = FALSE
  )
}

# ===============================================
# 8.3. Predictive scores
# ===============================================

predictive_scores <- ropls::getScoreMN(
  oplsda_model,
  orthoL = FALSE
)

# ===============================================
# 8.4. Orthogonal scores
# ===============================================

orthogonal_scores <- ropls::getScoreMN(
  oplsda_model,
  orthoL = TRUE
)

# ===============================================
# 8.5. Predictive VIP
# ===============================================

vip_predictive <- ropls::getVipVn(
  oplsda_model,
  orthoL = FALSE
)

# ===============================================
# 8.6. Orthogonal VIP
# ===============================================

vip_orthogonal <- ropls::getVipVn(
  oplsda_model,
  orthoL = TRUE
)

# ===============================================
# 8.7. Validate model output
# ===============================================

if (
  !is.data.frame(model_overview) ||
  nrow(model_overview) == 0L
) {
  stop(
    "The OPLS-DA model did not return a valid component overview.",
    call. = FALSE
  )
}

if (
  !is.data.frame(model_summary) ||
  nrow(model_summary) == 0L
) {
  stop(
    "The OPLS-DA model did not return a valid model summary.",
    call. = FALSE
  )
}

if (
  !is.matrix(predictive_scores) ||
  nrow(predictive_scores) != n_samples ||
  ncol(predictive_scores) == 0L
) {
  stop(
    "Invalid predictive score matrix returned by the OPLS-DA model.",
    call. = FALSE
  )
}

if (
  !is.matrix(orthogonal_scores) ||
  nrow(orthogonal_scores) != n_samples
) {
  stop(
    "Invalid orthogonal score matrix returned by the OPLS-DA model.",
    call. = FALSE
  )
}

if (length(vip_predictive) != n_features_retained) {
  stop(
    "The predictive VIP vector does not match the retained features.",
    call. = FALSE
  )
}

if (ncol(orthogonal_scores) == 0L) {

  vip_orthogonal <- NULL

} else if (length(vip_orthogonal) != n_features_retained) {

  stop(
    "The orthogonal VIP vector does not match the retained features.",
    call. = FALSE
  )
}

# ===============================================
# 8.8. Extract permutation results
# ===============================================

permutation_results <- NULL

if (permI_ropls > 0L) {

  supplementary_data <- methods::slot(
    oplsda_model,
    "suppLs"
  )

  permutation_matrix <- supplementary_data[["permMN"]]

  if (is.null(permutation_matrix)) {
    stop(
      "Permutation testing was requested, but ropls did not ",
      "return the permutation results.",
      call. = FALSE
    )
  }

  permutation_results <- as.data.frame(
    permutation_matrix
  )

  permutation_results$Model <- c(
    "Observed",
    rep("Permuted", nrow(permutation_results) - 1L)
  )

  permutation_results <- permutation_results[
    ,
    c("Model", setdiff(names(permutation_results), "Model")),
    drop = FALSE
  ]
}

# =============================================================================
# 9. Organize sample-level scores
# =============================================================================

# ===============================================
# 9.1. Helper to organize score matrices
# ===============================================

.prepare_score_data <- function(
    score_matrix,
    sample_ids,
    group_values,
    prefix
) {

  if (is.null(rownames(score_matrix))) {
    if (nrow(score_matrix) != length(sample_ids)) {
      stop(
        "Score matrix cannot be aligned with sample identifiers.",
        call. = FALSE
      )
    }

    rownames(score_matrix) <- sample_ids
  }

  if (
    anyDuplicated(rownames(score_matrix)) ||
    !setequal(rownames(score_matrix), sample_ids)
  ) {
    stop(
      "Score matrix sample identifiers do not match the original data.",
      call. = FALSE
    )
  }

  # Restore original sample order
  score_matrix <- score_matrix[
    sample_ids,
    ,
    drop = FALSE
  ]

  score_df <- as.data.frame(
    score_matrix,
    check.names = FALSE
  )

  colnames(score_df) <- paste0(
    prefix,
    "_",
    seq_len(ncol(score_df))
  )

  score_df <- data.frame(
    Sample = sample_ids,
    Group = group_values,
    score_df,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  return(score_df)
}

# ===============================================
# 9.2. Predictive scores
# ===============================================

predictive_score_data <- .prepare_score_data(
  score_matrix = predictive_scores,
  sample_ids = sample_ids,
  group_values = group_values,
  prefix = "Predictive"
)

# ===============================================
# 9.3. Orthogonal scores
# ===============================================

orthogonal_score_data <- .prepare_score_data(
  score_matrix = orthogonal_scores,
  sample_ids = sample_ids,
  group_values = group_values,
  prefix = "Orthogonal"
)

# ===============================================
# 9.3. Combined score table
# ===============================================

score_data <- predictive_score_data

if (ncol(orthogonal_score_data) > 2L) {

  score_data <- cbind(
    score_data,
    orthogonal_score_data[
      ,
      -(1:2),
      drop = FALSE
    ]
  )
}

# =============================================================================
# 10. Organize feature-level VIP results
# =============================================================================

vip_data <- data.frame(
  Feature = retained_feature_ids,
  VIP_predictive = as.numeric(vip_predictive),
  stringsAsFactors = FALSE
)

vip_data$VIP_orthogonal <- if (is.null(vip_orthogonal)) {
  NA_real_
} else {
  as.numeric(vip_orthogonal)
}

# =============================================================================
# 11. Consolidate model metrics
# =============================================================================

required_summary_columns <- c(
  "R2X(cum)",
  "R2Y(cum)",
  "Q2(cum)",
  "RMSEE",
  "pre",
  "ort"
)

missing_summary_columns <- setdiff(
  required_summary_columns,
  colnames(model_summary)
)

if (length(missing_summary_columns) > 0L) {
  stop(
    paste0(
      "The OPLS-DA summary is missing required metrics: ",
      paste(missing_summary_columns, collapse = ", "),
      "."
    ),
    call. = FALSE
  )
}

# ===============================================
# 11.1. Retrieve cumulative model metrics
# ===============================================

summary_row <- model_summary[1, , drop = FALSE]

model_metrics <- data.frame(
  Method = "OPLS-DA",
  N_samples = n_samples,
  N_features = n_features_retained,
  N_groups = length(group_levels),
  Normalization = normalization_method,
  Scaling = scale_method,
  Cross_validation = crossvalI,
  Permutations = permI_ropls,
  R2X = as.numeric(summary_row[["R2X(cum)"]]),
  R2Y = as.numeric(summary_row[["R2Y(cum)"]]),
  Q2 = as.numeric(summary_row[["Q2(cum)"]]),
  RMSEE = as.numeric(summary_row[["RMSEE"]]),
  pR2Y = if ("pR2Y" %in% names(summary_row)) {
    as.numeric(summary_row[["pR2Y"]])
  } else {
    NA_real_
  },

  pQ2 = if ("pQ2" %in% names(summary_row)) {
    as.numeric(summary_row[["pQ2"]])
  } else {
    NA_real_
  },
  Predictive_components = as.integer(summary_row[["pre"]]),
  Orthogonal_components = as.integer(summary_row[["ort"]]),
  stringsAsFactors = FALSE
)

# =============================================================================
# 12. Generate plots
# =============================================================================

plots <- list(
  predictive = NULL,
  orthogonal = NULL,
  combined = NULL
)

# ===============================================
# 12.1. Predictive plot
# ===============================================

if (plot) {

  predictive_plot <- ggplot2::ggplot(
    predictive_score_data,
    ggplot2::aes(
      x = .data$Group,
      y = .data$Predictive_1,
      fill = .data$Group
    )
  ) +

    # Boxplot
    ggplot2::geom_boxplot(
      alpha = 0.75,
      outlier.shape = NA,
      width = 0.65,
      linewidth = 0.5,
      color = "grey20"
    ) +

    # Individual observations
    ggplot2::geom_point(
      position = ggplot2::position_jitter(
        width = 0.10,
        height = 0,
        seed = seed
      ),
      shape = 21,
      size = 1.8,
      stroke = 0.35,
      color = "grey20",
      fill = "grey20",
      alpha = 0.2,
      show.legend = FALSE
    ) +

    # Labels
    ggplot2::labs(
      title = "Predictive score distribution",
      x = NULL,
      y = "Predictive component 1"
    ) +

    # Theme
    ggplot2::theme_minimal(base_size = 12) +

    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(
        size = 12
      ),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      )
    )

  # Apply custom group colors
  if (!is.null(group_colors)) {

    predictive_plot <- predictive_plot +
      ggplot2::scale_fill_manual(
        values = group_colors
      )

  }

  plots$predictive <- predictive_plot
}

# ===============================================
# 12.2. Orthogonal score plot
# ===============================================

if (plot) {

  if (ncol(orthogonal_scores) > 0L) {

    # -------------------------------------------
    # 12.2.1. Prepare confidence ellipses
    # -------------------------------------------

    ellipse_data <- NULL

    group_data <- split(
      score_data,
      score_data$Group
    )

    valid_ellipse_groups <- names(
      Filter(
        function(group_df) {

          if (nrow(group_df) < 3L) {
            return(FALSE)
          }

          group_coordinates <- as.matrix(
            group_df[, c("Predictive_1", "Orthogonal_1"), drop = FALSE]
          )

          if (any(!is.finite(group_coordinates))) {
            return(FALSE)
          }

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

      ellipse_data <- score_data[
        score_data$Group %in% valid_ellipse_groups,
        ,
        drop = FALSE
      ]

    } else if (verbose) {

      message(
        "No groups had sufficient observations and variation for confidence ellipses."
      )
    }

    # -------------------------------------------
    # 12.1.2. Standard OPLS-DA score plot
    # -------------------------------------------

    orthogonal_plot <- ggplot2::ggplot(
      score_data,
      ggplot2::aes(
        x = .data$Predictive_1,
        y = .data$Orthogonal_1,
        color = .data$Group
      )
    ) +

      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey60"
      ) +

      ggplot2::geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey60"
      )

    # Add confidence ellipses when geometrically valid
    if (!is.null(ellipse_data)) {

      orthogonal_plot <- orthogonal_plot +
        ggplot2::stat_ellipse(
          data = ellipse_data,
          ggplot2::aes(
            x = .data$Predictive_1,
            y = .data$Orthogonal_1,
            color = .data$Group,
            fill = .data$Group,
            group = .data$Group
          ),
          type = "norm",
          level = 0.95,
          geom = "polygon",
          alpha = 0.12,
          linewidth = 0.7,
          show.legend = FALSE
        )
    }

    # Add individual samples
    orthogonal_plot <- orthogonal_plot +

      ggplot2::geom_point(
        size = 2.5,
        alpha = 0.8
      ) +

      ggplot2::labs(
        title = "OPLS-DA Score Plot",
        x = "Predictive component 1",
        y = "Orthogonal component 1",
        color = group_col
      ) +

      ggplot2::theme_minimal(base_size = 12) +

      ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 12
        )
      )

  } else {

    # -------------------------------------------
    # 12.1.3. One-dimensional score plot
    # -------------------------------------------
    # When no orthogonal component was selected

    orthogonal_plot <- ggplot2::ggplot(
      predictive_score_data,
      ggplot2::aes(
        x = .data$Predictive_1,
        y = .data$Group,
        color = .data$Group
      )
    ) +
      ggplot2::geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "grey60"
      ) +
      ggplot2::geom_point(
        size = 3,
        alpha = 0.85,
        position = ggplot2::position_jitter(
          height = 0.12,
          width = 0
        )
      ) +
      ggplot2::labs(
        title = "OPLS-DA Predictive Scores",
        subtitle = "No orthogonal component was selected",
        x = "Predictive component 1",
        y = NULL,
        color = group_col
      ) +

      ggplot2::theme_minimal(base_size = 12) +

      ggplot2::theme(
        plot.title = ggplot2::element_text(
        size = 12
      )
    )
  }

  # -------------------------------------------
  # 12.1.4. Apply user-defined group colors
  # -------------------------------------------

  if (!is.null(group_colors)) {

    orthogonal_plot <- orthogonal_plot +
      ggplot2::scale_color_manual(
        values = group_colors
      ) +
      ggplot2::scale_fill_manual(
        values = group_colors
      )
  }
}

# =============================================================================
# 13. Build plot panel
# =============================================================================

if (plot) {

  combined_plot <- patchwork::wrap_plots(
    predictive_plot,
    orthogonal_plot,
    ncol = 2,
    guides = "collect"
  )

  plots$combined <- combined_plot

  print(combined_plot)

}

# =============================================================================
# 14. Build OPLS-DA results object
# =============================================================================

obj <- list(

  # Time and hour
  timestamp = Sys.time(),

  # Fitted model
  model = oplsda_model,

  # Model performance
  metrics = model_metrics,
  model_overview = model_overview,
  model_summary = model_summary,

  # Sample-level results
  scores = score_data,
  predictive_scores = predictive_score_data,
  orthogonal_scores = orthogonal_score_data,

  # Feature-level results
  vip = vip_data,

  # Permutation results
  permutation_results = permutation_results,

  # Sample and feature information
  group_distribution = group_distribution,
  retained_features = retained_feature_ids,
  removed_zero_variance_features = zero_variance_features,

  # Model configuration
  parameters = list(
    group_col = group_col,
    group_levels = group_levels,
    orthoI_requested = orthoI,
    crossvalI = crossvalI,
    permI = permI,
    scale_method = scale_method,
    normalization_method = normalization_method,
    seed = seed
  ),

  # Plots
  plots = plots
)

class(obj) <- c(
  "metabol_oplsda",
  "list"
)

# =============================================================================
# 15. Attach results to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj = obj,
  slot = "analyses",
  subtype = "oplsda"
)

# =============================================================================
# 16. Print analysis summary
# =============================================================================

if (verbose) {

  .print_header("OPLS-DA Analysis")

  # ===============================================
  # 16.1. Analysis summary
  # ===============================================

  .print_block("Analysis Summary", function() {

    cat(
      "Samples:                    ",
      n_samples,
      "\n"
    )

    cat(
      "Features:                   ",
      n_features_retained,
      "\n"
    )

    cat(
      "Groups:                     ",
      length(group_levels),
      "\n"
    )

    cat(
      "Normalization:              ",
      normalization_method,
      "\n"
    )

    cat(
      "Scaling:                    ",
      scale_method,
      "\n"
    )

  })

  # ===============================================
  # 16.2. Group distribution
  # ===============================================

  .print_block("Group Distribution", function() {

    for (i in seq_len(nrow(group_distribution))) {

      cat(
        sprintf(
          "%-28s %d\n",
          paste0(
            group_distribution$Group[i],
            ":"
          ),
          group_distribution$N[i]
        )
      )

    }

  })

  # ===============================================
  # 16.3. Model configuration
  # ===============================================

  .print_block("Model Configuration", function() {

    cat(
      "Predictive components:      ",
      model_metrics$Predictive_components,
      "\n"
    )

    cat(
      "Orthogonal components:      ",
      model_metrics$Orthogonal_components,
      "\n"
    )

    cat(
      "Cross-validation folds:     ",
      crossvalI,
      "\n"
    )

    cat(
      "Permutations:               ",
      permI_ropls,
      "\n"
    )

  })

  # ===============================================
  # 16.4. Model performance
  # ===============================================

  .print_block("Model Performance", function() {

    cat(
      "R2X (cum):                  ",
      sprintf("%.3f", model_metrics$R2X),
      "\n"
    )

    cat(
      "R2Y (cum):                  ",
      sprintf("%.3f", model_metrics$R2Y),
      "\n"
    )

    cat(
      "Q2 (cum):                   ",
      sprintf("%.3f", model_metrics$Q2),
      "\n"
    )

    cat(
      "RMSEE:                      ",
      sprintf("%.3f", model_metrics$RMSEE),
      "\n"
    )

    if (permI_ropls > 0L) {
      cat("pR2Y (permutation):         ",
          sprintf("%.3f", model_metrics$pR2Y), "\n")

      cat("pQ2 (permutation):          ",
          sprintf("%.3f", model_metrics$pQ2), "\n")
    }

  })

  # ===============================================
  # 16.5. Preprocessing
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
# 17. Return updated project
# =============================================================================

return(invisible(proj))

}

