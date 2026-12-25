#' Normalize and preprocess metabolomics data
#'
#' @description
#' Performs preprocessing of imported metabolomics data, including feature
#' filtering, outlier detection, missing-value imputation, mathematical
#' transformations, and normalization.
#'
#' The resulting processed dataset is stored in the project's data slot
#' as a \code{normalized_data} object and can be used in downstream
#' metabolomics analyses.
#'
#' @param project A \code{metabol_project} object containing imported
#' metabolomics data, created using \code{metabol_project()} and populated
#' with \code{metabol_import()}.
#'
#' @param method Character. Transformation or normalization method to apply:
#' \itemize{
#' \item \code{"none"}: No transformation or normalization.
#' \item \code{"log2"}: Logarithmic transformation using base 2.
#' \item \code{"log10"}: Logarithmic transformation using base 10.
#' \item \code{"median"}: Sample-wise normalization using median values.
#' \item \code{"autoscale"}: Feature-wise mean centering and scaling
#' by the standard deviation.
#' \item \code{"pareto"}: Feature-wise mean centering and scaling
#' by the square root of the standard deviation.
#' \item \code{"quantile"}: Quantile normalization to align sample
#' distributions.
#' \item \code{"pqn"}: Probabilistic quotient normalization.
#' }
#' Default is \code{"none"}.
#'
#' @param remove_zeros Logical. If \code{TRUE}, removes features containing
#' only zero values among their observed measurements. Features containing
#' only missing values are not classified as zero-only features.
#' Default is \code{FALSE}.
#'
#' @param outlier_method Optional character specifying the outlier detection
#' method. Accepted values are:
#' \itemize{
#' \item \code{"none"}: No outlier detection method applied.
#' \item \code{"iqr}: Interquantile range.
#' \item \code{"zscore}: Standard desviation based outlier detection.
#' }
#' If \code{"none"} (default), outlier detection is not performed.
#'
#' @param outlier_threshold Numeric. Threshold used for outlier detection.
#' For \code{"iqr"}, defines the multiplier applied to the interquartile
#' range. For \code{"zscore"}, defines the absolute standardized-score
#' cutoff. Default is \code{3}.
#'
#' @param max_missing_prop_per_group Optional numeric value between 0 and 1.
#' Removes features whose proportion of missing values exceeds the
#' specified threshold in at least one experimental group.
#' Requires sample metadata and a grouping variable defined during
#' \code{metabol_import()}. If \code{NULL} (default), no filtering based
#' on missing-value proportion is performed.
#'
#' @param impute_method Optional character specifying the missing-value
#' imputation method:
#' \itemize{
#' \item \code{"none"}: No imputation method applied.
#' \item \code{"half_min"}: Replaces missing values with half the
#' minimum positive observed value of each feature.
#' \item \code{"min"}: Replaces missing values with the minimum
#' positive observed value of each feature.
#' \item \code{"gaussian"}: Generates missing values from a
#' left-shifted Gaussian distribution on the log2 scale.
#' }
#' If \code{"none"} (default), imputation is not performed.
#'
#' @param impute_shift Numeric. Controls the leftward shift of the Gaussian
#' distribution relative to the observed log2-scale mean, expressed in
#' standard deviations. Only used with \code{impute_method = "gaussian"}.
#' Default is \code{1.8}.
#'
#' @param impute_scale Numeric. Controls the standard deviation of the
#' Gaussian distribution relative to the observed log2-scale standard
#' deviation. Only used with \code{impute_method = "gaussian"}.
#' Default is \code{0.3}.
#'
#' @param pseudo_count Optional positive numeric value added to observed
#' measurements before logarithmic transformation. Required when zero
#' values are present and \code{method} is \code{"log2"} or
#' \code{"log10"}. If \code{NULL} (default), no pseudo-count is added.
#'
#' @param seed Optional non-negative integer used to control random-number
#' generation during Gaussian imputation. If \code{NULL} (default),
#' the current R random-number generator state is used.
#'
#' @param verbose Logical. If \code{TRUE}, prints a processing messages and a
#' console summary, incluind, including project overview, normalization method
#' and other diagnostic informations.
#' Default is \code{TRUE}.
#'
#' @return
#' An updated \code{metabol_project} object containing the processed data
#' in \code{project$data$normalized_data}.
#'
#' The \code{normalized_data} object includes:
#' \itemize{
#' \item \code{feature_matrix}: Processed numeric matrix, with samples
#' in rows and features in columns.
#' \item \code{metadata}: Sample metadata, if available.
#' \item \code{processing_info}: Processing summary, including original
#' and final dimensions.
#' \item \code{normalization_info}: Applied method and associated
#' reference values or scaling parameters.
#' \item \code{filtering_info}: Filtering settings and removed features.
#' \item \code{outlier_info}: Outlier detection settings and number
#' of detected observations.
#' \item \code{imputation_info}: Imputation settings and number
#' of imputed observations.
#' \item \code{outlier_records}: Records of detected outliers,
#' including sample, feature, and original values.
#' \item \code{imputed_records}: Records of imputed observations
#' and their resulting values.
#' }
#'
#' @details
#' The original feature matrix stored in the project's input slot is
#' preserved. All preprocessing operations are applied to a working copy.
#'
#' Processing follows this order:
#' \enumerate{
#' \item Feature filtering, if enabled.
#' \item Outlier detection, if enabled.
#' \item Missing-value imputation, if enabled.
#' \item Selected transformation or normalization method.
#' }
#'
#' Outlier detection is performed independently for each feature and
#' experimental group. It requires sample metadata and a grouping
#' variable. Detected outliers are replaced with \code{NA} in the
#' working matrix before subsequent processing.
#'
#' The \code{"half_min"} and \code{"min"} imputation methods use the
#' minimum positive observed value calculated across all samples for
#' each feature. Gaussian imputation requires positive observed values
#' and at least two observations per feature.
#'
#' Quantile normalization requires a complete feature matrix.
#' Logarithmic transformations do not accept negative values, and zero
#' values require a positive pseudo-count. Probabilistic quotient
#' normalization does not accept negative values.
#'
#' Feature scaling using \code{"autoscale"} or \code{"pareto"} requires
#' at least two observed values and a positive, non-zero standard
#' deviation for every feature.
#'
#' The function updates the project and records the processing operation
#' in its log. If normalized data already exist, they are replaced by
#' the newly generated object.
#'
#' @section Method selection and use cases:
#' The choice of method depends on the analytical platform, data
#' characteristics, and downstream objectives. The following guidelines
#' provide a starting point for selecting an appropriate strategy.
#'
#' \strong{Data transformation}
#' \itemize{
#' \item \code{"none"}: Retains the original data scale. Useful when
#' data have already been normalized or when no additional
#' transformation is required.
#' \item \code{"log2"} and \code{"log10"}: Compress large differences
#' in feature abundance and reduce right-skewness. Useful for
#' exploratory analyses and data with strongly asymmetric
#' distributions.
#' }
#'
#' \strong{Sample-wise normalization}
#' \itemize{
#' \item \code{"median"}: Adjusts samples according to their global median
#' intensity. Useful when systematic differences in overall signal
#' intensity are expected to reflect technical variation.
#' \item \code{"pqn"}: Estimates sample dilution factors using a
#' reference spectrum. Particularly useful for metabolomics datasets
#' affected by differences in sample dilution, concentration, or analysed
#' material.
#' }
#'
#' \strong{Feature scaling}
#' \itemize{
#' \item \code{"autoscale"}: Centers each feature and divides it by
#' its standard deviation. Useful when features should contribute
#' on a comparable scale, particularly in PCA, clustering, and
#' other multivariate analyses.
#' \item \code{"pareto"}: Centers each feature and scales it by the
#' square root of its standard deviation. Provides an intermediate
#' strategy between no scaling and autoscaling.
#' }
#'
#' \strong{Distribution-based normalization}
#' \itemize{
#' \item \code{"quantile"}: Aligns sample intensity distributions.
#' May be useful when global distributional differences are mainly
#' technical rather than biological.
#' }
#'
#' \strong{Important considerations}
#' \itemize{
#' \item Log transformations change the data scale, whereas
#' normalization methods aim to reduce systematic differences
#' between samples. They are not interchangeable.
#' \item Median normalization and PQN rely on the assumption that
#' overall sample differences can be represented by a suitable
#' reference. They may be inappropriate when large global
#' biological changes are expected.
#' \item Quantile normalization can remove biologically meaningful
#' global differences if sample distributions are expected to
#' differ as a result of the biological condition.
#' \item Autoscaling and Pareto scaling change the relative
#' contribution of features and should be selected according
#' to the downstream analytical objective.
#' }
#'
#' No single method is optimal for all metabolomics datasets. Whenever
#' possible, inspect sample distributions and evaluate the effects of
#' preprocessing on downstream analyses before selecting a final strategy.
#'
#' @examples
#' \dontrun{
#' # Initialize and import a metabolomics project
#'   my_project <- metabol_project()
#'
#' my_project <- metabol_import(
#'   project = my_project,
#'   feature_matrix = abundance_matrix,
#'   metadata = metadata,
#'   group_col = "Group"
#' )
#'
#' # Apply autoscaling for multivariate analysis
#' my_project <- metabol_normalize(
#'   project = my_project,
#'   method = "autoscale"
#' )
#'
#' # Apply filtering and IQR-based outlier detection
#' my_project <- metabol_normalize(
#'   project = my_project,
#'   method = "pareto",
#'   remove_zeros = TRUE,
#'   outlier_method = "iqr"
#' )
#'
#' # Apply Gaussian imputation followed by log2 transformation
#' my_project <- metabol_normalize(
#'   project = my_project,
#'   method = "log2",
#'   impute_method = "gaussian",
#'   seed = 123
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_project}},
#' \code{\link{metabol_import}}
#' \code{\link{metabol_compare}}
#'
#' @export

metabol_normalize <- function(
    project,
    method = c(
      "none",
      "log2",
      "log10",
      "median",
      "autoscale",
      "pareto",
      "quantile",
      "pqn"
    ),
    remove_zeros = FALSE,
    outlier_method = c("none", "iqr", "zscore"),
    outlier_threshold = 3,
    max_missing_prop_per_group = NULL,
    impute_method = c("none", "half_min", "min", "gaussian"),
    impute_shift = 1.8,
    impute_scale = 0.3,
    pseudo_count = NULL,
    seed = NULL,
    verbose = TRUE
) {

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

# =============================================================================
# 2. Validate input and arguments
# =============================================================================

# Project
if (!inherits(proj, "metabol_project")) {
  stop("'project' must be a metabol_project object.",
       call. = FALSE)
}

# Method
method <- match.arg(method)

# Outlier method
outlier_method <- match.arg(outlier_method)

# Impute method
impute_method <- match.arg(impute_method)

# Logical arguments
logical_args <- list(
  remove_zeros = remove_zeros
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

# Outlier threshold
if (!is.numeric(outlier_threshold) ||
    length(outlier_threshold) != 1L ||
    is.na(outlier_threshold) ||
    !is.finite(outlier_threshold) ||
    outlier_threshold <= 0) {
  stop(
    "'outlier_threshold' must be a single positive finite number.",
    call. = FALSE
  )
}

# Missing proportion threshold
if (!is.null(max_missing_prop_per_group)) {
  if (!is.numeric(max_missing_prop_per_group) ||
      length(max_missing_prop_per_group) != 1L ||
      is.na(max_missing_prop_per_group) ||
      !is.finite(max_missing_prop_per_group) ||
      max_missing_prop_per_group < 0 ||
      max_missing_prop_per_group > 1) {
    stop(
      "'max_missing_prop_per_group' must be NULL or a number between 0 and 1.",
      call. = FALSE
    )
  }
}

# Imputation parameters
if (!is.numeric(impute_shift) ||
    length(impute_shift) != 1L ||
    is.na(impute_shift) ||
    !is.finite(impute_shift) ||
    impute_shift <= 0) {
  stop(
    "'impute_shift' must be a single positive finite number.",
    call. = FALSE
  )
}

if (!is.numeric(impute_scale) ||
    length(impute_scale) != 1L ||
    is.na(impute_scale) ||
    !is.finite(impute_scale) ||
    impute_scale <= 0) {
  stop(
    "'impute_scale' must be a single positive finite number.",
    call. = FALSE
  )
}

# Pseudo-count
if (!is.null(pseudo_count)) {
  if (!is.numeric(pseudo_count) ||
      length(pseudo_count) != 1L ||
      is.na(pseudo_count) ||
      !is.finite(pseudo_count) ||
      pseudo_count <= 0) {
    stop(
      "'pseudo_count' must be NULL or a single positive finite number.",
      call. = FALSE
    )
  }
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

if (!is.null(seed) &&
    impute_method != "gaussian") {

  warning(
    "'seed' is only used with Gaussian imputation.",
    call. = FALSE
  )
}

# =============================================================================
# 3. Access imported data
# =============================================================================

if (is.null(proj$input$metabol_data)) {
  stop(
    "No imported metabolomics data found. Run metabol_import() first.",
    call. = FALSE
  )
}

# Retrieve imported object
imp_data <- .get_metabol_data(proj)

# Retrieve data and metadata
feature_matrix <- .get_feature_matrix(proj)
metadata <- .get_metadata(proj)

# Retrieve metadata configuration
sample_col <- .get_sample_col(proj)
group_col <- .get_group_col(proj)

# Retrieve descriptive information
platform <- imp_data$platform
measurement_type <- imp_data$measurement_type

# =============================================================================
# 4. Validate and prepare data
# =============================================================================

# Feature matrix
if (!is.matrix(feature_matrix) ||
    !is.numeric(feature_matrix)) {
  stop(
    "Imported feature_matrix must be a numeric matrix.",
    call. = FALSE
  )
}

if (nrow(feature_matrix) == 0L ||
    ncol(feature_matrix) == 0L) {
  stop(
    "Imported feature_matrix has no samples or features.",
    call. = FALSE
  )
}

# Sample identifiers
sample_ids <- rownames(feature_matrix)

if (is.null(sample_ids) ||
    anyNA(sample_ids) ||
    any(trimws(sample_ids) == "")) {
  stop(
    "Feature matrix must contain valid sample identifiers in its rownames.",
    call. = FALSE
  )
}

if (any(trimws(sample_ids) != sample_ids)) {
  stop(
    "Sample identifiers cannot contain leading or trailing spaces.",
    call. = FALSE
  )
}

if (anyDuplicated(sample_ids)) {
  stop(
    "Duplicated sample identifiers detected in feature_matrix.",
    call. = FALSE
  )
}

# Feature identifiers
feature_ids <- colnames(feature_matrix)

if (is.null(feature_ids) ||
    anyNA(feature_ids) ||
    any(trimws(feature_ids) == "")) {
  stop(
    "Feature matrix must contain valid feature names.",
    call. = FALSE
  )
}

if (any(trimws(feature_ids) != feature_ids)) {
  stop(
    "Feature names cannot contain leading or trailing spaces.",
    call. = FALSE
  )
}

if (anyDuplicated(feature_ids)) {
  stop(
    "Duplicated feature names detected in feature_matrix.",
    call. = FALSE
  )
}

# Numeric values
if (any(is.nan(feature_matrix))) {
  stop(
    "NaN values detected in feature_matrix.",
    call. = FALSE
  )
}

if (any(is.infinite(feature_matrix), na.rm = TRUE)) {
  stop(
    "Infinite values detected in feature_matrix.",
    call. = FALSE
  )
}

# Preserve imported matrix
norm_matrix <- feature_matrix

# Original dimensions
original_dimensions <- dim(norm_matrix)

# Metadata
if (!is.null(metadata)) {

  if (!is.data.frame(metadata)) {
    stop(
      "Imported metadata must be a data.frame or NULL.",
      call. = FALSE
    )
  }

  if (!sample_col %in% colnames(metadata)) {
    stop(
      sprintf(
        "Sample identifier column '%s' not found in metadata.",
        sample_col
      ),
      call. = FALSE
    )
  }

  metadata_ids <- as.character(metadata[[sample_col]])

  if (anyNA(metadata_ids) ||
      any(trimws(metadata_ids) == "")) {
    stop(
      "Metadata sample identifiers cannot be missing or empty.",
      call. = FALSE
    )
  }

  if (anyDuplicated(metadata_ids)) {
    stop(
      "Duplicated sample identifiers detected in metadata.",
      call. = FALSE
    )
  }

  missing_samples <- setdiff(sample_ids, metadata_ids)
  extra_samples <- setdiff(metadata_ids, sample_ids)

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
      " metadata sample(s) not found in feature_matrix will be excluded.",
      call. = FALSE
    )
  }

  # Align metadata to feature matrix
  metadata <- metadata[
    match(sample_ids, metadata_ids),
    ,
    drop = FALSE
  ]

  rownames(metadata) <- sample_ids
}

# Grouping variable
if (!is.null(group_col)) {

  if (is.null(metadata)) {
    stop(
      "A grouping variable was defined, but metadata is not available.",
      call. = FALSE
    )
  }

  if (!group_col %in% colnames(metadata)) {
    stop(
      sprintf(
        "Grouping variable '%s' not found in metadata.",
        group_col
      ),
      call. = FALSE
    )
  }
}

# Group-dependent filtering
if (!is.null(max_missing_prop_per_group)) {

  if (is.null(metadata) || is.null(group_col)) {
    stop(
      paste0(
        "'max_missing_prop_per_group' requires metadata and ",
        "a grouping variable defined during metabol_import()."
      ),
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
    stop(
      paste0(
        "Missing group assignments detected. ",
        "All samples must have a valid group assignment ",
        "for group-dependent filtering."
      ),
      call. = FALSE
    )
  }
}

# =============================================================================
# 5. Filter data
# =============================================================================

# Initialize filtering records
removed_zeros <- character(0)
removed_missing <- character(0)

# ===============================================
# 5.1. Remove all-zero features
# ===============================================

if (remove_zeros && ncol(norm_matrix) > 0L) {

  n_observed <- colSums(!is.na(norm_matrix))

  n_zeros <- colSums(
    norm_matrix == 0,
    na.rm = TRUE
  )

  zero_only <- n_observed > 0L & n_zeros == n_observed

  if (any(zero_only)) {

    removed_zeros <- colnames(norm_matrix)[zero_only]

    norm_matrix <- norm_matrix[
      ,
      !zero_only,
      drop = FALSE
    ]

    if (verbose) {
      message(
        length(removed_zeros),
        " all-zero feature(s) removed."
    )
    }
  }
}

# ===============================================
# 5.2. Remove features with excessive missing values
# ===============================================

if (!is.null(max_missing_prop_per_group) &&
    ncol(norm_matrix) > 0L) {

  group_values <- metadata[[group_col]]

  # Split sample indices by experimental group
  group_indices <- split(
    seq_len(nrow(norm_matrix)),
    droplevels(as.factor(group_values))
  )

  # Calculate missing-value proportion per feature and group
  missing_prop <- vapply(
    group_indices,
    function(idx) {
      colMeans(
        is.na(norm_matrix[idx, , drop = FALSE])
      )
    },
    numeric(ncol(norm_matrix))
  )

  # Ensure matrix dimensions are preserved
  if (is.null(dim(missing_prop))) {
    missing_prop <- matrix(
      missing_prop,
      nrow = ncol(norm_matrix),
      dimnames = list(
        colnames(norm_matrix),
        names(group_indices)
      )
    )
  }

  # Remove features exceeding the threshold in at least one group
  remove_idx <- apply(
    missing_prop > max_missing_prop_per_group,
    1,
    any
  )

  if (any(remove_idx)) {

    removed_missing <- colnames(norm_matrix)[remove_idx]

    norm_matrix <- norm_matrix[
      ,
      !remove_idx,
      drop = FALSE
    ]

    if (verbose) {
      message(
        length(removed_missing),
        " feature(s) removed due to excessive missing values."
    )
    }
  }
}

# ===============================================
# 5.3. Check remaining features
# ===============================================

if (ncol(norm_matrix) == 0L) {
  stop(
    "No features remaining after filtering.",
    call. = FALSE
  )
}

# Filtering summary
removed_features <- unique(
  c(removed_zeros, removed_missing)
)

# =============================================================================
# 6. Outlier detection
# =============================================================================

# Initialize outlier records
outlier_records <- data.frame(
  Sample = character(0),
  Feature = character(0),
  Group = character(0),
  Value = numeric(0),
  stringsAsFactors = FALSE
)

# ===============================================
# 6.1. Validate grouping information
# ===============================================

if (outlier_method != "none") {

  if (is.null(metadata) || is.null(group_col)) {
    stop(
      paste0(
        "Outliers remotion requires metadata and ",
        "a grouping variable defined during metabol_import()."
      ),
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
    stop(
      paste0(
        "Missing group assignments detected. ",
        "All samples must have a valid group assignment ",
        "for group-specific outlier detection."
      ),
      call. = FALSE
    )
  }

  # Split sample indices by experimental group
  group_indices <- split(
    seq_len(nrow(norm_matrix)),
    droplevels(as.factor(group_values))
  )

  # ===============================================
  # 6.2. Detect outliers by feature and group
  # ===============================================

  for (j in seq_len(ncol(norm_matrix))) {

    feature_values <- norm_matrix[, j]

    for (group_name in names(group_indices)) {

      idx <- group_indices[[group_name]]

      # Extract observations from the current group
      values <- feature_values[idx]

      # Exclude missing observations
      observed_idx <- which(!is.na(values))
      observed_values <- values[observed_idx]

      # Require at least four observed values
      if (length(observed_values) < 4L) {
        next
      }

      # -------------------------------------------
      # 6.2.1. IQR method
      # -------------------------------------------

      if (outlier_method == "iqr") {

        q1 <- unname(
          stats::quantile(
            observed_values,
            probs = 0.25
          )
        )

        q3 <- unname(
          stats::quantile(
            observed_values,
            probs = 0.75
          )
        )

        iqr_value <- q3 - q1

        # Skip features with zero IQR
        if (iqr_value == 0) {
          next
        }

        lower_limit <- q1 -
          outlier_threshold * iqr_value

        upper_limit <- q3 +
          outlier_threshold * iqr_value

        outlier_idx <- which(
          observed_values < lower_limit |
            observed_values > upper_limit
        )
      }

      # -------------------------------------------
      # 6.2.2. Z-score method
      # -------------------------------------------

      if (outlier_method == "zscore") {

        group_mean <- mean(observed_values)
        group_sd <- stats::sd(observed_values)

        # Skip features with zero standard deviation
        if (group_sd == 0) {
          next
        }

        z_scores <- (
          observed_values - group_mean
        ) / group_sd

        outlier_idx <- which(
          abs(z_scores) > outlier_threshold
        )
      }

      # -------------------------------------------
      # 6.2.3. Record and replace detected outliers
      # -------------------------------------------

      if (length(outlier_idx) > 0L) {

        # Map detected observations to matrix rows
        matrix_idx <- idx[
          observed_idx[outlier_idx]
        ]

        outlier_records <- rbind(
          outlier_records,
          data.frame(
            Sample = rownames(norm_matrix)[matrix_idx],
            Feature = colnames(norm_matrix)[j],
            Group = group_name,
            Value = norm_matrix[matrix_idx, j],
            stringsAsFactors = FALSE
          )
        )

        # Replace outliers with NA
        norm_matrix[matrix_idx, j] <- NA_real_
      }
    }
  }

  # ===============================================
  # 6.3. Outlier summary
  # ===============================================

  if (nrow(outlier_records) > 0L) {

    if (verbose) {
      message(
        nrow(outlier_records),
        " outlier observation(s) detected and replaced with NA."
    )
    }

  } else {

    if (verbose) {
      message(
        "No outlier observations detected."
    )
    }
  }
}

# Reset rownames after recording outliers
rownames(outlier_records) <- NULL


# =============================================================================
# 7. Imputate
# =============================================================================

# Initialize imputation records
imputed_records <- data.frame(
  Sample = character(0),
  Feature = character(0),
  Method = character(0),
  Value = numeric(0),
  stringsAsFactors = FALSE
)

# ===============================================
# 7.1. Identify missing values
# ===============================================

if (impute_method != "none") {

  missing_count <- sum(is.na(norm_matrix))

  if (missing_count > 0L) {

    # Generate random values once for all features
    gaussian_random_values <- NULL

    if (identical(impute_method, "gaussian")) {

      gaussian_random_values <- .with_seed(
        seed = seed,
        code = function() {
          stats::rnorm(missing_count)
        }
      )

    }

    random_index <- 1L

    # ---------------------------------------------
    # 7.1.1. Impute missing values by feature
    # ---------------------------------------------

    for (j in seq_len(ncol(norm_matrix))) {

      feature_values <- norm_matrix[, j]

      missing_idx <- which(is.na(feature_values))

      # Skip features without missing values
      if (length(missing_idx) == 0L) {
        next
      }

      observed_values <- feature_values[
        !is.na(feature_values)
      ]

      # Require observed values for imputation
      if (length(observed_values) == 0L) {
        stop(
          sprintf(
            "Cannot impute feature '%s': all values are missing.",
            colnames(norm_matrix)[j]
          ),
          call. = FALSE
        )
      }

      # ---------------------------------------------
      # 7.1.2. Half minimum
      # ---------------------------------------------

      if (impute_method == "half_min") {

        positive_values <- observed_values[
          observed_values > 0
        ]

        if (length(positive_values) == 0L) {
          stop(
            sprintf(
              paste0(
                "Cannot apply half_min to feature '%s': ",
                "no positive observed values available."
              ),
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        imputed_value <- min(positive_values) / 2

        norm_matrix[missing_idx, j] <- imputed_value

      }

      # ---------------------------------------------
      # 7.1.3. Minimum
      # ---------------------------------------------

      if (impute_method == "min") {

        positive_values <- observed_values[
          observed_values > 0
        ]

        if (length(positive_values) == 0L) {
          stop(
            sprintf(
              paste0(
                "Cannot apply min to feature '%s': ",
                "no positive observed values available."
              ),
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        imputed_value <- min(positive_values)

        norm_matrix[missing_idx, j] <- imputed_value

      }

      # ---------------------------------------------
      # 7.1.4. Gaussian
      # ---------------------------------------------

      if (impute_method == "gaussian") {

        if (any(observed_values <= 0)) {
          stop(
            sprintf(
              paste0(
                "Cannot apply gaussian imputation to feature '%s': ",
                "all observed values must be positive."
              ),
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        # Transform observed values to log2 scale
        log_values <- log2(observed_values)

        if (length(log_values) < 2L) {
          stop(
            sprintf(
              paste0(
                "Cannot apply gaussian imputation to feature '%s': ",
                "at least two observed values are required."
              ),
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        log_mean <- mean(log_values)
        log_sd <- stats::sd(log_values)

        if (!is.finite(log_sd) || log_sd == 0) {
          stop(
            sprintf(
              paste0(
                "Cannot apply gaussian imputation to feature '%s': ",
                "log2 standard deviation is zero or undefined."
              ),
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        # Define left-shifted Gaussian distribution
        impute_mean <- log_mean -
          impute_shift * log_sd

        impute_sd <- impute_scale * log_sd

        # Generate imputed values on log2 scale
        n_missing <- length(missing_idx)

        random_indices <- seq.int(
          from = random_index,
          length.out = n_missing
        )

        imputed_log_values <- impute_mean +
          impute_sd * gaussian_random_values[random_indices]

        random_index <- random_index + n_missing

        # Return imputed values to original scale
        imputed_values <- 2^imputed_log_values

        if (any(!is.finite(imputed_values)) ||
            any(imputed_values <= 0)) {
          stop(
            sprintf(
              "Invalid gaussian imputation values generated for feature '%s'.",
              colnames(norm_matrix)[j]
            ),
            call. = FALSE
          )
        }

        norm_matrix[missing_idx, j] <- imputed_values

      }

      # ---------------------------------------------
      # 7.1.5. Record imputed observations
      # ---------------------------------------------

      imputed_records <- rbind(
        imputed_records,
        data.frame(
          Sample = rownames(norm_matrix)[missing_idx],
          Feature = colnames(norm_matrix)[j],
          Method = impute_method,
          Value = norm_matrix[missing_idx, j],
          stringsAsFactors = FALSE
        )
      )
    }

    if (verbose) {
      message(
        nrow(imputed_records),
        " missing value(s) imputed using '",
        impute_method,
        "'."
    )
    }

  } else {

    if (verbose) {
      message(
        "No missing values detected. Imputation was not necessary."
    )
    }
  }
}

# Reset rownames after recording imputed values
rownames(imputed_records) <- NULL

# =============================================================================
# 8. Normalization
# =============================================================================

# Normalization tracking initialization
normalization_factors <- NULL
reference_distribution <- NULL
reference_median <- NULL
reference_spectrum <- NULL
feature_means <- NULL
feature_sds <- NULL
pareto_factors <- NULL

# -----------------------------------------------
# 8.0.1. Method = none
# -----------------------------------------------

if (method == "none") {

  if (verbose) {
    message("No mathematical transformation applied.")
  }

} else if (method %in% c("log2", "log10")) {

  # Validate observed values
  observed_values <- norm_matrix[!is.na(norm_matrix)]

  if (any(observed_values < 0)) {
    stop(
      "Log transformation cannot be applied to negative values."
    )
  }

  # Handle zero values and pseudo-count
  if (any(observed_values == 0) && is.null(pseudo_count)) {
    stop(
      paste0(
        "Zero values were detected. ",
        "Please provide a positive 'pseudo_count' ",
        "to perform the log transformation."
      )
    )
  }

  if (!is.null(pseudo_count)) {

    norm_matrix[!is.na(norm_matrix)] <-
      norm_matrix[!is.na(norm_matrix)] + pseudo_count
  }

  # Validate values before transformation
  observed_values <- norm_matrix[!is.na(norm_matrix)]

  if (any(observed_values <= 0)) {
    stop(
      "All observed values must be positive before log transformation."
    )
  }

  # -----------------------------------------------
  # 8.0.2. Method = none
  # -----------------------------------------------

  # Apply logarithmic transformation
  if (method == "log2") {
    norm_matrix <- log2(norm_matrix)
  } else {
    norm_matrix <- log10(norm_matrix)
  }

  # Validate transformed values
  transformed_values <- norm_matrix[!is.na(norm_matrix)]

  if (any(!is.finite(transformed_values))) {
    stop(
      "Log transformation produced non-finite values."
    )
  }

  if (verbose) {
    message(
      sprintf(
        "%s transformation applied successfully.",
        method
    )
    )
  }
}

# ===============================================
# 8.1 Between-sample normalization
# ===============================================

# -----------------------------------------------
# 8.1.1. Method = median
# -----------------------------------------------

if (method == "median") {

  # Calculate sample medians
  sample_medians <- apply(
    norm_matrix,
    1,
    median,
    na.rm = TRUE
  )

  # Validate sample medians
  if (any(!is.finite(sample_medians)) ||
      any(sample_medians <= 0)) {

    stop(
      paste0(
        "Median normalization requires positive, ",
        "finite sample medians."
      )
    )
  }

  # Calculate global reference median
  reference_median <- median(sample_medians)

  # Calculate normalization factors
  normalization_factors <- reference_median / sample_medians

  names(normalization_factors) <- rownames(norm_matrix)

  # Normalize samples
  norm_matrix <- norm_matrix *
    normalization_factors

  if (verbose) {
    message("Median normalization applied successfully.")
  }

  # -----------------------------------------------
  # 8.1.2. Method = quantile
  # -----------------------------------------------

} else if (method == "quantile") {

  # Quantile normalization requires complete data
  if (anyNA(norm_matrix)) {
    stop(
      paste0(
        "Quantile normalization requires a complete matrix. ",
        "Please enable imputation or select another method."
      )
    )
  }

  # Sort values within each sample
  sorted_matrix <- t(
    vapply(
      seq_len(nrow(norm_matrix)),
      function(i) {
        sort(norm_matrix[i, ])
      },
      numeric(ncol(norm_matrix))
    )
  )

  # Calculate mean reference distribution
  reference_distribution <- colMeans(sorted_matrix)

  # Initialize normalized matrix
  quantile_matrix <- norm_matrix

  # Map normalized values back to original feature positions
  for (i in seq_len(nrow(norm_matrix))) {

    sample_values <- norm_matrix[i, ]

    sorted_indices <- order(sample_values)

    sorted_values <- sample_values[sorted_indices]

    tie_groups <- rle(sorted_values)

    group_end <- cumsum(tie_groups$lengths)

    group_start <- group_end - tie_groups$lengths + 1L

    mapped_values <- vapply(
      seq_along(tie_groups$lengths),
      function(k) {
        mean(
          reference_distribution[
            group_start[k]:group_end[k]
          ]
        )
      },
      numeric(1)
    )

    quantile_matrix[i, sorted_indices] <- rep(
      mapped_values,
      tie_groups$lengths
    )
  }

  norm_matrix <- quantile_matrix

  message("Quantile normalization applied successfully.")

  # -----------------------------------------------
  # 8.1.3. Method = pqn
  # -----------------------------------------------

} else if (method == "pqn") {

  # Validate observed values
  observed_values <- norm_matrix[!is.na(norm_matrix)]

  if (any(observed_values < 0)) {
    stop(
      "PQN normalization cannot be applied to negative values."
    )
  }

  # Calculate reference spectrum
  reference_spectrum <- apply(
    norm_matrix,
    2,
    median,
    na.rm = TRUE
  )

  # Identify valid reference features
  valid_reference <- is.finite(reference_spectrum) &
    reference_spectrum > 0

  if (!any(valid_reference)) {
    stop(
      "PQN normalization requires at least one positive reference feature."
    )
  }

  # Calculate sample-specific dilution factors
  normalization_factors <- numeric(nrow(norm_matrix))

  for (i in seq_len(nrow(norm_matrix))) {

    sample_values <- norm_matrix[i, valid_reference]

    reference_values <- reference_spectrum[valid_reference]

    valid_quotients <- is.finite(sample_values) &
      !is.na(sample_values)

    quotients <- sample_values[valid_quotients] /
      reference_values[valid_quotients]

    if (length(quotients) == 0) {
      stop(
        sprintf(
          "PQN could not calculate a dilution factor for sample '%s'.",
          rownames(norm_matrix)[i]
        )
      )
    }

    normalization_factors[i] <- median(quotients)
  }

  # Validate normalization factors
  if (any(!is.finite(normalization_factors)) ||
      any(normalization_factors <= 0)) {

    stop(
      "PQN produced invalid normalization factors."
    )
  }

  # Normalize samples
  norm_matrix <- norm_matrix /
    normalization_factors

  if (verbose) {
    message("PQN normalization applied successfully.")
  }
}

# ===============================================
# 8.2. FEATURE SCALING
# ===============================================

# -----------------------------------------------
# 8.2.1. Method = autoscale / pareto
# -----------------------------------------------

if (method %in% c("autoscale", "pareto")) {

  # Calculate feature means and standard deviations
  feature_means <- colMeans(
    norm_matrix,
    na.rm = TRUE
  )

  feature_sds <- apply(
    norm_matrix,
    2,
    sd,
    na.rm = TRUE
  )

  # Identify features with insufficient observations
  insufficient_features <- names(feature_sds)[
    colSums(!is.na(norm_matrix)) < 2
  ]

  if (length(insufficient_features) > 0) {
    stop(
      paste0(
        "Scaling requires at least two observed values per feature. ",
        "Insufficient features: ",
        paste(insufficient_features, collapse = ", ")
      )
    )
  }

  # Identify features with invalid or zero standard deviations
  invalid_features <- names(feature_sds)[
    !is.finite(feature_sds) | feature_sds <= 0
  ]

  if (length(invalid_features) > 0) {
    stop(
      paste0(
        "Scaling cannot be applied to features with zero or ",
        "invalid standard deviations: ",
        paste(invalid_features, collapse = ", ")
      )
    )
  }

  # Apply feature scaling
  if (method == "autoscale") {

    norm_matrix <- sweep(
      norm_matrix,
      2,
      feature_means,
      FUN = "-"
    )

    norm_matrix <- sweep(
      norm_matrix,
      2,
      feature_sds,
      FUN = "/"
    )

  } else {

    # Pareto factors
    pareto_factors <- sqrt(feature_sds)

    norm_matrix <- sweep(
      norm_matrix,
      2,
      feature_means,
      FUN = "-"
    )

    norm_matrix <- sweep(
      norm_matrix,
      2,
      pareto_factors,
      FUN = "/"
    )
  }

  # Validate transformed values
  transformed_values <- norm_matrix[!is.na(norm_matrix)]

  if (any(!is.finite(transformed_values))) {
    stop(
      paste0(
        method,
        " scaling produced non-finite values."
      )
    )
  }

  if (verbose) {
    message(
      sprintf(
        "%s scaling applied successfully.",
        method
    )
  )
  }
}

# =============================================================================
# 9. Build normalized object
# =============================================================================

# Processing overview
processing_info <- list(
  method = method,
  original_dimensions = original_dimensions,
  final_dimensions = dim(norm_matrix),
  original_samples = original_dimensions[1],
  original_features = original_dimensions[2],
  final_samples = nrow(norm_matrix),
  final_features = ncol(norm_matrix)
)

# Normalization information
normalization_info <- list(
  method = method,
  pseudo_count = pseudo_count,
  reference_median = reference_median,
  normalization_factors = normalization_factors,
  reference_distribution = reference_distribution,
  reference_spectrum = reference_spectrum,
  feature_means = feature_means,
  feature_sds = feature_sds,
  pareto_factors = pareto_factors
)

# Filtering information
filtering_info <- list(
  remove_zeros = remove_zeros,
  removed_zeros = removed_zeros,
  n_removed_zeros = length(removed_zeros),
  max_missing_prop_per_group = max_missing_prop_per_group,
  removed_missing = removed_missing,
  n_removed_missing = length(removed_missing),
  removed_features = removed_features,
  n_removed_features = length(removed_features)
)

# Outlier detection information
outlier_info <- list(
  enabled = outlier_method != "none",
  method = outlier_method,
  threshold = if (outlier_method != "none") {
    outlier_threshold
  } else {
    NULL
  },
  n_detected = nrow(outlier_records)
)

# Imputation information
imputation_info <- list(
  enabled = impute_method != "none",
  method = impute_method,
  shift = if (identical(impute_method, "gaussian")) {
    impute_shift
  } else {
    NULL
  },
  scale = if (identical(impute_method, "gaussian")) {
    impute_scale
  } else {
    NULL
  },
  seed = if (identical(impute_method, "gaussian")) {
    seed
  } else {
    NULL
  },
  n_imputed = nrow(imputed_records)
)

# Build normalized object
obj <- list(
  timestamp = Sys.time(),
  feature_matrix = norm_matrix,
  metadata = metadata,
  sample_col = sample_col,
  group_col = group_col,
  platform = platform,
  measurement_type = measurement_type,
  feature_names = colnames(norm_matrix),
  processing_info = processing_info,
  normalization_info = normalization_info,
  filtering_info = filtering_info,
  outlier_info = outlier_info,
  imputation_info = imputation_info,
  outlier_records = outlier_records,
  imputed_records = imputed_records
)

class(obj) <- "normalized_data"

# =============================================================================
# 10. Attach to project
# =============================================================================

proj <- .attach_to_project(
  proj = proj,
  obj = obj,
  slot = "data",
  subtype = "normalized_data"
)

# =============================================================================
# 11. Console return
# =============================================================================

if (verbose) {

.print_header("Metabol Normalization")

# Processing overview
.print_block("Processing Overview", function() {

  cat("Method:              ", method, "\n")
  cat("Samples:             ", nrow(norm_matrix), "\n")
  cat("Features:            ", ncol(norm_matrix), "\n")

})

# Data processing
.print_block("Data Processing", function() {

  cat("Features removed:    ", length(removed_features), "\n")
  cat("Outliers detected:   ", nrow(outlier_records), "\n")

  cat(
    "Imputation:          ",
    if (is.null(impute_method)) "none" else impute_method,
    "\n"
  )

  if (identical(impute_method, "gaussian")) {

    cat("Imputation shift:    ", impute_shift, "\n")
    cat("Imputation scale:    ", impute_scale, "\n")
    cat(
      "Random seed:         ",
      if (is.null(seed)) "unset" else seed,
      "\n"
    )

  }

  cat("Values imputed:      ", nrow(imputed_records), "\n")

})

}

# =============================================================================
# 12. Return
# =============================================================================

invisible(proj)

}
