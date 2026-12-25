# =============================================================================
# AUXILIARY PLS-DA AND OPLS-DA FUNCTIONS
# =============================================================================

# =============================================================================
# Prepare metabol data
# =============================================================================

.prepare_metabol_model_data <- function(
  project,
  group_col = NULL
) {

# ===============================================
# Validate project
# ===============================================

if (!inherits(project, "metabol_project")) {
  stop(
    "'project' must be a metabol_project object.",
    call. = FALSE
  )
}

if (is.null(project$data$normalized_data)) {
  stop(
    "No normalized metabolomics data found. Run metabol_normalize() first.",
    call. = FALSE
  )
}

# ===============================================
# Retrieve normalized data
# ===============================================

normalized_data <- .get_normalized_data(project)

if (!inherits(normalized_data, "normalized_data")) {
  stop(
    "Invalid normalized data object found in project.",
    call. = FALSE
  )
}

feature_matrix <- normalized_data$feature_matrix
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

# ===============================================
# Validate feature matrix
# ===============================================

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
    paste0(
      "Normalized feature_matrix must contain at least ",
      "two samples and two features."
    ),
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
    paste0(
      "Normalized feature_matrix must contain valid, ",
      "unique sample identifiers in its rownames."
    ),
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
    paste0(
      "Normalized feature_matrix must contain valid, ",
      "unique feature names."
    ),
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

# Missing values
if (anyNA(feature_matrix)) {
  n_missing <- sum(is.na(feature_matrix))

  stop(
    sprintf(
      paste0(
        "The normalized feature matrix contains %d missing values. ",
        "Resolve missing values using metabol_normalize() ",
        "before running multivariate analysis."
      ),
      n_missing
    ),
    call. = FALSE
  )
}

# ===============================================
# Validate metadata
# ===============================================

if (is.null(metadata) || !is.data.frame(metadata)) {
  stop(
    "Normalized metadata must be a data.frame.",
    call. = FALSE
  )
}

if (nrow(metadata) != nrow(feature_matrix)) {
  stop(
    paste0(
      "Normalized metadata and feature_matrix have ",
      "different numbers of samples."
    ),
    call. = FALSE
  )
}

if (!is.null(sample_col) &&
    (!is.character(sample_col) ||
     length(sample_col) != 1L ||
     is.na(sample_col) ||
     !sample_col %in% colnames(metadata))) {
  stop(
    "Invalid sample identifier column found in normalized metadata.",
    call. = FALSE
  )
}

if (is.null(rownames(metadata)) ||
    !identical(rownames(metadata), sample_ids)) {
  stop(
    paste0(
      "Normalized metadata rownames must match the sample ",
      "identifiers and order in feature_matrix."
    ),
    call. = FALSE
  )
}

# ===============================================
# Validate grouping variable
# ===============================================

if (is.null(group_col)) {
  stop(
    paste0(
      "No grouping variable specified. Provide 'group_col' ",
      "or define a grouping variable during metabol_import()."
    ),
    call. = FALSE
  )
}

if (!is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    trimws(group_col) == "") {
  stop(
    "'group_col' must be a single non-empty character string.",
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

group_values <- as.character(metadata[[group_col]])

if (anyNA(group_values) ||
    any(trimws(group_values) == "")) {
  stop(
    paste0(
      "The grouping variable contains missing or empty values. ",
      "Resolve these observations before running multivariate analysis."
    ),
    call. = FALSE
  )
}

group_values <- factor(
  group_values,
  levels = unique(group_values)
)

group_levels <- levels(group_values)
n_groups <- length(group_levels)

if (n_groups < 2L) {
  stop(
    "Multivariate classification requires at least two distinct groups.",
    call. = FALSE
  )
}

group_counts <- table(group_values)

group_distribution <- data.frame(
  Group = names(group_counts),
  N = as.integer(group_counts),
  stringsAsFactors = FALSE
)

# ===============================================
# Record dataset dimensions
# ===============================================

n_samples <- nrow(feature_matrix)
n_features <- ncol(feature_matrix)

# ===============================================
# Return prepared data
# ===============================================

return(
  list(
    normalized_data = normalized_data,
    feature_matrix = feature_matrix,
    metadata = metadata,
    sample_col = sample_col,
    group_col = group_col,
    group_values = group_values,
    group_levels = group_levels,
    group_counts = group_counts,
    group_distribution = group_distribution,
    normalization_method = normalization_method,
    sample_ids = sample_ids,
    feature_ids = feature_ids,
    n_samples = n_samples,
    n_features = n_features
  )
)

}

# =============================================================================
# Match metabolomics group colors
# =============================================================================

.match_metabol_group_colors <- function(
    group_colors,
    group_levels
) {

  if (is.null(group_colors)) {
    return(NULL)
  }

  # Validate color vector
  if (!is.character(group_colors) ||
      length(group_colors) == 0L ||
      anyNA(group_colors) ||
      any(trimws(group_colors) == "")) {
    stop(
      "'group_colors' must be a non-empty character vector.",
      call. = FALSE
    )
  }

  # Validate color specifications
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

  # Named colors
  if (!is.null(names(group_colors))) {

    if (anyNA(names(group_colors)) ||
        any(trimws(names(group_colors)) == "") ||
        anyDuplicated(names(group_colors))) {
      stop(
        "Named 'group_colors' must have unique, non-empty names.",
        call. = FALSE
      )
    }

    missing_groups <- setdiff(
      group_levels,
      names(group_colors)
    )

    extra_groups <- setdiff(
      names(group_colors),
      group_levels
    )

    if (length(missing_groups) > 0L ||
        length(extra_groups) > 0L) {
      stop(
        paste0(
          "'group_colors' names must match the observed group levels. ",
          "Missing: ",
          paste(missing_groups, collapse = ", "),
          ". Extra: ",
          paste(extra_groups, collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }

    group_colors <- group_colors[group_levels]

  } else {

    if (length(group_colors) != length(group_levels)) {
      stop(
        sprintf(
          "'group_colors' must contain exactly one color per group (%d).",
          length(group_levels)
        ),
        call. = FALSE
      )
    }

    names(group_colors) <- group_levels
  }

  return(group_colors)
}

# =============================================================================
# Calculate metrics
# =============================================================================
#' @keywords internal

.calculate_metrics <- function(reference, predicted, levels) {

  reference <- factor(reference, levels = levels)
  predicted <- factor(predicted, levels = levels)

  confusion <- table(
    Reference = reference,
    Predicted = predicted
  )

  true_positive <- diag(confusion)

  false_negative <- rowSums(confusion) - true_positive
  false_positive <- colSums(confusion) - true_positive

  sensitivity <- true_positive / (
    true_positive + false_negative
  )

  precision <- true_positive / (
    true_positive + false_positive
  )

  f1 <- 2 * precision * sensitivity / (
    precision + sensitivity
  )

  # Handle undefined metrics
  sensitivity[!is.finite(sensitivity)] <- NA_real_
  precision[!is.finite(precision)] <- NA_real_
  f1[!is.finite(f1)] <- 0

  accuracy <- sum(true_positive) / sum(confusion)

  balanced_accuracy <- mean(
    sensitivity,
    na.rm = TRUE
  )

  macro_f1 <- mean(
    f1,
    na.rm = TRUE
  )

  metrics <- data.frame(
    Accuracy = accuracy,
    Balanced_accuracy = balanced_accuracy,
    BER = 1 - balanced_accuracy,
    Macro_F1 = macro_f1,
    stringsAsFactors = FALSE
  )

  list(
    metrics = metrics,
    confusion_matrix = confusion,
    class_metrics = data.frame(
      Group = levels,
      Sensitivity = as.numeric(sensitivity),
      Precision = as.numeric(precision),
      F1 = as.numeric(f1),
      stringsAsFactors = FALSE
    )
  )
}

# =============================================================================
# Extract plsda classes
# =============================================================================
#' @keywords internal

.extract_plsda_classes <- function(prediction, ncomp, n_samples) {

  predicted_class <- prediction$class

  # Extract the requested distance method
  if (is.list(predicted_class)) {

    if (!"max.dist" %in% names(predicted_class)) {
      stop(
        "The 'max.dist' prediction method was not returned by mixOmics.",
        call. = FALSE
      )
    }

    predicted_class <- predicted_class[["max.dist"]]
  }

  # Validate prediction structure
  if (!is.matrix(predicted_class)) {
    stop(
      "Unexpected prediction structure returned by mixOmics.",
      call. = FALSE
    )
  }

  if (nrow(predicted_class) != n_samples) {
    stop(
      "The number of predicted samples does not match the expected number.",
      call. = FALSE
    )
  }

  if (ncomp > ncol(predicted_class)) {
    stop(
      "The requested component is not available in the prediction matrix.",
      call. = FALSE
    )
  }

  # Extract predicted classes for the requested component
  predicted_class <- predicted_class[, ncomp]

  predicted_class <- as.character(predicted_class)

  if (anyNA(predicted_class)) {
    stop(
      "Missing predicted class labels returned by mixOmics.",
      call. = FALSE
    )
  }

  predicted_class
}

# =============================================================================
# Run repeated plsda cv
# =============================================================================
#' @keywords internal

.run_repeated_plsda_cv <- function(
    X,
    Y,
    ncomp,
    n_folds,
    n_repeats,
    scale,
    seed
) {

  group_levels <- levels(Y)

  .with_seed(
    seed,
    function() {

      predictions <- matrix(
        NA_character_,
        nrow = nrow(X),
        ncol = n_repeats,
        dimnames = list(
          rownames(X),
          paste0("Repeat_", seq_len(n_repeats))
        )
      )

      metrics <- vector(
        "list",
        length = n_repeats
      )

      confusion_matrices <- vector(
        "list",
        length = n_repeats
      )

      for (repeat_idx in seq_len(n_repeats)) {

        # Assign stratified folds
        fold_id <- integer(
          length = nrow(X)
        )

        for (group in group_levels) {

          group_indices <- which(
            Y == group
          )

          group_folds <- sample(
            rep(
              seq_len(n_folds),
              length.out = length(group_indices)
            )
          )

          fold_id[group_indices] <- group_folds
        }

        repeat_predictions <- rep(
          NA_character_,
          nrow(X)
        )

        for (fold in seq_len(n_folds)) {

          validation_indices <- which(
            fold_id == fold
          )

          fold_train_indices <- which(
            fold_id != fold
          )

          X_train <- X[
            fold_train_indices,
            ,
            drop = FALSE
          ]

          X_validation <- X[
            validation_indices,
            ,
            drop = FALSE
          ]

          Y_train <- droplevels(
            Y[fold_train_indices]
          )

          # Remove zero-variance features using fold training data
          fold_variance <- apply(
            X_train,
            2,
            stats::var
          )

          fold_features <- names(fold_variance)[
            is.finite(fold_variance) &
              fold_variance > 0
          ]

          X_train <- X_train[
            ,
            fold_features,
            drop = FALSE
          ]

          X_validation <- X_validation[
            ,
            fold_features,
            drop = FALSE
          ]

          # Validate fold model dimensions
          fold_max_components <- min(
            ncol(X_train),
            nrow(X_train) - 1L
          )

          if (ncol(X_train) < 2L ||
              ncomp > fold_max_components) {

            stop(
              paste0(
                "Insufficient training data in cross-validation fold ",
                fold,
                " of repetition ",
                repeat_idx,
                " to fit the requested PLS-DA model. ",
                "Consider reducing 'ncomp' or 'n_folds'."
              ),
              call. = FALSE
            )
          }

          # Fit fold model
          fold_model <- mixOmics::plsda(
            X = X_train,
            Y = Y_train,
            ncomp = ncomp,
            scale = scale
          )

          # Predict validation samples
          fold_prediction <- stats::predict(
            fold_model,
            newdata = X_validation,
            dist = "max.dist"
          )

          repeat_predictions[validation_indices] <-
            .extract_plsda_classes(
              prediction = fold_prediction,
              ncomp = ncomp,
              n_samples = length(validation_indices)
            )
        }

        if (anyNA(repeat_predictions)) {
          stop(
            "Incomplete out-of-fold predictions detected.",
            call. = FALSE
          )
        }

        predictions[, repeat_idx] <- repeat_predictions

        repeat_performance <- .calculate_metrics(
          reference = Y,
          predicted = repeat_predictions,
          levels = group_levels
        )

        metrics[[repeat_idx]] <- repeat_performance$metrics

        confusion_matrices[[repeat_idx]] <-
          repeat_performance$confusion_matrix
      }

      list(
        predictions = predictions,
        metrics = metrics,
        confusion_matrices = confusion_matrices
      )
    }
  )
}

# =============================================================================
# Plot PLS-DA cross-validation forest plot
# =============================================================================
#' @keywords internal

.plot_plsda_cv <- function(
  cv_plot_data,
  n_folds,
  n_repeats
) {

# ===============================================
# Validate input
# ===============================================

required_cols <- c(
  "Metric",
  "Value"
)

if (
  !is.data.frame(cv_plot_data) ||
  !all(required_cols %in% names(cv_plot_data))
) {
  stop(
    "'cv_plot_data' must contain Metric and Value columns.",
    call. = FALSE
  )
}

if (
  nrow(cv_plot_data) == 0L ||
  !is.numeric(cv_plot_data$Value) ||
  any(!is.finite(cv_plot_data$Value))
) {
  stop(
    "'cv_plot_data$Value' must contain finite numeric values.",
    call. = FALSE
  )
}

if (any(cv_plot_data$Value < 0 | cv_plot_data$Value > 1)) {
  stop(
    "Cross-validation metrics must be between 0 and 1.",
    call. = FALSE
  )
}

# ===============================================
# Calculate metric summaries
# ===============================================

metric_summary <- lapply(
  split(cv_plot_data$Value, cv_plot_data$Metric),
  function(x) {

    data.frame(
      Mean = mean(x),
      SD = stats::sd(x),
      Lower = mean(x) - stats::sd(x),
      Upper = mean(x) + stats::sd(x),
      n = length(x)
    )

  }
)

plot_data <- do.call(
  rbind,
  metric_summary
)

plot_data$Metric <- rownames(plot_data)
rownames(plot_data) <- NULL

# ===============================================
# Define metric labels and ordering
# ===============================================

metric_labels <- c(
  Accuracy = "Accuracy",
  Balanced_accuracy = "Balanced Accuracy",
  BER = "Balanced Error Rate",
  Macro_F1 = "Macro-F1"
)

plot_data$Label <- ifelse(
  plot_data$Metric %in% names(metric_labels),
  unname(metric_labels[plot_data$Metric]),
  plot_data$Metric
)

metric_order <- c(
  "Accuracy",
  "Balanced_accuracy",
  "Macro_F1",
  "BER"
)

plot_data$Label <- factor(
  plot_data$Label,
  levels = rev(
    unname(metric_labels[metric_order])
  )
)

# ===============================================
# Build forest plot
# ===============================================

ggplot2::ggplot(
  plot_data,
  ggplot2::aes(
    x = .data$Mean,
    y = .data$Label
  )
) +

  # Standard deviation intervals
  ggplot2::geom_segment(
    ggplot2::aes(
      x = .data$Lower,
      xend = .data$Upper,
      y = .data$Label,
      yend = .data$Label
    ),
    linewidth = 1,
    color = "steelblue"
  ) +

  # Point estimates
  ggplot2::geom_point(
    size = 3,
    color = "steelblue"
  ) +

  # Performance range
  ggplot2::coord_cartesian(
    xlim = c(0, 1)
  ) +

  # Plot theme
  ggplot2::theme_bw(
    base_size = 12
  ) +

  # Labels
  ggplot2::labs(
    title = "Cross-validation Performance",
    x = "Performance",
    y = NULL
  ) +

  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(
      color = "black"
    )
  )
}

# =============================================================================
# Plot PLS-DA permutation test
# =============================================================================
#' @keywords internal

.plot_plsda_permutation <- function(
  permutation_accuracy,
  observed_accuracy,
  p_value,
  n_permutations
) {

# ===============================================
# Validate input
# ===============================================

if (
  !is.numeric(permutation_accuracy) ||
  length(permutation_accuracy) == 0L ||
  any(!is.finite(permutation_accuracy))
) {
  stop(
    "'permutation_accuracy' must contain finite numeric values.",
    call. = FALSE
  )
}

if (
  length(observed_accuracy) != 1L ||
  !is.numeric(observed_accuracy) ||
  !is.finite(observed_accuracy) ||
  observed_accuracy < 0 ||
  observed_accuracy > 1
) {
  stop(
    "'observed_accuracy' must be a single value between 0 and 1.",
    call. = FALSE
  )
}

if (
  length(p_value) != 1L ||
  !is.numeric(p_value) ||
  !is.finite(p_value) ||
  p_value < 0 ||
  p_value > 1
) {
  stop(
    "'p_value' must be a single value between 0 and 1.",
    call. = FALSE
  )
}

perm_df <- data.frame(
  Balanced_accuracy = permutation_accuracy
)

p_value_label <- format.pval(
  p_value,
  digits = 3,
  eps = 1 / (n_permutations + 1)
)

# ===============================================
# Generate plot
# ===============================================

ggplot2::ggplot(
  perm_df,
  ggplot2::aes(x = .data$Balanced_accuracy)
) +

  ggplot2::geom_histogram(
    bins = 30,
    fill = "lightblue",
    color = "white"
  ) +

  ggplot2::geom_vline(
    xintercept = observed_accuracy,
    color = "red",
    linewidth = 1,
    linetype = "dashed"
  ) +

  # Observed balanced accuracy annotation
  ggplot2::annotate(
    "label",
    x = -Inf,
    y = Inf,
    label = paste0(
      "Observed = ",
      sprintf("%.3f", observed_accuracy)
    ),
    hjust = 0,
    vjust = 1.2,
    size = 3,
    fill = "white",
    color = "black"
  ) +

  # Empirical p-value annotation
  ggplot2::annotate(
    "label",
    x = -Inf,
    y = Inf,
    label = paste0(
      "p = ",
      p_value_label
    ),
    hjust = 0,
    vjust = 2.5,
    size = 3,
    fill = "white",
    color = "black"
  ) +

  ggplot2::labs(
    title = "Permutation Test",
    x = "Balanced Accuracy",
    y = "Frequency"
  ) +

  ggplot2::theme_bw(
    base_size = 12
  )
}

# =============================================================================
# Extract and standardize VIP scores
# =============================================================================
#' @keywords internal

.extract_metabol_vip <- function(
    analysis,
    method,
    component = 1,
    vip_type = "predictive"
) {

  # ===============================================
  # Validate method
  # ===============================================

  method <- match.arg(
    method,
    choices = c("plsda", "oplsda")
  )

  # ===============================================
  # Extract PLS-DA VIP
  # ===============================================

  if (method == "plsda") {

    vip_table <- analysis$vip$table

    if (is.null(vip_table) ||
        !is.data.frame(vip_table) ||
        !all(c("Feature", "Component", "VIP") %in% colnames(vip_table))) {

      stop(
        "Invalid PLS-DA VIP structure. Expected columns: Feature, Component and VIP.",
        call. = FALSE
      )
    }

    component_name <- paste0("comp", component)

    available_components <- unique(
      as.character(vip_table$Component)
    )

    if (!component_name %in% available_components) {

      stop(
        sprintf(
          "Component %s not found. Available components: %s.",
          component_name,
          paste(available_components, collapse = ", ")
        ),
        call. = FALSE
      )

    }

    result <- vip_table[
      as.character(vip_table$Component) == component_name,
      c("Feature", "VIP"),
      drop = FALSE
    ]

    result$Component <- paste0("Component ", component)
    result$Type <- "predictive"

  }

  # ===============================================
  # Extract OPLS-DA VIP
  # ===============================================

  if (method == "oplsda") {

    vip_type <- match.arg(
      vip_type,
      choices = c("predictive", "orthogonal")
    )

    vip_table <- analysis$vip

    if (is.null(vip_table) || !is.data.frame(vip_table)) {
      stop(
        "No valid VIP table found in the OPLS-DA analysis.",
        call. = FALSE
      )
    }

    vip_column <- if (vip_type == "predictive") {
      "VIP_predictive"
    } else {
      "VIP_orthogonal"
    }

    if (!vip_column %in% colnames(vip_table)) {
      stop(
        sprintf(
          "Column '%s' not found in OPLS-DA VIP results.",
          vip_column
        ),
        call. = FALSE
      )
    }

    if (all(is.na(vip_table[[vip_column]]))) {
      stop(
        sprintf(
          "No %s VIP scores available in this OPLS-DA model.",
          vip_type
        ),
        call. = FALSE
      )
    }

    result <- data.frame(
      Feature = vip_table$Feature,
      VIP = vip_table[[vip_column]],
      Component = if (vip_type == "predictive") {
        "Predictive"
      } else {
        "Orthogonal"
      },
      Type = vip_type,
      stringsAsFactors = FALSE
    )

  }

  # ===============================================
  # Clean and order results
  # ===============================================

  result <- result[
    is.finite(result$VIP),
    ,
    drop = FALSE
  ]

  result <- result[
    order(result$VIP, decreasing = TRUE),
    ,
    drop = FALSE
  ]

  rownames(result) <- NULL

  if (nrow(result) == 0L) {
    stop(
      "No valid VIP scores available after filtering.",
      call. = FALSE
    )
  }

  result
}

# =============================================================================
# Prepare VIP data for visualization
# =============================================================================
#' @keywords internal

.prepare_metabol_vip_plot_data <- function(
    project,
    top_vip,
    group_col
) {

  # ===============================================
  # Retrieve normalized data
  # ===============================================

  normalized_data <- .get_normalized_data(project)

  if (is.null(normalized_data)) {
    stop(
      "No normalized data found in the project. Run metabol_normalize() first.",
      call. = FALSE
    )
  }

  feature_matrix <- normalized_data$feature_matrix
  metadata <- normalized_data$metadata
  sample_col <- normalized_data$sample_col

  # ===============================================
  # Validate data structures
  # ===============================================

  if (is.null(feature_matrix) || !is.matrix(feature_matrix)) {
    stop(
      "'feature_matrix' must be a matrix.",
      call. = FALSE
    )
  }

  if (!is.numeric(feature_matrix)) {
    stop(
      "'feature_matrix' must contain numeric values.",
      call. = FALSE
    )
  }

  if (is.null(rownames(feature_matrix)) ||
      anyNA(rownames(feature_matrix)) ||
      anyDuplicated(rownames(feature_matrix))) {
    stop(
      "'feature_matrix' must have unique, non-missing sample IDs as rownames.",
      call. = FALSE
    )
  }

  if (is.null(colnames(feature_matrix)) ||
      anyNA(colnames(feature_matrix)) ||
      anyDuplicated(colnames(feature_matrix))) {
    stop(
      "'feature_matrix' must have unique, non-missing feature names as colnames.",
      call. = FALSE
    )
  }

  if (is.null(metadata) || !is.data.frame(metadata)) {
    stop(
      "'metadata' must be a data.frame.",
      call. = FALSE
    )
  }

  if (!is.character(sample_col) ||
      length(sample_col) != 1L ||
      !sample_col %in% colnames(metadata)) {
    stop(
      "A valid 'sample_col' must be available in normalized data metadata.",
      call. = FALSE
    )
  }

  if (!is.character(group_col) ||
      length(group_col) != 1L ||
      !group_col %in% colnames(metadata)) {
    stop(
      "'group_col' must identify a valid metadata column.",
      call. = FALSE
    )
  }

  if (!is.data.frame(top_vip) ||
      !all(c("Feature", "VIP") %in% colnames(top_vip))) {
    stop(
      "'top_vip' must contain 'Feature' and 'VIP' columns.",
      call. = FALSE
    )
  }

  # ===============================================
  # Align metadata with feature matrix
  # ===============================================

  sample_ids <- rownames(feature_matrix)

  metadata_ids <- as.character(metadata[[sample_col]])

  if (anyNA(metadata_ids) || anyDuplicated(metadata_ids)) {
    stop(
      "Metadata sample IDs must be unique and non-missing.",
      call. = FALSE
    )
  }

  metadata_index <- match(sample_ids, metadata_ids)

  if (anyNA(metadata_index)) {
    stop(
      "Some samples in the feature matrix could not be matched to metadata.",
      call. = FALSE
    )
  }

  metadata <- metadata[metadata_index, , drop = FALSE]

  # ===============================================
  # Select VIP features
  # ===============================================

  # Ensure features as characters
  selected_features <- unique(as.character(top_vip$Feature))

  available_features <- selected_features[
    selected_features %in% colnames(feature_matrix)
  ]

  if (length(available_features) == 0L) {
    stop(
      "None of the selected VIP features were found in the normalized matrix.",
      call. = FALSE
    )
  }

  if (length(available_features) < length(selected_features)) {
    missing_features <- setdiff(
      selected_features,
      available_features
    )

    warning(
      sprintf(
        "%d selected VIP feature(s) were not found in the normalized matrix and were excluded.",
        length(missing_features)
      ),
      call. = FALSE
    )
  }

  # Preserve VIP ranking order
  top_vip <- top_vip[
    match(available_features, top_vip$Feature),
    ,
    drop = FALSE
  ]

  selected_matrix <- feature_matrix[
    ,
    available_features,
    drop = FALSE
  ]

  # ===============================================
  # Prepare grouping variable
  # ===============================================

  group <- metadata[[group_col]]

  if (anyNA(group)) {
    keep_samples <- !is.na(group)

    selected_matrix <- selected_matrix[
      keep_samples,
      ,
      drop = FALSE
    ]

    metadata <- metadata[
      keep_samples,
      ,
      drop = FALSE
    ]

    group <- group[keep_samples]
  }

  # Remove unused factors
  if (is.factor(group)) {
    group <- droplevels(group)
  } else {
    group <- factor(
      group,
      levels = unique(group)
    )
  }

  if (nlevels(group) < 2L) {
    stop(
      "At least two groups with non-missing samples are required for the VIP heatmap.",
      call. = FALSE
    )
  }

  # ===============================================
  # Calculate mean abundance per group
  # ===============================================

  group_levels <- levels(group)

  mean_matrix <- vapply(
    group_levels,
    function(current_group) {

      group_matrix <- selected_matrix[
        group == current_group,
        ,
        drop = FALSE
      ]

      colMeans(
        group_matrix,
        na.rm = TRUE
      )
    },
    numeric(ncol(selected_matrix))
  )

  if (is.null(dim(mean_matrix))) {
    mean_matrix <- matrix(
      mean_matrix,
      nrow = ncol(selected_matrix),
      dimnames = list(
        colnames(selected_matrix),
        group_levels
      )
    )
  } else {
    rownames(mean_matrix) <- colnames(selected_matrix)
    colnames(mean_matrix) <- group_levels
  }

  mean_matrix[!is.finite(mean_matrix)] <- NA_real_

  # ===============================================
  # Calculate Z-scores across groups
  # ===============================================

  zscore_matrix <- matrix(
    NA_real_,
    nrow = nrow(mean_matrix),
    ncol = ncol(mean_matrix),
    dimnames = dimnames(mean_matrix)
  )

  for (i in seq_len(nrow(mean_matrix))) {

    feature_values <- mean_matrix[i, ]

    feature_sd <- stats::sd(
      feature_values,
      na.rm = TRUE
    )

    if (is.finite(feature_sd) && feature_sd > 0) {

      feature_mean <- mean(
        feature_values,
        na.rm = TRUE
      )

      zscore_matrix[i, ] <- (
        feature_values - feature_mean
      ) / feature_sd
    }
  }

  # ===============================================
  # Convert heatmap data to long format
  # ===============================================

  heatmap_data <- data.frame(
    Feature = rep(
      rownames(zscore_matrix),
      times = ncol(zscore_matrix)
    ),
    Group = rep(
      colnames(zscore_matrix),
      each = nrow(zscore_matrix)
    ),
    Zscore = as.vector(zscore_matrix),
    MeanAbundance = as.vector(mean_matrix),
    stringsAsFactors = FALSE
  )

  # Preserve VIP ranking and group order
  heatmap_data$Feature <- factor(
    heatmap_data$Feature,
    levels = rev(available_features)
  )

  heatmap_data$Group <- factor(
    heatmap_data$Group,
    levels = group_levels
  )

  # ===============================================
  # Sample distribution
  # ===============================================

  sample_counts <- data.frame(
    Group = group_levels,
    N = as.integer(table(group)),
    stringsAsFactors = FALSE
  )

  # ===============================================
  # Return prepared data
  # ===============================================

  return(list(
    top_vip = top_vip,
    mean_matrix = mean_matrix,
    zscore_matrix = zscore_matrix,
    heatmap_data = heatmap_data,
    group_col = group_col,
    group_levels = group_levels,
    sample_counts = sample_counts,
    sample_col = sample_col,
    n_samples = nrow(selected_matrix)
  ))
}
