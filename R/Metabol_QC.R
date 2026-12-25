#' Perform quality control assessment of metabolomics data
#'
#' @description
#' Performs quality control (QC) assessment of normalized metabolomics data,
#' including abundance distribution analysis, sample-level descriptive
#' statistics, and pairwise sample correlation analysis.
#'
#' The resulting QC object is stored in the project's analyses slot and
#' includes summary statistics, diagnostic metrics, and plots.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data, generated using \code{metabol_normalize()}.
#'
#' @param corr_plot Character. Type of sample correlation heatmap to
#' generate:
#' \itemize{
#'  \item \code{"full"}: Displays the complete sample correlation matrix.
#'  \item \code{"lower_triangle"}: Displays only the lower triangle of the
#'  correlation matrix, including the diagonal.
#' }
#' Default is \code{"full"}.
#'
#' @param corr_method Character. Correlation method used to calculate
#' pairwise sample correlations:
#' \itemize{
#' \item \code{"pearson"}: Pearson product-moment correlation.
#' \item \code{"spearman"}: Spearman rank correlation.
#' \item \code{"kendall"}: Kendall rank correlation.
#' }
#' Correlations are calculated using pairwise complete observations.
#' Default is \code{"pearson"}.
#'
#' @param cluster_samples Logical. If \code{TRUE}, reorders samples in the
#' correlation heatmap using hierarchical clustering based on their pairwise
#' correlations. Clustering is performed only when all pairwise correlations
#' are defined. Otherwise, clustering is skipped and a warning is issued.
#' Default is \code{FALSE}.
#'
#' @param show_colnames Logical. If \code{TRUE}, displays sample names
#' on the heatmap x-axis. Default is \code{TRUE}.
#'
#' @param show_rownames Logical. If \code{TRUE}, displays sample names on the
#' heatmap y-axis. Default is \code{TRUE}.
#'
#' @param display_corr_values Logical. If \code{TRUE}, displays numerical
#' correlation coefficients inside the heatmap tiles. Default is \code{FALSE}.
#'
#' @param group_colors Optional character vector defining colors associated
#' with experimental groups. Named vectors explicitly map colors to group names,
#' whereas unnamed vectors assign colors according to the order of observed
#' groups in the metadata. The number of supplied colors must be sufficient for
#' all observed groups. Color names and hexadecimal color codes are accepted.
#' If \code{NULL} (default), colors are assigned automatically.
#' Requires group information in the normalized data.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated QC plots during
#' function execution. If \code{FALSE}, plots are still generated and stored in
#' the project but are not displayed. Default is \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a QC summary to the console,
#' including project overview, distribution assessment, sample correlation
#' statistics, and diagnostic information. Default is \code{TRUE}.
#'
#' @return
#' Return an updated \code{metabol_project} object containing QC results in
#' \code{project$analyses$qc}.
#'
#' The resulting \code{metabol_qc} object includes:
#' \itemize{
#'  \item \code{summary}: General QC summary, including the number of samples,
#'  features, missing values, and experimental groups.
#'  \item \code{qc_metrics}: Quantitative QC metrics, including sample-level
#'  abundance distributions, global distribution statistics, sample correlation
#'  matrices, and correlation summaries.
#'  \item \code{plots}: Generated QC plots, including abundance density
#'  distribution, sample-wise boxplots, and sample correlation heatmaps.
#'  \item \code{processing_info}: Information about the selected correlation
#'  method, heatmap configuration, clustering settings, and display options.
#' }
#'
#' @details
#' The function uses the normalized feature matrix stored in the project.
#' Samples must be represented in rows and features in columns. The original
#' normalized matrix is not modified.
#'
#' Sample metadata are optional. When available, metadata are aligned to the
#' sample order in the normalized feature matrix. If a grouping variable is
#' defined, group-dependent summaries and plot colors are generated
#' accordingly.
#'
#' Sample correlations are calculated using pairwise complete observations.
#' Each correlation is based only on features with observed values in both
#' samples. Pairs with fewer than two shared features or insufficient
#' variability are assigned \code{NA_real_}.
#'
#' Samples without sufficient variability are identified separately.
#' Undefined correlations are also recorded in the QC diagnostics.
#'
#' Global correlation summaries include the mean and standard deviation of
#' valid pairwise correlations, as well as the number of valid sample pairs.
#' When group information is available, within-group correlation summaries are
#' also calculated.
#'
#' Hierarchical clustering is applied to the sample correlation matrix using
#' complete linkage and a distance defined as \code{1 - correlation}.
#' Clustering requires all pairwise correlations to be defined. If undefined
#' correlations are present, clustering is skipped without preventing the
#' remaining QC analyses.
#'
#' The abundance distribution assessment includes density plots and sample-wise
#' boxplots. Boxplots represent the distribution of observed feature abundances
#' within each sample. Individual observations outside the whiskers are
#' displayed as outlier points according to the standard 1.5 interquartile
#' range criterion.
#'
#' The \code{plot} argument controls only whether generated plots are displayed
#' during execution. All generated plots are stored in the resulting QC object
#' regardless of this setting. Similarly, \code{verbose} controls console
#' output without affecting QC calculations or stored results.
#'
#' The function updates the project and records the QC operation in its log.
#' If QC results already exist, they are replaced by the newly generated
#' object.
#'
#' @examples
#' \dontrun{
#' # Perform QC assessment using default settings
#' my_project <- metabol_qc(
#'   project = my_project
#' )
#'
#' # Generate a lower-triangle correlation heatmap
#' my_project <- metabol_qc(
#'   project = my_project,
#'   corr_plot = "lower_triangle",
#'   corr_method = "spearman"
#' )
#'
#' # Apply hierarchical clustering and customize group colors
#' my_project <- metabol_qc(
#'   project = my_project,
#'   cluster_samples = TRUE,
#'   group_colors = c(
#'     Control = "red",
#'     Treatment = "blue"
#' )
#' )
#'
#' # Generate and store plots without displaying them
#' my_project <- metabol_qc(
#'   project = my_project,
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_project}},
#' \code{\link{metabol_import}},
#' \code{\link{metabol_normalize}}
#'
#' @export

metabol_qc <- function(
    project,
    corr_plot = c("full", "lower_triangle"),
    corr_method = c("pearson", "spearman", "kendall"),
    cluster_samples = FALSE,
    show_colnames = TRUE,
    show_rownames = TRUE,
    display_corr_values = FALSE,
    group_colors = NULL,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies("ggplot2")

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

# Correlation type
corr_plot <- match.arg(corr_plot)

# Correlation method
corr_method <- match.arg(corr_method)

# Logical arguments
logical_args <- list(
  cluster_samples = cluster_samples,
  show_colnames = show_colnames,
  show_rownames = show_rownames,
  display_corr_values = display_corr_values,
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
group_col <- normalized_data$group_col

# Retrieve descriptive information
platform <- normalized_data$platform
measurement_type <- normalized_data$measurement_type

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

if (nrow(norm_matrix) < 2L) {
  stop(
    "At least two samples are required for QC analysis.",
    call. = FALSE
  )
}

if (ncol(norm_matrix) < 2L) {
  stop(
    "At least two features are required for QC analysis.",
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

# Preserve sample and feature identifiers
sample_ids <- rownames(norm_matrix)
feature_ids <- colnames(norm_matrix)


# ===============================================
# 4.2. Validate and align metadata
# ===============================================

if (!is.null(metadata)) {

  if (!is.data.frame(metadata)) {
    stop(
      "'metadata' must be a data.frame or NULL.",
      call. = FALSE
    )
  }

  if (is.null(sample_col) ||
      !is.character(sample_col) ||
      length(sample_col) != 1L ||
      is.na(sample_col) ||
      !sample_col %in% colnames(metadata)) {

    stop(
      paste0(
        "A valid 'sample_col' must be defined in the metadata ",
        "to identify samples."
      ),
      call. = FALSE
    )
  }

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

  # Check whether all matrix samples are represented
  missing_samples <- setdiff(sample_ids, metadata_ids)

  if (length(missing_samples) > 0L) {
    stop(
      paste0(
        "The following samples from the normalized matrix ",
        "are missing in metadata: ",
        paste(missing_samples, collapse = ", "),
        "."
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

} else {

  if (!is.null(group_col)) {
    stop(
      paste0(
        "'group_col' is defined, but metadata is unavailable."
      ),
      call. = FALSE
    )
  }

  if (!is.null(group_colors)) {
    stop(
      paste0(
        "'colors' cannot be used when metadata and group ",
        "information are unavailable."
      ),
      call. = FALSE
    )
  }
}

# ===============================================
# 4.3. Validate group configuration
# ===============================================

group_vector <- NULL
group_levels <- NULL

if (!is.null(group_col)) {

  if (!is.character(group_col) ||
      length(group_col) != 1L ||
      is.na(group_col) ||
      !group_col %in% colnames(metadata)) {

    stop(
      paste0(
        "'group_col' must identify a valid column in metadata."
      ),
      call. = FALSE
    )
  }

  group_vector <- as.character(metadata[[group_col]])

  # Treat empty strings as missing group assignments
  group_vector[trimws(group_vector) == ""] <- NA_character_

  group_levels <- unique(group_vector[!is.na(group_vector)])

  if (length(group_levels) == 0) {
    stop(
      "No valid group assignments were found in metadata.",
      call. = FALSE
    )
  }

  if (anyNA(group_vector)) {
    warning(
      paste0(
        "Some samples have missing group assignments. ",
        "They will be retained in QC analyses but excluded ",
        "from group-dependent summaries."
      ),
      call. = FALSE
    )
  }
}

# ===============================================
# 4.4. Build group color mapping
# ===============================================

if (!is.null(group_colors)) {

  # Group information is required
  if (is.null(group_levels)) {
    stop(
      "'group_colors' cannot be used without group information.",
      call. = FALSE
    )
  }

  # Validate color vector
  if (!is.character(group_colors) ||
      length(group_colors) == 0L ||
      anyNA(group_colors)) {

    stop(
      "'group_colors' must be a non-empty character vector.",
      call. = FALSE
    )
  }

  # Validate color values
  invalid_colors <- !vapply(
    group_colors,
    function(x) {
      tryCatch(
        {
          grDevices::col2rgb(x)
          TRUE
        },
        error = function(e) FALSE
      )
    },
    logical(1)
  )

  if (any(invalid_colors)) {
    stop(
      paste0(
        "Invalid group_color values detected: ",
        paste(group_colors[invalid_colors], collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  # Named vector: explicit group-to-color mapping
  if (!is.null(names(group_colors))) {

    if (anyNA(names(group_colors)) ||
        any(trimws(names(group_colors)) == "") ||
        anyDuplicated(names(group_colors))) {

      stop(
        "Named group_color must have unique, non-empty group names.",
        call. = FALSE
      )
    }

    missing_colors <- setdiff(group_levels, names(group_colors))
    extra_colors <- setdiff(names(group_colors), group_levels)

    if (length(missing_colors) > 0L ||
        length(extra_colors) > 0L) {

      stop(
        paste0(
          "Named group_color must match the observed groups. ",
          "Missing groups: ",
          if (length(missing_colors)) {
            paste(missing_colors, collapse = ", ")
          } else {
            "none"
          },
          ". Extra groups: ",
          if (length(extra_colors)) {
            paste(extra_colors, collapse = ", ")
          } else {
            "none"
          },
          "."
        ),
        call. = FALSE
      )
    }

    group_colors <- group_colors[group_levels]

  } else {

    # Unnamed vector: assign colors in group order
    if (length(group_colors) < length(group_levels)) {
      stop(
        "Insufficient group_color provided for all observed groups.",
        call. = FALSE
      )
    }

    group_colors <- group_colors[seq_along(group_levels)]
    names(group_colors) <- group_levels
  }
}

# =============================================================================
# 5. Calculate sample correlations
# =============================================================================

# ===============================================
# 5.1. Identify samples with insufficient variability
# ===============================================

sample_variability <- vapply(
  seq_len(nrow(norm_matrix)),
  function(i) {

    values <- norm_matrix[i, ]
    values <- values[is.finite(values)]

    length(unique(values)) >= 2L
  },
  logical(1)
)

invalid_samples <- sample_ids[!sample_variability]

# ===============================================
# 5.2. Calculate pairwise feature overlap
# ===============================================

# Number of non-missing features shared by each sample pair
n_pairwise <- tcrossprod(
  !is.na(norm_matrix)
)

dimnames(n_pairwise) <- list(
  sample_ids,
  sample_ids
)

# ===============================================
# 5.3. Calculate pairwise sample correlations
# ===============================================

n_samples <- nrow(norm_matrix)

corr_mat_samples <- matrix(
  NA_real_,
  nrow = n_samples,
  ncol = n_samples,
  dimnames = list(sample_ids, sample_ids)
)

for (i in seq_len(n_samples)) {

  for (j in i:n_samples) {

    # Identify features observed in both samples
    valid <- stats::complete.cases(
      norm_matrix[i, ],
      norm_matrix[j, ]
    )

    x <- norm_matrix[i, valid]
    y <- norm_matrix[j, valid]

    # Require at least two shared observations
    if (length(x) < 2L) {
      next
    }

    # Both samples must have sufficient variability
    if (length(unique(x)) < 2L ||
        length(unique(y)) < 2L) {
      next
    }

    # Calculate correlation safely
    correlation <- tryCatch(
      suppressWarnings(
        stats::cor(
          x,
          y,
          method = corr_method
        )
      ),
      error = function(e) NA_real_
    )

    if (length(correlation) == 1L &&
        is.finite(correlation)) {

      corr_mat_samples[i, j] <- correlation
      corr_mat_samples[j, i] <- correlation
    }
  }
}

# ===============================================
# 5.4. Identify insufficient pairwise observations
# ===============================================

# Number of non-missing features shared by each sample pair
n_pairwise <- tcrossprod(!is.na(norm_matrix))

dimnames(n_pairwise) <- list(
  sample_ids,
  sample_ids
)

# Pairs with fewer than two shared observations
insufficient_pairs <- n_pairwise < 2L

# ===============================================
# 5.5. Identify undefined correlations
# ===============================================

undefined_correlations <- is.na(corr_mat_samples)

n_undefined_correlations <- sum(
  undefined_correlations[upper.tri(corr_mat_samples)]
)

# Correlation matrix diagnostics
correlation_diagnostics <- list(
  invalid_samples = invalid_samples,
  n_invalid_samples = length(invalid_samples),
  insufficient_pairs = insufficient_pairs,
  n_undefined_correlations = n_undefined_correlations
)

# =============================================================================
# 6. Generate correlation summary
# =============================================================================

# ===============================================
# 6.1. Helper for mean pairwise correlation
# ===============================================

.mean_upper_correlation <- function(x) {

  values <- x[upper.tri(x)]
  values <- values[!is.na(values)]

  if (length(values) == 0L) {
    return(NA_real_)
  }

  mean(values)
}

# ===============================================
# 6.2. Global correlation summary
# ===============================================

global_correlations <- corr_mat_samples[
  upper.tri(corr_mat_samples)
]

global_correlations <- global_correlations[
  !is.na(global_correlations)
]

global_summary <- list(
  mean_correlation = if (length(global_correlations) > 0L) {
    mean(global_correlations)
  } else {
    NA_real_
  },
  sd_correlation = if (length(global_correlations) > 1L) {
    stats::sd(global_correlations)
  } else {
    NA_real_
  },
  n_pairs = length(global_correlations)
)

# ===============================================
# 6.3. Within-group correlation summary
# ===============================================

group_summary <- NULL

if (!is.null(group_vector)) {

  group_summary <- lapply(
    group_levels,
    function(group) {

      group_samples <- sample_ids[
        !is.na(group_vector) & group_vector == group
      ]

      group_corr <- corr_mat_samples[
        group_samples,
        group_samples,
        drop = FALSE
      ]

      values <- group_corr[upper.tri(group_corr)]
      values <- values[!is.na(values)]

      data.frame(
        group = group,
        n_samples = length(group_samples),
        n_pairs = length(values),
        mean_correlation = if (length(values) > 0L) {
          mean(values)
        } else {
          NA_real_
        },
        sd_correlation = if (length(values) > 1L) {
          stats::sd(values)
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE
      )
    }
  )

  group_summary <- do.call(rbind, group_summary)

  rownames(group_summary) <- NULL
}

# ===============================================
# 6.4. General QC summary
# ===============================================

summary_info <- list(

  n_samples = nrow(norm_matrix),
  n_features = ncol(norm_matrix),
  n_missing_values = sum(is.na(norm_matrix)),
  missing_proportion = mean(is.na(norm_matrix)),

  n_groups = if (is.null(group_levels)) {
    NA_integer_
  } else {
    length(group_levels)
  },

  correlation = list(
    method = corr_method,
    mean = global_summary$mean_correlation,
    sd = global_summary$sd_correlation,
    n_pairs = global_summary$n_pairs,
    by_group = group_summary
  ),

  diagnostics = correlation_diagnostics
)

# =============================================================================
# 7. Distribution plots
# =============================================================================

# ===============================================
# 7.1. Prepare data for distribution plots
# ===============================================

# Convert normalized matrix to long format
distribution_data <- data.frame(
  Sample = rep(sample_ids, each = length(feature_ids)),
  Feature = rep(feature_ids, times = length(sample_ids)),
  Abundance = as.vector(t(norm_matrix)),
  stringsAsFactors = FALSE
)

# Add group information when available
if (!is.null(group_vector)) {

  sample_groups <- data.frame(
    Sample = sample_ids,
    Group = group_vector,
    stringsAsFactors = FALSE
  )

  distribution_data$Group <- sample_groups$Group[
    match(distribution_data$Sample, sample_groups$Sample)
  ]

  distribution_data$Group <- factor(
    distribution_data$Group,
    levels = group_levels
  )

} else {

  distribution_data$Group <- factor(
    rep("All samples", nrow(distribution_data))
  )
}

# Remove missing abundance values from plotting data
distribution_data <- distribution_data[
  !is.na(distribution_data$Abundance),
  ,
  drop = FALSE
]

# Define default group colors
if (is.null(group_colors)) {

  if (!is.null(group_levels)) {

    group_colors <- stats::setNames(
      grDevices::hcl.colors(
        length(group_levels),
        palette = "Dark 3"
      ),
      group_levels
    )

  } else {

    group_colors <- c("All samples" = "#4477AA")

  }
}

# ===============================================
# 7.2. Density plot
# ===============================================

if (nrow(distribution_data) > 0L) {

  p_density <- ggplot2::ggplot(
    distribution_data,
    ggplot2::aes(
      x = .data$Abundance,
      color = .data$Group,
      fill = .data$Group
    )
  ) +

    ggplot2::geom_density(
      alpha = 0.20,
      linewidth = 0.5,
      na.rm = TRUE
    ) +

    ggplot2::scale_color_manual(
      values = group_colors
    ) +

    ggplot2::scale_fill_manual(
      values = group_colors
    ) +

    ggplot2::labs(
      title = "Distribution of normalized metabolite abundances",
      x = "Normalized abundance",
      y = "Density",
      color = "Group",
      fill = "Group"
    ) +

    ggplot2::theme_classic() +

    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      ),
      legend.position = "right"
    )

} else {

  p_density <- NULL

}

# ===============================================
# 7.3. Boxplot
# ===============================================

if (nrow(distribution_data) > 0L) {

  distribution_data$Sample <- factor(
    distribution_data$Sample,
    levels = sample_ids
  )

  p_boxplot <- ggplot2::ggplot(
    distribution_data,
    ggplot2::aes(
      x = .data$Sample,
      y = .data$Abundance,
      fill = .data$Group
    )
  ) +

    ggplot2::geom_boxplot(
      width = 0.75,
      outlier.size = 0.6,
      outlier.alpha = 0.5,
      na.rm = TRUE
    ) +

    ggplot2::scale_fill_manual(
      values = group_colors,
      drop = FALSE
    ) +

    ggplot2::labs(
      title = "Metabolite abundance distribution across samples",
      x = "Sample",
      y = "Normalized abundance",
      fill = "Group"
    ) +

    ggplot2::theme_classic() +

    ggplot2::theme(
      plot.title = ggplot2::element_text(
        hjust = 0.5
      ),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "right"
    )

} else {

  p_boxplot <- NULL

}

# =============================================================================
# 8. Correlation plots
# =============================================================================

p_corr <- NULL

# ===============================================
# 8.1. Prepare correlation matrix for plotting
# ===============================================

plot_corr_mat <- corr_mat_samples
plot_sample_ids <- sample_ids

# ===============================================
# 8.2. Optional clustering
# ===============================================

clustering_performed <- FALSE

if (cluster_samples) {

  if (all(is.finite(plot_corr_mat))) {

    sample_dist <- stats::as.dist(1 - plot_corr_mat)

    sample_tree <- stats::hclust(
      sample_dist,
      method = "complete"
    )

    plot_sample_ids <- sample_tree$labels[sample_tree$order]

    plot_corr_mat <- plot_corr_mat[
      plot_sample_ids,
      plot_sample_ids,
      drop = FALSE
    ]

    clustering_performed <- TRUE

  } else {

    warning(
      paste0(
        "Clustering was skipped because the correlation matrix ",
        "contains undefined correlations."
      ),
      call. = FALSE
    )
  }
}

# ===============================================
# 8.3. Convert correlation matrix to long format
# ===============================================

corr_long <- as.data.frame(
  as.table(plot_corr_mat),
  stringsAsFactors = FALSE
)

colnames(corr_long) <- c(
  "Sample_1",
  "Sample_2",
  "Correlation"
)

corr_long$Sample_1 <- as.character(corr_long$Sample_1)
corr_long$Sample_2 <- as.character(corr_long$Sample_2)

corr_long$Sample_1_num <- match(
  corr_long$Sample_1,
  plot_sample_ids
)

corr_long$Sample_2_num <- match(
  corr_long$Sample_2,
  plot_sample_ids
)

corr_long <- corr_long[
  order(corr_long$Sample_1_num, corr_long$Sample_2_num),
  ,
  drop = FALSE
]

# ===============================================
# 8.4. Define common heatmap aesthetics
# ===============================================

heatmap_theme <- ggplot2::theme_minimal() +
  ggplot2::theme(
    axis.text.x = if (show_colnames) {
      ggplot2::element_text(
        angle = 45, hjust = 1)
    } else {
      ggplot2::element_blank()
    },
    axis.text.y = if (show_rownames) {
      ggplot2::element_text()
    } else {
      ggplot2::element_blank()
    },
    axis.ticks = ggplot2::element_blank(),
    panel.grid = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(
      hjust = 0.5
    ),
    legend.position = "bottom"
  )

heatmap_scale <- ggplot2::scale_fill_gradient2(
  low = "#2166AC",
  mid = "white",
  high = "#B2182B",
  midpoint = 0,
  limits = c(-1, 1),
  na.value = "grey85"
)

# ===============================================
# 8.5. Full correlation heatmap
# ===============================================

if (corr_plot == "full") {

  corr_full <- corr_long

  corr_full$Sample_1 <- factor(
    corr_full$Sample_1,
    levels = rev(plot_sample_ids)
  )

  corr_full$Sample_2 <- factor(
    corr_full$Sample_2,
    levels = plot_sample_ids
  )

  p_corr <- ggplot2::ggplot(
    corr_full,
    ggplot2::aes(
      x = .data$Sample_2,
      y = .data$Sample_1,
      fill = .data$Correlation
    )
  ) +
    ggplot2::geom_tile(color = "white") +
    heatmap_scale +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Sample correlation heatmap",
      x = NULL,
      y = NULL,
      fill = corr_method
    ) +
    heatmap_theme

  if (display_corr_values) {

    p_corr <- p_corr +
      ggplot2::geom_text(
        ggplot2::aes(
          label = ifelse(
            is.na(.data$Correlation),
            "",
            sprintf("%.2f", .data$Correlation)
          )
        ),
        size = 3
      )
  }

}

# ===============================================
# 8.6. Lower-triangle correlation heatmap
# ===============================================

if (corr_plot == "lower_triangle") {

  corr_triangle <- corr_long[
    corr_long$Sample_1_num >= corr_long$Sample_2_num,
    ,
    drop = FALSE
  ]

  corr_triangle$Sample_1 <- factor(
    corr_triangle$Sample_1,
    levels = rev(plot_sample_ids)
  )

  corr_triangle$Sample_2 <- factor(
    corr_triangle$Sample_2,
    levels = plot_sample_ids
  )

  p_corr <- ggplot2::ggplot(
    corr_triangle,
    ggplot2::aes(
      x = .data$Sample_2,
      y = .data$Sample_1,
      fill = .data$Correlation
    )
  ) +
    ggplot2::geom_tile(color = "white") +
    heatmap_scale +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "Sample correlation heatmap",
      x = NULL,
      y = NULL,
      fill = corr_method
    ) +
    heatmap_theme

  if (display_corr_values) {

    p_corr <- p_corr +
      ggplot2::geom_text(
        ggplot2::aes(
          label = ifelse(
            is.na(.data$Correlation),
            "",
            sprintf("%.2f", .data$Correlation)
          )
        ),
        size = 3
      )
  }

}

# ===============================================
# 8.7. Print plots
# ===============================================

if (plot) {

  plots_to_print <- Filter(
    Negate(is.null),
    list(
      p_density,
      p_boxplot,
      p_corr
    )
  )

  for (p in plots_to_print) {
    print(p)
  }
}

# =============================================================================
# 9. Build metabol_qc object
# =============================================================================

# ===============================================
# 9.1. Sample-level distribution metrics
# ===============================================

sample_distribution <- data.frame(
  Sample = sample_ids,
  n_observed = rowSums(!is.na(norm_matrix)),
  missing_proportion = rowMeans(is.na(norm_matrix)),
  median = apply(norm_matrix, 1, stats::median, na.rm = TRUE),
  mean = apply(norm_matrix, 1, mean, na.rm = TRUE),
  sd = apply(norm_matrix, 1, stats::sd, na.rm = TRUE),
  IQR = apply(norm_matrix, 1, stats::IQR, na.rm = TRUE),
  stringsAsFactors = FALSE
)

# Replace non-finite statistics with NA
sample_distribution[-1] <- lapply(
  sample_distribution[-1],
  function(x) {
    x[!is.finite(x)] <- NA_real_
    x
  }
)

# ===============================================
# 9.2. Summary
# ===============================================

qc_summary <- list(
  n_samples = nrow(norm_matrix),
  n_features = ncol(norm_matrix),
  n_missing_values = sum(is.na(norm_matrix)),
  missing_proportion = mean(is.na(norm_matrix)),
  n_groups = if (is.null(group_levels)) {
    NA_integer_
  } else {
    length(group_levels)
  }
)

# ===============================================
# 9.3. QC metrics
# ===============================================

qc_metrics <- list(

  distribution = list(
    sample_level = sample_distribution,

    global = list(
      median = .safe_stat(
        norm_matrix,
        stats::median
      ),
      mean = .safe_stat(
        norm_matrix,
        base::mean
      ),
      sd = .safe_stat(
        norm_matrix,
        stats::sd,
        min_n = 2L
      ),
      missing_proportion = mean(is.na(norm_matrix))
    )

  ),

  correlation = list(
    matrix = corr_mat_samples,
    method = corr_method,
    global = list(
      mean = summary_info$correlation$mean,
      sd = summary_info$correlation$sd,
      n_pairs = summary_info$correlation$n_pairs
    ),
    by_group = group_summary,
    diagnostics = correlation_diagnostics
  )
)

# ===============================================
# 9.4. Plots
# ===============================================

qc_plots <- list(
  density = p_density,
  boxplot = p_boxplot,
  correlation_heatmap = p_corr
)

# ===============================================
# 9.5. Processing information
# ===============================================

processing_info <- list(
  corr_method = corr_method,
  corr_plot = corr_plot,
  cluster_samples = cluster_samples,
  display_corr_values = display_corr_values,
  show_colnames = show_colnames,
  show_rownames = show_rownames,
  clustering_performed = clustering_performed
)

# ===============================================
# 9.6. Build final object
# ===============================================

obj <- list(
  timestamp = Sys.time(),
  summary = qc_summary,
  qc_metrics = qc_metrics,
  plots = qc_plots,
  processing_info = processing_info
)

class(obj) <- "metabol_qc"

# =============================================================================
# 10. Attach QC results to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "qc"
)

# =============================================================================
# 11. Console return
# =============================================================================

if (verbose) {

  .print_header("Metabolomics quality control")


  # Prepare console metrics
  n_samples_missing <- sum(
    sample_distribution$missing_proportion > 0
  )

  mean_sample_sd <- .safe_stat(
    sample_distribution$sd,
    base::mean
  )

  format_number <- function(x, digits = 3L) {
    if (length(x) != 1L || !is.finite(x)) {
      return("NA")
    }

    formatC(x, format = "f", digits = digits)
  }

  format_percent <- function(x) {
    if (length(x) != 1L || !is.finite(x)) {
      return("NA")
    }

    paste0(format_number(100 * x, 2L), "%")
  }


  # Project overview
  .print_block("Project overview", function() {

    cat(
      "Samples:                         ",
        qc_summary$n_samples,
        "\n",
        sep = "")

    cat(
      "Features:                        ",
      qc_summary$n_features,
      "\n",
      sep = "")

    cat(
      "Groups:                          ",
      if (is.na(qc_summary$n_groups)) {
        "Not available"
      } else {
        qc_summary$n_groups
      },
      "\n",
      sep = ""
    )

    cat(
      "Missing values:                  ",
      qc_summary$n_missing_values,
      " (",
      format_percent(qc_summary$missing_proportion),
      ")\n",
      sep = ""
    )
  })

  # Distribution assessment
  .print_block("Distribution assessment", function() {

    cat(
      "Global median abundance:         ",
      format_number(qc_metrics$distribution$global$median),
      "\n",
      sep = ""
    )

    cat(
      "Global mean abundance:           ",
      format_number(qc_metrics$distribution$global$mean),
      "\n",
      sep = ""
    )

    cat(
      "Mean within-sample SD:           ",
      format_number(mean_sample_sd),
      "\n",
      sep = ""
    )

    cat(
      "Samples with missing values:     ",
      n_samples_missing,
      " / ",
      qc_summary$n_samples,
      "\n",
      sep = ""
    )
  })

  # Sample correlation
  .print_block("Sample correlation", function() {

    cat(
      "Method:                          ",
      corr_method,
      "\n",
      sep = ""
    )

    cat(
      "Mean pairwise correlation:       ",
      format_number(qc_metrics$correlation$global$mean),
      "\n",
      sep = ""
    )

    cat(
      "SD of pairwise correlations:     ",
      format_number(qc_metrics$correlation$global$sd),
      "\n",
      sep = ""
    )

    cat(
      "Valid sample pairs:              ",
      qc_metrics$correlation$global$n_pairs,
      "\n",
      sep = ""
    )
  })

  # Diagnostics
  .print_block("Diagnostics", function() {

    cat(
      "Low-variability samples:         ",
      correlation_diagnostics$n_invalid_samples,
      "\n",
      sep = ""
    )

    cat(
      "Pairs with insufficient overlap: ",
      sum(
        correlation_diagnostics$insufficient_pairs[
          upper.tri(correlation_diagnostics$insufficient_pairs)
        ]
      ),
      "\n",
      sep = ""
    )

    cat(
      "Undefined pairwise correlations: ",
      correlation_diagnostics$n_undefined_correlations,
      "\n",
      sep = ""
    )

    cat(
      "Clustering requested:            ",
      if (cluster_samples) "Yes" else "No",
      "\n",
      sep = ""
    )

    if (cluster_samples) {
      cat(
        "Clustering performed:            ",
        if (clustering_performed) "Yes" else "No",
        "\n",
        sep = ""
      )
    }
  })
}

# =============================================================================
# 12. Return updated project
# =============================================================================

return(invisible(proj))

}





