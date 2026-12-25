#' Metabolomics Boxplot
#'
#' Generates boxplots or violin plots of individual metabolite abundances
#' using normalized metabolomics data.
#'
#' The function visualizes the distribution of a selected metabolite
#' across two experimental groups, using individual sample measurements
#' from the most recently normalized feature matrix available in the
#' project. Boxplots or violin plots can be generated, with individual
#' observations displayed alongside the distribution.
#'
#' Differential abundance statistics, including log2 fold changes and
#' p-values, are retrieved from an existing \code{metabol_compare} object.
#' These statistics can be displayed alongside the visualization,
#' providing a comparison between the observed abundance distributions
#' and the estimated differential abundance.
#'
#' @param project A \code{metabol_project} object containing normalized
#' metabolomics data and differential abundance comparison results
#' generated using \code{metabol_compare()}.
#'
#' @param metabolite Character string specifying the metabolite or
#' feature identifier to visualize. Must correspond to a column in
#' the normalized feature matrix and have an associated result in
#' the selected differential abundance comparison.
#'
#' @param contrast Optional character string specifying the differential
#' abundance contrast used to retrieve statistical results. If
#' \code{NULL} and only one contrast is available, that contrast is
#' selected automatically. When multiple contrasts are available,
#' the desired contrast must be specified explicitly.
#'
#' @param group_col Optional character string specifying the metadata
#' column containing experimental group assignments. If \code{NULL},
#' the grouping variable defined during project preparation is used.
#'
#' @param style Character string specifying the visualization style.
#' Available options are \code{"boxplot"} and \code{"violin"}.
#' Defaults to \code{"boxplot"}.
#'
#' @param group_colors Optional character vector specifying colors for
#' experimental groups. Can be an unnamed vector, in which case colors
#' are assigned according to the order of the group levels, or a named
#' vector associating each color with its corresponding group.
#' If \code{NULL}, colors are generated automatically.
#'
#' @param show_signif Logical. If \code{TRUE}, displays a statistical
#' significance annotation based on the adjusted p-value retrieved
#' from the differential abundance comparison. Significance levels
#' are represented as \code{"***"}, \code{"**"}, \code{"*"}, or
#' \code{"ns"}. Defaults to \code{TRUE}.
#'
#' @param seed Optional non-negative integer specifying the random
#' seed used for horizontal jittering of individual observations.
#' If \code{NULL}, the random seed is not explicitly set.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated plot.
#' The plot is stored in the resulting boxplot object regardless of
#' this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the
#' boxplot generation process, including group information,
#' differential abundance statistics and visualization settings.
#' Defaults to \code{TRUE}.
#'
#' @details
#' The function uses the most recently normalized feature matrix
#' available in the project to retrieve individual metabolite
#' measurements. Only samples belonging to the two groups defined
#' by the selected contrast are included in the visualization.
#' At least two samples per group are required.
#'
#' Differential abundance statistics are retrieved from an existing
#' \code{metabol_compare} object generated using
#' \code{metabol_normalize(method = "log2")}, with empirical Bayes
#' moderation implemented in the \pkg{limma} package. The comparison
#' object must contain a valid result for the selected metabolite
#' and contrast.
#'
#' The visualization scale and the differential abundance analysis
#' scale are independent. Consequently, the boxplot can display values
#' from the currently normalized feature matrix, while log2 fold
#' changes and associated p-values are retrieved from a comparison
#' performed using log2-normalized data.
#'
#' The direction of the differential abundance contrast follows the
#' \code{Test_vs_Reference} convention. Positive log2 fold changes
#' indicate higher abundance in the test group relative to the
#' reference group, whereas negative values indicate lower abundance.
#'
#' Statistical significance annotations are based on adjusted
#' p-values (\code{padj}), using the following thresholds:
#'
#' \itemize{
#'  \item \code{"***"}: adjusted p-value < 0.001.
#'  \item \code{"**"}: adjusted p-value < 0.01.
#'  \item \code{"*"}: adjusted p-value < 0.05.
#'  \item \code{"ns"}: adjusted p-value >= 0.05.
#' }
#'
#' The adjusted p-value and log2 fold change are also displayed
#' in the plot subtitle, independently of whether the significance
#' annotation is enabled.
#'
#' Individual observations are displayed using horizontal jittering
#' to reduce overlap between samples. When \code{seed} is specified,
#' the jittering positions are reproducible.
#'
#' The function requires complete numerical data in the normalized
#' feature matrix. Missing and non-finite values are not imputed
#' or replaced by this function and must be addressed during
#' preprocessing, when appropriate.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' The generated visualization is stored in an object of class
#' \code{metabol_boxplot}, containing:
#' \describe{
#'  \item{summary}{General boxplot overview, including the selected
#'  metabolite, number of samples, contrast, normalization method
#'  and differential abundance statistics.}
#'  \item{metabolite}{Identifier of the visualized metabolite.}
#'  \item{groups}{Test and reference group identifiers.}
#'  \item{statistics}{Differential abundance statistics, including
#'  log2 fold change, p-values and significance classification.}
#'  \item{data}{Individual normalized metabolite measurements used
#'  to generate the visualization, including sample identifiers
#'  and group assignments.}
#'  \item{plot}{Generated ggplot object.}
#'  \item{processing_info}{Information about the visualization
#'  parameters and processing configuration, including group
#'  variable, contrast, normalization method, visualization style,
#'  significance annotation, random seed and group colors.}
#' }
#'
#' @examples
#' \dontrun{
#' # Generate a basic boxplot
#' my_project <- metabol_boxplot(
#'   project = my_project,
#'   metabolite = "D_Glucose"
#' )
#'
#' # Generate a violin plot
#' my_project <- metabol_boxplot(
#'   project = my_project,
#'   metabolite = "D_Glucose",
#'   style = "violin"
#' )
#'
#' # Specify the comparison contrast
#' my_project <- metabol_boxplot(
#'   project = my_project,
#'   metabolite = "D_Glucose",
#'   contrast = "Treatment_vs_Control"
#' )
#'
#' # Customize experimental group colors
#' my_project <- metabol_boxplot(
#'   project = my_project,
#'   metabolite = "D_Glucose",
#'   group_colors = c(
#'     "Control" = "#3B4CC0",
#'     "Treatment" = "#D7191C"
#' )
#' )
#'
#' # Generate and store the plot without displaying it
#' my_project <- metabol_boxplot(
#'   project = my_project,
#'   metabolite = "D_Glucose",
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_heatmap}}
#'
#' @export

metabol_boxplot <- function(
    project,
    metabolite,
    contrast = NULL,
    group_col = NULL,
    style = "boxplot",
    group_colors = NULL,
    show_signif = TRUE,
    seed = NULL,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

.check_dependencies(c("ggplot2", "dplyr"))

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

# Retrieve normalized data
normalized_data <- .get_normalized_data(proj)

if (!inherits(normalized_data, "normalized_data")) {
  stop(
    "Current normalized data is not a valid normalized_data object.",
    call. = FALSE
  )
}

# Retrieve comparison
comp_obj <- .get_comparison_data(proj)

if (!inherits(comp_obj, "metabol_compare")) {
  stop(
    "Current comparison is not a valid metabol_compare object. ",
    "Please run metabol_compare() first.",
    call. = FALSE
  )
}

# Retrieve data
norm_matrix <- normalized_data$feature_matrix
metadata <- normalized_data$metadata

sample_col <- normalized_data$sample_col

normalization_method <-
  normalized_data$normalization_info$method

comp_results <- comp_obj$results

# =============================================================================
# 2. Validate input and arguments
# =============================================================================

# ===============================================
# 2.1. Project and metabolite
# ===============================================

if (!inherits(proj, "metabol_project")) {
  stop(
    "'project' must be a metabol_project object.",
    call. = FALSE
  )
}

if (!is.character(metabolite) ||
    length(metabolite) != 1L ||
    is.na(metabolite) ||
    trimws(metabolite) == "") {

  stop(
    "'metabolite' must be a single non-empty feature identifier.",
    call. = FALSE
  )
}

# ===============================================
# 2.2. Logical arguments
# ===============================================

logical_args <- list(
  show_signif = show_signif,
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

# ===============================================
# 2.3. Style
# ===============================================

if (!is.character(style) ||
    length(style) != 1L ||
    is.na(style) ||
    !style %in% c("boxplot", "violin")) {

  stop(
    "'style' must be either 'boxplot' or 'violin'.",
    call. = FALSE
  )
}

# ===============================================
# 2.4. Optional arguments
# ===============================================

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

if (!is.null(seed) &&
    (!is.numeric(seed) ||
     length(seed) != 1L ||
     is.na(seed) ||
     !is.finite(seed) ||
     seed < 0 ||
     seed != floor(seed) ||
     seed > .Machine$integer.max)) {

  stop(
    "'seed' must be a non-negative integer or NULL.",
    call. = FALSE
  )
}

if (!is.null(group_colors)) {

  if (!is.character(group_colors) ||
      length(group_colors) == 0L ||
      anyNA(group_colors) ||
      any(trimws(group_colors) == "")) {

    stop(
      "'group_colors' must be a non-empty character vector of group_colors.",
      call. = FALSE
    )
  }

  valid_group_colors <- tryCatch(
    {
      grDevices::col2rgb(group_colors)
      TRUE
    },
    error = function(e) FALSE
  )

  if (!valid_group_colors) {
    stop(
      "'group_colors' contains invalid color specifications.",
      call. = FALSE
    )
  }
}

# =============================================================================
# 3. Validate and access normalized data
# =============================================================================

# ===============================================
# 3.1. Normalized feature matrix
# ===============================================

if (!is.matrix(norm_matrix) || !is.numeric(norm_matrix)) {
  stop(
    "'feature_matrix' must be a numeric matrix.",
    call. = FALSE
  )
}

if (nrow(norm_matrix) < 2L || ncol(norm_matrix) < 1L) {
  stop(
    "The normalized feature matrix must contain at least two samples and one feature.",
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

if (anyNA(norm_matrix) ||
    any(!is.finite(norm_matrix))) {

  stop(
    "The normalized feature matrix contains missing or non-finite values.",
    call. = FALSE
  )
}

if (!metabolite %in% colnames(norm_matrix)) {
  stop(
    paste0(
      "Metabolite '",
      metabolite,
      "' was not found in the normalized feature matrix."
    ),
    call. = FALSE
  )
}

# ===============================================
# 3.2. Normalization information
# ===============================================

if (!is.character(normalization_method) ||
    length(normalization_method) != 1L ||
    is.na(normalization_method) ||
    trimws(normalization_method) == "") {

  stop(
    "Could not identify the normalization method.",
    call. = FALSE
  )
}

# ===============================================
# 3.3. Metadata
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

sample_ids <- rownames(norm_matrix)

if (!setequal(sample_ids, metadata_ids)) {
  stop(
    paste0(
      "Sample identifiers in the normalized matrix and metadata ",
      "do not match."
    ),
    call. = FALSE
  )
}

# Align metadata with normalized matrix
metadata <- metadata[
  match(sample_ids, metadata_ids),
  ,
  drop = FALSE
]

rownames(metadata) <- sample_ids

# ===============================================
# 3.4. Resolve grouping variable
# ===============================================

if (is.null(group_col)) {
  group_col <- normalized_data$group_col
}

if (is.null(group_col) ||
    !is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    !group_col %in% colnames(metadata)) {

  stop(
    "A valid 'group_col' must be defined in metadata.",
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

# =============================================================================
# 4. Resolve comparison
# =============================================================================

# ===============================================
# 4.1. Validate comparison object
# ===============================================

comparison_method <- comp_obj$summary$overview$normalization_method

if (!identical(comparison_method, "log2")) {
  stop(
    paste0(
      "The selected comparison was not generated using log2-normalized ",
      "data. Please run metabol_normalize(method = 'log2') and ",
      "metabol_compare() before generating the boxplot."
    ),
    call. = FALSE
  )
}

if (!is.data.frame(comp_results) ||
    !all(
      c("Feature", "contrast", "log2FC", "pvalue", "padj") %in%
      colnames(comp_results)
    )) {

  stop(
    paste0(
      "Invalid comparison results. Expected a data.frame containing ",
      "Feature, contrast, log2FC, pvalue and padj columns."
    ),
    call. = FALSE
  )
}

# ===============================================
# 4.2. Resolve contrast
# ===============================================

available_contrasts <- unique(comp_results$contrast)

if (length(available_contrasts) == 0L ||
    anyNA(available_contrasts)) {

  stop(
    "No valid contrasts were found in comparison results.",
    call. = FALSE
  )
}

if (is.null(contrast)) {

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
# 4.3. Extract selected comparison
# ===============================================

comp_results <- comp_results[
  comp_results$contrast == selected_contrast,
  ,
  drop = FALSE
]

# Validate metabolite in comparison
lim_sub <- comp_results[
  comp_results$Feature == metabolite,
  ,
  drop = FALSE
]

if (nrow(lim_sub) == 0L) {
  stop(
    paste0(
      "Metabolite '",
      metabolite,
      "' was not found in comparison results for contrast '",
      selected_contrast,
      "'."
    ),
    call. = FALSE
  )
}

if (nrow(lim_sub) > 1L) {
  stop(
    paste0(
      "Multiple comparison results were found for metabolite '",
      metabolite,
      "' and contrast '",
      selected_contrast,
      "'."
    ),
    call. = FALSE
  )
}

# Retrieve differential statistics
log2FC <- lim_sub$log2FC
pvalue <- lim_sub$pvalue
padj <- lim_sub$padj

# Validate effect size
if (length(log2FC) != 1L || !is.finite(log2FC)) {
  stop(
    "Invalid log2FC value in comparison results.",
    call. = FALSE
  )
}

# Validate p-values
if (length(pvalue) != 1L ||
    !is.finite(pvalue) ||
    pvalue < 0 ||
    pvalue > 1) {

  stop(
    "Invalid p-value in comparison results.",
    call. = FALSE
  )
}

if (length(padj) != 1L ||
    !is.finite(padj) ||
    padj < 0 ||
    padj > 1) {

  stop(
    "Invalid adjusted p-value in comparison results.",
    call. = FALSE
  )
}

# ===============================================
# 4.4. Resolve contrast direction
# ===============================================

contrast_groups <- strsplit(
  selected_contrast,
  "_vs_",
  fixed = TRUE
)[[1]]

if (length(contrast_groups) != 2L ||
    any(trimws(contrast_groups) == "")) {

  stop(
    paste0(
      "Could not resolve test and reference groups from contrast '",
      selected_contrast,
      "'."
    ),
    call. = FALSE
  )
}

test_group <- contrast_groups[1]
reference_group <- contrast_groups[2]

# Validate groups in metadata
if (!all(c(test_group, reference_group) %in% group_vector)) {
  stop(
    paste0(
      "The groups defined in contrast '",
      selected_contrast,
      "' do not match the grouping variable '",
      group_col,
      "' in normalized metadata."
    ),
    call. = FALSE
  )
}

# Retain only the two contrast groups
keep_samples <- group_vector %in% c(
  test_group,
  reference_group
)

if (sum(group_vector[keep_samples] == test_group) < 2L ||
    sum(group_vector[keep_samples] == reference_group) < 2L) {

  stop(
    "At least two samples per group are required for boxplot visualization.",
    call. = FALSE
  )
}

# =============================================================================
# 5. Prepare individual metabolite data
# =============================================================================

df <- data.frame(
  Sample = sample_ids,
  Value = as.numeric(norm_matrix[, metabolite]),
  Group = factor(
    group_vector,
    levels = c(reference_group, test_group)
  ),
  stringsAsFactors = FALSE
)

# Restrict to selected contrast
df <- df[
  df$Group %in% c(reference_group, test_group),
  ,
  drop = FALSE
]

# Preserve sample order
rownames(df) <- df$Sample

# Remove unused factor levels
df$Group <- droplevels(df$Group)

# =============================================================================
# 6. Prepare statistical annotations
# =============================================================================

signif_label <- if (padj < 0.001) {
  "***"
} else if (padj < 0.01) {
  "**"
} else if (padj < 0.05) {
  "*"
} else {
  "ns"
}

p_label <- if (padj < 0.001) {
  "adj. p < 0.001"
} else {
  paste0(
    "adj. p = ",
    formatC(padj, format = "f", digits = 3)
  )
}


# =============================================================================
# 7. Prepare visualization
# =============================================================================

# ===============================================
# 7.1. Resolve group colors
# ===============================================

group_levels <- levels(df$Group)
n_groups <- length(group_levels)

if (!is.null(group_colors)) {

  if (!is.null(names(group_colors))) {

    missing_group_colors <- setdiff(
      group_levels,
      names(group_colors)
    )

    if (length(missing_group_colors) > 0L) {
      stop(
        paste0(
          "Missing group_colors for the following groups: ",
          paste(missing_group_colors, collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }

    group_group_colors <- group_colors[group_levels]

  } else {

    if (length(group_colors) < n_groups) {
      stop(
        "Insufficient group_colors provided for all groups.",
        call. = FALSE
      )
    }

    group_group_colors <- group_colors[seq_len(n_groups)]
    names(group_group_colors) <- group_levels
  }

} else {

  group_group_colors <- grDevices::hcl(
    h = seq(
      15,
      375,
      length.out = n_groups + 1L
    )[seq_len(n_groups)],
    l = 65,
    c = 100
  )

  names(group_group_colors) <- group_levels
}

# ===============================================
# 7.2. Resolve visualization labels
# ===============================================

y_label <- paste0(
  "Normalized abundance (",
  normalization_method,
  ")"
)

subtitle_label <- paste0(
  "log2FC = ",
  sprintf("%+.3f", log2FC),
  " | ",
  p_label
)

# ===============================================
# 7.3. Resolve annotation position
# ===============================================

y_range <- range(df$Value)

y_span <- diff(y_range)

if (!is.finite(y_span) || y_span == 0) {
  y_span <- max(abs(y_range), 1)
}

y_position <- y_range[2] + 0.15 * y_span

# ===============================================
# 7.4. Initialize plot
# ===============================================

p <- ggplot2::ggplot(
  df,
  ggplot2::aes(
    x = .data$Group,
    y = .data$Value,
    fill = .data$Group
  )
)

# ===============================================
# 7.5. Add distribution layer
# ===============================================

if (style == "boxplot") {

  p <- p +
    ggplot2::geom_boxplot(
      alpha = 0.75,
      outlier.shape = NA,
      width = 0.65,
      linewidth = 0.5,
      color = "grey20"
    )

} else if (style == "violin") {

  p <- p +
    ggplot2::geom_violin(
      trim = FALSE,
      alpha = 0.55,
      color = NA,
      adjust = 0.8
    ) +
    ggplot2::geom_boxplot(
      width = 0.18,
      outlier.shape = NA,
      linewidth = 0.4,
      color = "grey20"
    )
}

# ===============================================
# 7.6. Add individual observations
# ===============================================

p <- p +
  ggplot2::geom_point(
    ggplot2::aes(color = .data$Group),
    position = ggplot2::position_jitter(
      width = 0.10,
      height = 0,
      seed = seed
    ),
    shape = 21,
    size = 1.2,
    color = "grey20",
    alpha = 0.2
  )

# ===============================================
# 7.7. Add statistical annotation
# ===============================================

if (show_signif) {

  p <- p +
    ggplot2::annotate(
      "text",
      x = 1.5,
      y = y_position,
      label = signif_label,
      size = 6,
      color = "grey20"
    )
}

# ===============================================
# 7.8. Finalize plot
# ===============================================

p <- p +
  ggplot2::scale_fill_manual(
    values = group_group_colors
  ) +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(
      mult = c(0.05, 0.18)
    )
  ) +
  ggplot2::labs(
    title = metabolite,
    subtitle = subtitle_label,
    x = NULL,
    y = y_label
  ) +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::theme(
    legend.position = "none",
    plot.title = ggplot2::element_text(
      size = 12
    ),
    plot.subtitle = ggplot2::element_text(
      size = 10
    ),
    axis.text.x = ggplot2::element_text(
      angle = 45,
      hjust = 1
    ),
    axis.title.y = ggplot2::element_text(
      margin = ggplot2::margin(r = 12)
    )
  )

# =============================================================================
# 8. Build metabol_boxplot object
# =============================================================================

# ===============================================
# 8.1. General summary
# ===============================================

boxplot_overview <- list(
  metabolite = metabolite,
  n_samples = nrow(df),
  n_groups = n_groups,
  test_group = test_group,
  reference_group = reference_group,
  contrast = selected_contrast,
  normalization_method = normalization_method,
  visualization_style = style,
  log2FC = log2FC,
  pvalue = pvalue,
  padj = padj
)

# ===============================================
# 8.2. Processing information
# ===============================================

processing_info <- list(
  group_col = group_col,
  contrast = selected_contrast,
  normalization_method = normalization_method,
  visualization_style = style,
  show_signif = show_signif,
  seed = seed,
  group_colors = group_group_colors
)

# ===============================================
# 8.3. Statistical information
# ===============================================

statistics <- list(
  log2FC = log2FC,
  pvalue = pvalue,
  padj = padj,
  significance = signif_label,
  reference_group = reference_group,
  test_group = test_group
)

# ===============================================
# 8.4. Build final object
# ===============================================

obj <- list(
  timestamp = Sys.time(),
  summary = list(
    overview = boxplot_overview
  ),
  metabolite = metabolite,
  groups = list(
    reference = reference_group,
    test = test_group
  ),
  statistics = statistics,
  data = df,
  plot = p,
  processing_info = processing_info
)

class(obj) <- "metabol_boxplot"

# =============================================================================
# 9. Attach to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "boxplot"
)

# =============================================================================
# 10. Console return
# =============================================================================

if (plot) {
  print(p)
}

if (verbose) {

  .print_header("Metabolomics boxplot")

  .print_block("Boxplot overview", function() {

    cat(
      "Metabolite:                      ",
      metabolite,
      "\n",
      sep = ""
    )

    cat(
      "Samples:                         ",
      nrow(df),
      "\n",
      sep = ""
    )

    cat(
      "Comparison:                      ",
      paste(test_group, "vs", reference_group),
      "\n",
      sep = ""
    )

    cat(
      "Test group:                      ",
      test_group,
      "\n",
      sep = ""
    )

    cat(
      "Reference group:                 ",
      reference_group,
      "\n",
      sep = ""
    )
  })

  .print_block("Statistical results", function() {

    cat(
      "log2FC:                          ",
      sprintf("%+.4f", log2FC),
      "\n",
      sep = ""
    )

    cat(
      "p-value:                         ",
      format.pval(pvalue, digits = 4),
      "\n",
      sep = ""
    )

    cat(
      "Adjusted p-value:                ",
      format.pval(padj, digits = 4),
      "\n",
      sep = ""
    )

    cat(
      "Significance:                    ",
      signif_label,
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
      "Style:                           ",
      style,
      "\n",
      sep = ""
    )

    cat(
      "Group variable:                  ",
      group_col,
      "\n",
      sep = ""
    )
  })
}

# =============================================================================
# 11. Return
# =============================================================================

return(invisible(proj))

}
