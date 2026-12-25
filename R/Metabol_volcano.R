#' Volcano Plot of Differentially Abundant Metabolites
#'
#' @description
#' Generates a volcano plot of differential metabolite abundance using results
#' from an existing differential abundance comparison.
#'
#' The function visualizes the magnitude and statistical significance of
#' differential metabolite abundance across an experimental contrast using log2
#' fold changes and adjusted p-values. Metabolites are represented according to
#' the direction and significance of their abundance differences, allowing
#' increased, decreased and non-significant features to be readily
#' distinguished.
#'
#' Statistical significance is retrieved from an existing \code{metabol_compare}
#' object. Selected metabolites can be labeled manually or automatically
#' according to their adjusted p-values and log2 fold changes.
#'
#' @param project A \code{metabol_project} object containing differential
#' abundance comparison results generated using \code{metabol_compare()}.
#'
#' @param contrast Optional character string specifying the differential
#' abundance contrast to visualize. If \code{NULL} and only one contrast is
#' available, that contrast is selected automatically. When multiple contrasts
#' are available, the desired contrast must be specified explicitly.
#'
#' @param features Optional character vector specifying metabolite identifiers
#' to label manually in the volcano plot. Identifiers must match the
#' \code{Feature} column in the differential comparison results. Features with
#' missing adjusted p-values are excluded from labeling. Cannot be used
#' simultaneously with \code{top_n}. If \code{NULL}, automatic selection or no
#' labeling is performed, depending on \code{top_n}.
#'
#' @param top_n Optional positive integer specifying the maximum number of
#' metabolites to label automatically. Features are ranked primarily by
#' ascending adjusted p-values, with absolute log2 fold changes used to break
#' ties. Features with missing adjusted p-values are excluded. Cannot be used
#' simultaneously with \code{features}. If both \code{top_n} and \code{features}
#' are \code{NULL}, no metabolite labels are added. Defaults to \code{NULL}.
#'
#' @param padj_cutoff Numeric value between 0 and 1 specifying the adjusted
#' p-value threshold used to classify differential abundance. Metabolites with
#' adjusted p-values below this threshold are classified as increased or
#' decreased according to the direction and magnitude of their log2 fold
#' changes. Defaults to \code{0.05}.
#'
#' @param log2fc_cutoff Non-negative numeric value specifying the absolute log2
#' fold-change threshold used to classify differential abundance. Metabolites
#' must exceed this threshold in either direction to be classified as increased
#' or decreased. Defaults to \code{0.5}.
#'
#' @param colors Optional character vector specifying the colors used to
#' represent abundance categories. Can be an unnamed vector containing exactly
#' three colors, assigned in the following order: \code{"Decreased"},
#' \code{"Not significant"} and \code{"Increased"}. Alternatively, a named
#' vector can be used to customize individual categories, with unspecified
#' categories retaining their default colors. If \code{NULL}, default colors
#' are used.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated plot. The plot
#' is stored in the resulting volcano plot object whenever it can be generated,
#' regardless of this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the volcano plot
#' generation process, including contrast information, abundance classification
#' counts and visualization settings. Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves differential abundance results from the current
#' \code{metabol_compare} object available in the project. The comparison must
#' have been generated using \code{metabol_normalize(method = "log2")}, with
#' empirical Bayes moderation implemented in the \pkg{limma} package.
#'
#' No additional statistical tests or multiple-testing corrections are
#' performed by this function. Log2 fold changes, nominal p-values and adjusted
#' p-values are retrieved directly from the existing comparison results,
#' ensuring consistency with the differential abundance analysis performed by
#' \code{metabol_compare()}.
#'
#' The direction of the differential abundance contrast follows the
#' \code{Test_vs_Reference} convention. Positive log2 fold changes indicate
#' higher metabolite abundance in the test group relative to the reference
#' group, whereas negative values indicate lower abundance in the test group.
#'
#' Metabolites are classified according to their adjusted p-values and log2
#' fold-change values:
#'
#' \itemize{
#'  \item \code{"Increased"}: adjusted p-value below \code{padj_cutoff}
#'  and log2 fold change greater than \code{log2fc_cutoff}.
#'  \item \code{"Decreased"}: adjusted p-value below \code{padj_cutoff}
#'  and log2 fold change lower than the negative value of
#'  \code{log2fc_cutoff}.
#'  \item \code{"Not significant"}: adjusted p-value equal to or above
#'  \code{padj_cutoff}, unavailable adjusted p-value, or log2 fold
#'  change within the specified fold-change thresholds.
#' }
#'
#' Both thresholds are applied using strict inequalities. Therefore, values
#' exactly equal to either threshold are not classified as increased or
#' decreased. Metabolites with zero log2 fold changes are always classified as
#' \code{"Not significant"}.
#'
#' The volcano plot displays log2 fold changes on the horizontal axis and the
#' negative logarithm of adjusted p-values on the vertical axis. Vertical and
#' horizontal dashed lines indicate the specified log2 fold-change and adjusted
#' p-value thresholds, respectively. When \code{padj_cutoff = 0}, the
#' horizontal threshold line is omitted.
#'
#' Metabolite labeling can be performed using either manual or automatic
#' selection. When \code{features} is provided, the specified metabolite
#' identifiers are used for labeling, preserving their input order. Identifiers
#' not found in the comparison results generate an error. Features with missing
#' adjusted p-values cannot be positioned on the volcano plot and are therefore
#' excluded from labeling with a warning.
#'
#' When \code{top_n} is provided, features are ranked according to ascending
#' adjusted p-values, with absolute log2 fold changes used as a secondary
#' ranking criterion. Selection is performed independently of the abundance
#' classification thresholds. Consequently, features classified as
#' non-significant can also be selected for labeling. Features with missing
#' adjusted p-values are excluded from automatic selection.
#'
#' If both \code{features} and \code{top_n} are \code{NULL}, no metabolite
#' labels are added to the plot.
#'
#' The function requires finite log2 fold changes and valid nominal p-values in
#' the selected comparison. Missing adjusted p-values are allowed and are
#' classified as non-significant, but cannot be represented in the volcano plot.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' The generated visualization is stored in an object of class
#' \code{metabol_volcano}, containing:
#' \describe{
#'  \item{summary}{General volcano plot overview, including the selected
#'  contrast, experimental groups, total number of metabolites and abundance
#'  classification counts.}
#'  \item{groups}{Identifiers of the test and reference groups.}
#'  \item{volcano_table}{Complete differential abundance results for the
#'  selected contrast, including feature identifiers, log2 fold changes,
#'  nominal p-values, adjusted p-values and abundance classifications.}
#'  \item{selected_features}{Information about the metabolites selected for
#'  labeling, including their identifiers, selection method and features
#'  omitted due to missing adjusted p-values.}
#'  \item{plot}{Generated ggplot object, or \code{NULL} if no valid adjusted
#'  p-values are available for plotting or plot generation is disabled by the
#'  absence of valid plotting data.}
#'  \item{processing_info}{Information about the visualization parameters and
#'  processing configuration, including contrast, experimental groups,
#'  selection method, labeling parameters, adjusted p-value and log2 fold-change
#'  thresholds, colors and processing timestamp.}
#' }
#'
#' @examples
#' \dontrun{
#' # Generate a basic volcano plot without metabolite labels
#' my_project <- metabol_volcano(
#'   project = my_project
#' )
#'
#' # Specify the comparison contrast
#' my_project <- metabol_volcano(
#'   project = my_project,
#'   contrast = "Treatment_vs_Control"
#' )
#'
#' # Automatically label the 10 most relevant metabolites
#' my_project <- metabol_volcano(
#'   project = my_project,
#'   top_n = 10
#' )
#'
#' # Manually select metabolites for labeling
#' my_project <- metabol_volcano(
#'   project = my_project,
#'   features = c(
#'     "X1.Methylhistidine",
#'     "Glucose",
#'     "Lactate"
#'   )
#' )
#'
#' # Use more stringent statistical and fold-change thresholds
#' my_project <- metabol_volcano(
#'   project = my_project,
#'   padj_cutoff = 0.01,
#'   log2fc_cutoff = 1,
#'   top_n = 15
#' )
#'
#' # Customize abundance category colors
#' my_project <- metabol_volcano(
#'   project = my_project,
#'   colors = c(
#'     "Decreased" = "#3B4CC0",
#'     "Increased" = "#D7191C"
#'   )
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_dam}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_boxplot}}
#'
#' @export

metabol_volcano <- function(
    project,
    contrast = NULL,
    features = NULL,
    top_n = NULL,
    padj_cutoff = 0.05,
    log2fc_cutoff = 0.5,
    colors = NULL,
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

if (!inherits(proj, "metabol_project")) {
  stop(
    "'project' must be a metabol_project object.",
    call. = FALSE
  )
}

# Retrieve comparison
comp_obj <- .get_comparison_data(proj)

if (!inherits(comp_obj, "metabol_compare")) {
  stop(
    paste0(
      "Current comparison is not a valid metabol_compare object. ",
      "Please run metabol_compare() first."
    ),
    call. = FALSE
  )
}

# =============================================================================
# 2. Validate arguments
# =============================================================================

# ===============================================
# 2.1. Top N
# ===============================================

if (!is.null(top_n)) {

  if (!is.numeric(top_n) ||
      length(top_n) != 1L ||
      is.na(top_n) ||
      !is.finite(top_n) ||
      top_n < 1 ||
      top_n != floor(top_n) ||
      top_n > .Machine$integer.max) {

    stop(
      "'top_n' must be a positive integer or NULL.",
      call. = FALSE
    )
  }

  top_n <- as.integer(top_n)
}

# ===============================================
# 2.2. Adjusted p-value cutoff
# ===============================================

if (!is.numeric(padj_cutoff) ||
    length(padj_cutoff) != 1L ||
    is.na(padj_cutoff) ||
    !is.finite(padj_cutoff) ||
    padj_cutoff < 0 ||
    padj_cutoff > 1) {

  stop(
    "'padj_cutoff' must be a numeric value between 0 and 1.",
    call. = FALSE
  )
}

# ===============================================
# 2.3. Log2 fold-change cutoff
# ===============================================

if (!is.numeric(log2fc_cutoff) ||
    length(log2fc_cutoff) != 1L ||
    is.na(log2fc_cutoff) ||
    !is.finite(log2fc_cutoff) ||
    log2fc_cutoff < 0) {

  stop(
    "'log2fc_cutoff' must be a non-negative finite numeric value.",
    call. = FALSE
  )
}

# ===============================================
# 2.4. Logical arguments
# ===============================================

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

# ===============================================
# 2.5. Contrast
# ===============================================

if (!is.null(contrast) &&
    (!is.character(contrast) ||
     length(contrast) != 1L ||
     is.na(contrast) ||
     trimws(contrast) == "")) {

  stop(
    "'contrast' must be a single non-empty contrast name or NULL.",
    call. = FALSE
  )
}

# ===============================================
# 2.6. Features
# ===============================================

if (!is.null(features)) {

  if (!is.character(features) ||
      length(features) == 0L ||
      anyNA(features) ||
      any(trimws(features) == "")) {

    stop(
      "'features' must be a non-empty character vector.",
      call. = FALSE
    )
  }

  if (anyDuplicated(features)) {
    stop(
      "'features' must not contain duplicated identifiers.",
      call. = FALSE
    )
  }
}

# ===============================================
# 2.7. Selection arguments
# ===============================================

if (!is.null(features) && !is.null(top_n)) {
  stop(
    paste0(
      "'features' and 'top_n' cannot be used simultaneously. ",
      "Please provide either manual feature identifiers ",
      "or automatic top feature selection."
    ),
    call. = FALSE
  )
}

# ===============================================
# 2.8. Group colors
# ===============================================

if (!is.null(colors)) {

  if (!is.character(colors) ||
      length(colors) == 0L ||
      anyNA(colors) ||
      any(trimws(colors) == "")) {

    stop(
      "'colors' must be a non-empty character vector of colors.",
      call. = FALSE
    )
  }

  valid_colors <- tryCatch(
    {
      grDevices::col2rgb(colors)
      TRUE
    },
    error = function(e) FALSE
  )

  if (!valid_colors) {
    stop(
      "'colors' contains invalid color specifications.",
      call. = FALSE
    )
  }
}

# =============================================================================
# 3. Retrieve differential results
# =============================================================================

comp_results <- comp_obj$results

# ===============================================
# 3.1. Validate comparison results
# ===============================================

if (!is.data.frame(comp_results) ||
    !all(
      c(
        "Feature",
        "contrast",
        "log2FC",
        "pvalue",
        "padj"
      ) %in% colnames(comp_results)
    )) {

  stop(
    paste0(
      "Invalid comparison results. Expected a data.frame containing ",
      "Feature, contrast, log2FC, pvalue and padj columns."
    ),
    call. = FALSE
  )
}

if (nrow(comp_results) == 0L) {
  stop(
    "The current comparison contains no differential results.",
    call. = FALSE
  )
}

# ===============================================
# 3.2. Resolve available contrasts
# ===============================================

if (!is.character(comp_results$contrast)) {
  stop(
    "Comparison contrast identifiers must be character values.",
    call. = FALSE
  )
}

available_contrasts <- unique(comp_results$contrast)

if (length(available_contrasts) == 0L ||
    anyNA(available_contrasts) ||
    any(trimws(available_contrasts) == "")) {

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
# 3.3. Extract selected comparison
# ===============================================

df <- comp_results[
  comp_results$contrast == selected_contrast,
  ,
  drop = FALSE
]

if (nrow(df) == 0L) {
  stop(
    "No differential results were found for the selected contrast.",
    call. = FALSE
  )
}

if (anyDuplicated(df$Feature)) {
  stop(
    "Duplicated feature identifiers were found in comparison results.",
    call. = FALSE
  )
}

# =============================================================================
# 4. Validate statistical results
# =============================================================================

# ===============================================
# 4.1. Feature identifiers
# ===============================================

if (!is.character(df$Feature) ||
    anyNA(df$Feature) ||
    any(trimws(df$Feature) == "")) {

  stop(
    "Feature identifiers must be non-missing and non-empty character values.",
    call. = FALSE
  )
}

# ===============================================
# 4.2. Log2 fold-change
# ===============================================

if (!is.numeric(df$log2FC) ||
    anyNA(df$log2FC) ||
    any(!is.finite(df$log2FC))) {

  stop(
    "Comparison results contain missing or non-finite log2FC values.",
    call. = FALSE
  )
}

# ===============================================
# 4.3. P-values
# ===============================================

if (!is.numeric(df$pvalue) ||
    anyNA(df$pvalue) ||
    any(!is.finite(df$pvalue)) ||
    any(df$pvalue < 0 | df$pvalue > 1)) {

  stop(
    "Comparison results contain invalid p-values.",
    call. = FALSE
  )
}

# ===============================================
# 4.4. Adjusted p-values
# ===============================================

if (!is.numeric(df$padj)) {
  stop(
    "'padj' must be numeric.",
    call. = FALSE
  )
}

invalid_padj <- !is.na(df$padj) & (
  !is.finite(df$padj) |
    df$padj < 0 |
    df$padj > 1
)

if (any(invalid_padj)) {
  stop(
    "Comparison results contain invalid adjusted p-values.",
    call. = FALSE
  )
}

# =============================================================================
# 5. Resolve contrast direction
# =============================================================================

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

# =============================================================================
# 6. Classify features
# =============================================================================

df$Abundance <- "Not significant"

df$Abundance[
  !is.na(df$padj) &
    df$padj < padj_cutoff &
    df$log2FC > log2fc_cutoff
] <- "Increased"

df$Abundance[
  !is.na(df$padj) &
    df$padj < padj_cutoff &
    df$log2FC < -log2fc_cutoff
] <- "Decreased"

df$Abundance <- factor(
  df$Abundance,
  levels = c("Decreased", "Not significant", "Increased")
)

# =============================================================================
# 6.1 Summarize classification
# =============================================================================

n_increased <- sum(df$Abundance == "Increased")
n_decreased <- sum(df$Abundance == "Decreased")
n_not_significant <- sum(df$Abundance == "Not significant")

volcano_overview <- list(
  n_features = nrow(df),
  n_increased = n_increased,
  n_decreased = n_decreased,
  n_not_significant = n_not_significant,
  padj_cutoff = padj_cutoff,
  log2fc_cutoff = log2fc_cutoff
)

# =============================================================================
# 7. Select features for labeling
# =============================================================================

label_df <- NULL
selected_ids <- character(0)
omitted_features <- character(0)
selection_method <- "none"

# ===============================================
# 7.1 Manual selection
# ===============================================

if (!is.null(features)) {

  missing_features <- setdiff(features, df$Feature)

  if (length(missing_features) > 0) {
    stop(
      paste0(
        "The following features were not found in the comparison results: ",
        paste(missing_features, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  selection_method <- "manual"

  selected_idx <- match(features, df$Feature)

  label_df <- df[selected_idx, , drop = FALSE]

  omitted_features <- label_df$Feature[is.na(label_df$padj)]

  if (length(omitted_features) > 0) {
    warning(
      paste0(
        "The following manually selected features have missing adjusted ",
        "p-values and cannot be displayed in the volcano plot: ",
        paste(omitted_features, collapse = ", "),
        "."
      ),
      call. = FALSE
    )
  }

  label_df <- label_df[!is.na(label_df$padj), , drop = FALSE]

  selected_ids <- label_df$Feature

  # ===============================================
  # 7.2 Automatic selection
  # ===============================================

} else if (!is.null(top_n)) {

  selection_method <- "top_n"

  eligible_idx <- which(!is.na(df$padj))

  if (length(eligible_idx) > 0) {

    ranked_idx <- eligible_idx[
      order(
        df$padj[eligible_idx],
        -abs(df$log2FC[eligible_idx]),
        eligible_idx
      )
    ]

    selected_idx <- utils::head(ranked_idx, top_n)

    label_df <- df[selected_idx, , drop = FALSE]

    selected_ids <- label_df$Feature

  } else {

    warning(
      "No features with valid adjusted p-values are available for automatic labeling.",
      call. = FALSE
    )
  }
}

# ===============================================
# 7.3 Store selection information
# ===============================================

selected_features <- NULL

if (selection_method != "none") {

  selected_features <- list(
    features = selected_ids,
    selection_method = selection_method,
    omitted_features = omitted_features
  )
}

# =============================================================================
# 8. Define plot colors
# =============================================================================

default_colors <- c(
  "Decreased" = "#3B82B8",
  "Not significant" = "grey75",
  "Increased" = "#D9534F"
)

if (is.null(colors)) {

  plot_colors <- default_colors

} else {

  if (!is.null(names(colors))) {

    if (any(names(colors) == "")) {
      stop(
        "'colors' must have non-empty names when names are provided.",
        call. = FALSE
      )
    }

    if (anyDuplicated(names(colors))) {
      stop(
        "'colors' cannot contain duplicated category names.",
        call. = FALSE
      )
    }

    invalid_names <- setdiff(names(colors), names(default_colors))

    if (length(invalid_names) > 0) {
      stop(
        paste0(
          "Invalid color categories: ",
          paste(invalid_names, collapse = ", "),
          ". Valid categories are: ",
          paste(names(default_colors), collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }

    plot_colors <- default_colors
    plot_colors[names(colors)] <- colors

  } else {

    if (length(colors) != 3) {
      stop(
        "Unnamed 'colors' must contain exactly three colors.",
        call. = FALSE
      )
    }

    plot_colors <- stats::setNames(
      colors,
      names(default_colors)
    )
  }
}

# =============================================================================
# 9. Build volcano plot
# =============================================================================

p <- NULL

if (plot) {

  # ===============================================
  # 9.1 Prepare plotting data
  # ===============================================

  plot_df <- df[
    !is.na(df$padj),
    ,
    drop = FALSE
  ]

  if (nrow(plot_df) == 0) {
    warning(
      "No features with valid adjusted p-values are available for plotting.",
      call. = FALSE
    )

  } else {

    min_positive_padj <- min(
      plot_df$padj[plot_df$padj > 0],
      na.rm = TRUE
    )

    if (!is.finite(min_positive_padj)) {
      min_positive_padj <- .Machine$double.xmin
    }

    plot_df$neg_log10_padj <- -log10(
      pmax(plot_df$padj, min_positive_padj)
    )

    # ===============================================
    # 9.2 Define significance thresholds
    # ===============================================

    y_threshold <- if (padj_cutoff > 0) {
      -log10(padj_cutoff)
    } else {
      NA_real_
    }

    # ===============================================
    # 9.3 Build base plot
    # ===============================================

    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(
        x = .data$log2FC,
        y = .data$neg_log10_padj,
        color = .data$Abundance
      )
    ) +
      ggplot2::geom_point(
        alpha = 0.75,
        size = 2
      ) +
      ggplot2::scale_color_manual(
        values = plot_colors,
        drop = FALSE
      ) +
      ggplot2::geom_vline(
        xintercept = c(-log2fc_cutoff, log2fc_cutoff),
        linetype = "dashed",
        color = "grey50"
      ) +
      ggplot2::labs(
        title = paste0(selected_contrast),
        x = "log2 Fold Change",
        y = expression(-log[10]("Adjusted p-value")),
        color = "Abundance"
      ) +
      ggplot2::theme_minimal(
        base_size = 12
      ) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5
        ),
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.background = ggplot2::element_rect(fill = "white", color = NA),
        panel.background = ggplot2::element_rect(fill = "white", color = NA),
        legend.title = ggplot2::element_text(),
        legend.position = "right"
      )

    # ===============================================
    # 9.4 Add horizontal line
    # ===============================================

    if (is.finite(y_threshold)) {
      p <- p +
        ggplot2::geom_hline(
          yintercept = y_threshold,
          linetype = "dashed",
          color = "grey50"
        )
    }

    # ===============================================
    # 9.5 Add selected feature labels
    # ===============================================

    if (!is.null(label_df) && nrow(label_df) > 0) {

      label_df$neg_log10_padj <- -log10(
        pmax(label_df$padj, min_positive_padj)
      )

      p <- p +
        ggrepel::geom_text_repel(
          data = label_df,
          ggplot2::aes(
            x = .data$log2FC,
            y = .data$neg_log10_padj,
            label = .data$Feature
          ),
          inherit.aes = FALSE,
          size = 3,
          max.overlaps = Inf,
          show.legend = FALSE
        )
    }
  }
}

# =============================================================================
# 10. Display Volcano plot
# =============================================================================

if (plot && !is.null(p)) {
  print(p)
}

# =============================================================================
# 11. Store processing information
# =============================================================================

processing_info <- list(
  contrast = selected_contrast,
  reference_group = reference_group,
  test_group = test_group,
  padj_cutoff = padj_cutoff,
  log2fc_cutoff = log2fc_cutoff,
  selection_method = selection_method,
  top_n = top_n,
  requested_features = features,
  selected_features = selected_ids,
  omitted_features = omitted_features,
  colors = plot_colors,
  plot_generated = !is.null(p)
)

# =============================================================================
# 12. Build metabol_volcano object
# =============================================================================

volcano_summary <- c(
  volcano_overview,
  list(
    contrast = selected_contrast,
    reference_group = reference_group,
    test_group = test_group
  )
)

obj <- list(
  timestamp = Sys.time(),
  summary = list(
    overview = volcano_summary
  ),
  groups = list(
    reference = reference_group,
    test = test_group
  ),
  volcano_table = df,
  selected_features = selected_features,
  plot = p,
  processing_info = processing_info
)

class(obj) <- "metabol_volcano"

# =============================================================================
# 13. Attach results to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "volcano"
  )

# =============================================================================
# 14. Print results
# =============================================================================

if (verbose) {

  .print_header("Metabolomics volcano plot")

  .print_block(
    "Comparison", function() {
    c(
      cat("Contrast:                  ", selected_contrast, "\n", sep = ""),
      cat("Reference group:           ", reference_group, "\n", sep = ""),
      cat("Test group:                ", test_group, "\n", sep = "")
    )
  })

  .print_block(
    "Classification", function() {
    c(
      cat("Total features:            ", nrow(df), "\n", sep = ""),
      cat("Increased:                 ", n_increased, "\n", sep = ""),
      cat("Decreased:                 ", n_decreased, "\n", sep = ""),
      cat("Not significant:           ", n_not_significant, "\n", sep = "")
    )
  })

  .print_block(
    "Plot configuration", function() {
    c(
      cat("Adjusted p-value cutoff:   ", padj_cutoff, "\n", sep = ""),
      cat("Absolute log2FC cutoff:    ", log2fc_cutoff, "\n", sep = ""),
      cat("Labeling method:           ", selection_method, "\n", sep = ""),
      cat("Labeled features:          ", length(selected_ids), "\n", sep = "")
    )
  })

}

# =============================================================================
# 15. Return updated project
# =============================================================================

invisible(proj)

}
