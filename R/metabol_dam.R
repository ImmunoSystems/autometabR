#' Differentially Abundant Metabolites
#'
#' Generates a differential abundance visualization of metabolites
#' using results from an existing differential abundance comparison.
#'
#' The function visualizes the magnitude and direction of differential
#' metabolite abundance across an experimental contrast using a
#' horizontal diverging bar plot. The most increased and decreased
#' metabolites are selected according to their log2 fold changes,
#' allowing the largest abundance differences to be readily identified.
#'
#' Statistical significance is retrieved from an existing
#' \code{metabol_compare} object. Metabolites are classified according
#' to their adjusted p-values and the direction of their log2 fold
#' changes, distinguishing increased, decreased and non-significant
#' abundance differences.
#'
#' @param project A \code{metabol_project} object containing differential
#' abundance comparison results generated using \code{metabol_compare()}.
#'
#' @param contrast Optional character string specifying the differential
#' abundance contrast to visualize. If \code{NULL} and only one contrast
#' is available, that contrast is selected automatically. When multiple
#' contrasts are available, the desired contrast must be specified
#' explicitly.
#'
#' @param top_n Positive integer specifying the maximum number of
#' metabolites selected from each direction of differential abundance.
#' The function selects up to \code{top_n} metabolites with the most
#' negative and the most positive log2 fold changes, respectively.
#' Defaults to \code{10}.
#'
#' @param padj_cutoff Numeric value between 0 and 1 specifying the
#' adjusted p-value threshold used to classify differential abundance.
#' Metabolites with adjusted p-values below this threshold are
#' classified as increased or decreased according to the direction
#' of their log2 fold changes. Defaults to \code{0.05}.
#'
#' @param colors Optional character vector specifying the colors used
#' to represent abundance categories. Can be an unnamed vector
#' containing exactly three colors, assigned in the following order:
#' \code{"Decreased"}, \code{"Not significant"} and \code{"Increased"}.
#' Alternatively, a named vector can be used to explicitly associate
#' colors with each category. All three categories must be defined.
#' If \code{NULL}, default colors are used.
#'
#' @param plot Logical. If \code{TRUE}, displays the generated plot.
#' The plot is stored in the resulting differential abundance object
#' regardless of this setting. Defaults to \code{TRUE}.
#'
#' @param verbose Logical. If \code{TRUE}, prints a summary of the
#' differential abundance visualization process, including contrast
#' information, abundance classification counts and visualization
#' settings. Defaults to \code{TRUE}.
#'
#' @details
#' The function retrieves differential abundance results from the current
#' \code{metabol_compare} object available in the project.
#' The comparison must have been generated using
#' \code{metabol_normalize(method = "log2")}, with empirical Bayes
#' moderation implemented in the \pkg{limma} package.
#'
#' No additional statistical tests or multiple-testing corrections
#' are performed by this function. Log2 fold changes, nominal
#' p-values and adjusted p-values are retrieved directly from the
#' existing comparison results, ensuring consistency with the
#' differential abundance analysis performed by
#' \code{metabol_compare()}.
#'
#' The direction of the differential abundance contrast follows
#' the \code{Test_vs_Reference} convention. Positive log2 fold
#' changes indicate higher metabolite abundance in the test group
#' relative to the reference group, whereas negative values indicate
#' lower abundance in the test group.
#'
#' Metabolites are classified according to their adjusted p-values
#' and log2 fold-change directions:
#'
#' \itemize{
#'  \item \code{"Increased"}: adjusted p-value below \code{padj_cutoff} and
#'  positive log2 fold change.
#'  \item \code{"Decreased"}: adjusted p-value below \code{padj_cutoff} and
#'  negative log2 fold change.
#'  \item \code{"Not significant"}: adjusted p-value equal to or above
#'  \code{padj_cutoff}, or unavailable adjusted p-value.
#' }
#'
#' Metabolites with zero log2 fold changes are classified as
#' \code{"Not significant"}, regardless of their adjusted p-values.
#'
#' The visualization selects up to \code{top_n} metabolites from
#' each direction according to the magnitude of their log2 fold
#' changes. Selection is performed independently of statistical
#' significance. Consequently, metabolites with relatively large
#' abundance differences but non-significant adjusted p-values
#' can also appear in the plot.
#'
#' The resulting plot displays log2 fold changes as horizontal
#' bars centered around zero. Colors represent the abundance
#' classification, distinguishing increased, decreased and
#' non-significant metabolites.
#'
#' The function requires finite log2 fold changes and valid nominal
#' p-values in the selected comparison. Missing adjusted p-values
#' are allowed and are classified as non-significant.
#'
#' @return
#' Returns the updated \code{metabol_project} object invisibly.
#'
#' The generated visualization is stored in an object of class
#' \code{metabol_dam}, containing:
#' \describe{
#'  \item{summary}{General differential abundance overview,
#'  including the selected contrast, experimental groups,
#'  total number of metabolites, abundance classification counts
#'  and number of features displayed.}
#'  \item{groups}{Identifiers of the test and reference groups.}
#'  \item{dam_table}{Complete differential abundance results for
#'  the selected contrast, including feature identifiers,
#'  log2 fold changes, p-values, adjusted p-values and abundance
#'  classifications.}
#'  \item{top_features}{Subset of metabolites selected for
#'  visualization, containing the most negative and positive
#'  log2 fold changes.}
#'  \item{plot}{Generated ggplot object.}
#'  \item{processing_info}{Information about the visualization
#'  parameters and processing configuration, including contrast,
#'  selection size, adjusted p-value threshold, colors and
#'  processing timestamp.}
#' }
#'
#' @examples
#' \dontrun{
#' # Generate a basic differential abundance visualization
#' my_project <- metabol_dam(
#'   project = my_project
#' )
#'
#' # Specify the comparison contrast
#' my_project <- metabol_dam(
#'   project = my_project,
#'   contrast = "Treatment_vs_Control"
#' )
#'
#' # Display more metabolites in each direction
#' my_project <- metabol_dam(
#'   project = my_project,
#'   top_n = 20
#' )
#'
#' # Use a more stringent adjusted p-value threshold
#' my_project <- metabol_dam(
#'   project = my_project,
#'   padj_cutoff = 0.01
#' )
#'
#' # Customize abundance category colors
#' my_project <- metabol_dam(
#'   project = my_project,
#'   colors = c(
#'     "Decreased" = "#3B4CC0",
#'     "Not significant" = "grey80",
#'     "Increased" = "#D7191C"
#'   )
#' )
#'
#' # Generate and store the plot without displaying it
#' my_project <- metabol_dam(
#'   project = my_project,
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}},
#' \code{\link{metabol_heatmap}},
#' \code{\link{metabol_boxplot}}
#'
#' @export

metabol_dam <- function(
    project,
    contrast = NULL,
    top_n = 10,
    padj_cutoff = 0.05,
    colors = NULL,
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

if (!is.numeric(top_n) ||
    length(top_n) != 1L ||
    is.na(top_n) ||
    !is.finite(top_n) ||
    top_n < 1 ||
    top_n != floor(top_n) ||
    top_n > .Machine$integer.max) {

  stop(
    "'top_n' must be a positive integer.",
    call. = FALSE
  )
}

top_n <- as.integer(top_n)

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
# 2.3. Logical arguments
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
# 2.4. Contrast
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
# 2.5. Group colors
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

if (!is.numeric(df$log2FC)) {
  stop(
    "'log2FC' must be numeric.",
    call. = FALSE
  )
}

if (any(!is.finite(df$log2FC))) {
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
# 6. Classify differential abundance
# =============================================================================

df$Abundance <- "Not significant"

df$Abundance[
  !is.na(df$padj) &
    df$padj < padj_cutoff &
    df$log2FC > 0
] <- "Increased"

df$Abundance[
  !is.na(df$padj) &
    df$padj < padj_cutoff &
    df$log2FC < 0
] <- "Decreased"

df$Abundance <- factor(
  df$Abundance,
  levels = c(
    "Decreased",
    "Not significant",
    "Increased"
  )
)

# ===============================================
# 6.1. Summary counts
# ===============================================

n_increased <- sum(df$Abundance == "Increased")

n_decreased <- sum(df$Abundance == "Decreased")

n_significant <- n_increased + n_decreased

n_not_significant <- sum(
  df$Abundance == "Not significant"
)

# =============================================================================
# 7. Select top features
# =============================================================================

negative_features <- df[df$log2FC < 0, , drop = FALSE]
positive_features <- df[df$log2FC > 0, , drop = FALSE]

negative_features <- negative_features[
  order(negative_features$log2FC),
  ,
  drop = FALSE
]

positive_features <- positive_features[
  order(positive_features$log2FC, decreasing = TRUE),
  ,
  drop = FALSE
]

top_down <- utils::head(negative_features, top_n)
top_up <- utils::head(positive_features, top_n)

top_features <- rbind(top_down, top_up)

if (nrow(top_features) == 0L) {
  stop(
    "No features with non-zero log2FC values are available for plotting.",
    call. = FALSE
  )
}

top_features$Abundance <- droplevels(top_features$Abundance)

top_features <- top_features[
  order(top_features$log2FC),
  ,
  drop = FALSE
]

rownames(top_features) <- NULL

# =============================================================================
# 8. Prepare visualization
# =============================================================================

# ===============================================
# 8.1. Resolve colors
# ===============================================

default_colors <- c(
  "Decreased" = "#377EB8",
  "Not significant" = "grey75",
  "Increased" = "#E64B35"
)

if (is.null(colors)) {

  plot_colors <- default_colors

} else {

  if (!is.null(names(colors))) {

    missing_colors <- setdiff(
      names(default_colors),
      names(colors)
    )

    if (length(missing_colors) > 0L) {
      stop(
        paste0(
          "Missing colors for the following categories: ",
          paste(missing_colors, collapse = ", "),
          "."
        ),
        call. = FALSE
      )
    }

    plot_colors <- colors[names(default_colors)]

  } else {

    if (length(colors) != 3L) {
      stop(
        paste0(
          "When colors are unnamed, exactly three colors must be provided ",
          "in the following order: Decreased, Not significant, Increased."
        ),
        call. = FALSE
      )
    }

    plot_colors <- colors
    names(plot_colors) <- names(default_colors)
  }
}

# ===============================================
# 8.2. Resolve visualization labels
# ===============================================

x_label <- "log2 fold-change"

title_label <- paste(
  "Differentially Abundant Metabolites"
)

# ===============================================
# 8.3. Prepare feature labels
# ===============================================

top_features$Feature <- factor(
  top_features$Feature,
  levels = top_features$Feature
)

# ===============================================
# 8.4. Initialize plot
# ===============================================

p <- ggplot2::ggplot(
  top_features,
  ggplot2::aes(
    x = .data$log2FC,
    y = .data$Feature,
    fill = .data$Abundance
  )
)

# ===============================================
# 8.5. Add waterfall bars
# ===============================================

p <- p +
  ggplot2::geom_col(
    width = 0.75,
    color = "grey25",
    linewidth = 0.25
  ) +
  ggplot2::geom_vline(
    xintercept = 0,
    color = "grey30",
    linewidth = 0.5
  )

# ===============================================
# 8.6. Finalize plot
# ===============================================

p <- p +
  ggplot2::scale_fill_manual(
    values = plot_colors,
    drop = FALSE
  ) +
  ggplot2::labs(
    title = title_label,
    x = x_label,
    y = NULL,
    fill = "Abundance"
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(
    legend.position = "bottom",
    plot.title = ggplot2::element_text(
      size = 13
    ),
    axis.text.y = ggplot2::element_text(
      size = 10
    ),
    axis.title.x = ggplot2::element_text(
      margin = ggplot2::margin(t = 10)
    ),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank()
  )

# =============================================================================
# 9. Build summary
# =============================================================================

dam_overview <- list(
  contrast = selected_contrast,
  test_group = test_group,
  reference_group = reference_group,
  n_features = nrow(df),
  n_increased = n_increased,
  n_decreased = n_decreased,
  n_significant = n_significant,
  n_not_significant = n_not_significant,
  n_top_features = nrow(top_features)
)

processing_info <- list(
  contrast = selected_contrast,
  top_n = top_n,
  padj_cutoff = padj_cutoff,
  colors = plot_colors,
  selection_method = "Top log2FC values in each direction"
)

# =============================================================================
# 9.1. Build final object
# =============================================================================

obj <- list(
  timestamp = Sys.time(),
  summary = list(
    overview = dam_overview
  ),
  groups = list(
    reference = reference_group,
    test = test_group
  ),
  dam_table = df,
  top_features = top_features,
  plot = p,
  processing_info = processing_info
)

class(obj) <- "metabol_dam"

# =============================================================================
# 10. Attach results to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "dam"
)

# =============================================================================
# 11. Display plot
# =============================================================================

if (plot) {
  print(p)
}

# =============================================================================
# 12. Print analysis summary
# =============================================================================

if (verbose) {

  .print_header("Differentially Abundant Metabolites")

  .print_block("Comparison overview", function() {

    cat(
      "Contrast:                    ",
      test_group,
      " vs ",
      reference_group,
      "\n",
      sep = ""
    )

    cat("Total metabolites:           ", nrow(df), "\n", sep = "")
    cat("Significantly increased:     ", n_increased, "\n", sep = "")
    cat("Significantly decreased:     ", n_decreased, "\n", sep = "")
    cat("Not significant:             ", n_not_significant, "\n", sep = "")
  })

  .print_block("Analysis settings", function() {

    cat("Adjusted p-value cutoff:     ", padj_cutoff, "\n", sep = "")
    cat("Max features per direction:  ", top_n, "\n", sep = "")
    cat("Features displayed:          ", nrow(top_features), "\n", sep = "")
  })
}

# =============================================================================
# 13. Return
# =============================================================================

invisible(proj)

}
