#' Extract and visualize metabolite VIP scores
#'
#' @description
#' Extracts and ranks variable importance in projection (VIP) scores from
#' previously fitted partial least squares discriminant analysis (PLS-DA)
#' or orthogonal partial least squares discriminant analysis (OPLS-DA) models.
#'
#' The function allows the selection of a specific PLS-DA component or
#' OPLS-DA VIP type (predictive or orthogonal), and identifies the
#' highest-ranked metabolites according to their VIP scores.
#'
#' When visualization is enabled, the function generates a VIP ranking
#' plot and a complementary group-wise abundance heatmap. The heatmap
#' displays the mean normalized abundance of selected features across
#' experimental groups, expressed as Z-scores.
#'
#' The results are stored in the project's analyses slot as a
#' \code{metabol_vip} object.
#'
#' @param project A \code{metabol_project} object containing a previously
#' fitted PLS-DA or OPLS-DA analysis.
#'
#' @param method Character specifying the analysis from which VIP scores
#' will be extracted. Accepted values are \code{"plsda"} and
#' \code{"oplsda"}. Default is \code{"plsda"}.
#'
#' @param component Integer specifying the PLS-DA component from which
#' VIP scores will be extracted. Only relevant when
#' \code{method = "plsda"}. Default is \code{1}.
#'
#' @param vip_type Character specifying the type of VIP scores to extract
#' from an OPLS-DA model. Accepted values are \code{"predictive"} and
#' \code{"orthogonal"}. Only relevant when \code{method = "oplsda"}.
#' Default is \code{"predictive"}.
#'
#' @param top_n Integer specifying the maximum number of highest-ranked
#' features to retain for visualization and summary. If fewer valid VIP
#' scores are available, all available features are retained.
#' Default is \code{20}.
#'
#' @param group_col Optional character specifying the metadata column
#' containing experimental group assignments. If \code{NULL} (default),
#' the grouping variable used in the original PLS-DA or OPLS-DA analysis
#' is automatically retrieved.
#'
#' @param plot Logical. If \code{TRUE} (default), generates a VIP ranking
#' plot, a group-wise abundance heatmap, and a combined visualization
#' using \code{ggplot2} and \code{patchwork}.
#'
#' @param verbose Logical. If \code{TRUE} (default), displays an analysis
#' summary in the console, including model information, VIP ranking,
#' and sample distribution across groups.
#'
#' @return
#' An updated \code{metabol_project} object containing the VIP analysis
#' results in \code{project$analyses$vip}.
#'
#' The returned \code{metabol_vip} object includes:
#' \itemize{
#' \item \code{timestamp}: Date and time at which the analysis was performed.
#' \item \code{method}: Analysis method used to obtain VIP scores.
#' \item \code{vip_type}: Type of VIP scores selected. For PLS-DA,
#' this is always \code{"predictive"}.
#' \item \code{component}: Selected PLS-DA component, or \code{NULL}
#' for OPLS-DA.
#' \item \code{vip}: Data frame containing the available VIP scores,
#' including feature names, scores, and component or VIP type information.
#' \item \code{top_vip}: Data frame containing the selected highest-ranked
#' features.
#' \item \code{mean_matrix}: Matrix containing mean normalized abundances
#' of selected features across experimental groups.
#' \item \code{zscore_matrix}: Matrix containing group-wise mean abundances
#' transformed into Z-scores for each feature.
#' \item \code{heatmap_data}: Long-format data frame used to generate
#' the abundance heatmap.
#' \item \code{group_distribution}: Number of samples included in each
#' experimental group.
#' \item \code{parameters}: List containing the parameters used in the
#' analysis, including the grouping variable and number of selected features.
#' \item \code{processing_info}: Information about the samples, grouping
#' levels, abundance summaries, heatmap scaling, and VIP score source.
#' \item \code{plots}: List containing the VIP ranking plot, abundance
#' heatmap, and combined visualization. If \code{plot = FALSE},
#' these elements are stored as \code{NULL}.
#' }
#'
#' @details
#' This function extracts VIP scores from an existing PLS-DA or OPLS-DA
#' model. It does not fit a new model or modify the original analysis.
#'
#' For PLS-DA, VIP scores are extracted from the selected latent component.
#' Different components may capture distinct aspects of the relationship
#' between the metabolite profiles and the experimental groups.
#'
#' For OPLS-DA, two types of VIP scores are available:
#' \itemize{
#'  \item \code{"predictive"}: Represents the contribution of each feature
#'  to the predictive component, which captures variation in the feature
#'  matrix (\eqn{X}) associated with the response variable (\eqn{Y}).
#'  These scores are relevant when investigating features contributing
#'  to group discrimination.
#'  \item \code{"orthogonal"}: Represents the contribution of each feature
#'  to orthogonal variation in \eqn{X}, which is unrelated to the
#'  predictive component and the response variable \eqn{Y}.
#'  These scores should not be interpreted as discriminative biomarkers.
#'  However, orthogonal variation may reflect biologically or analytically
#'  relevant sources of variation unrelated to the class separation
#'  investigated by the model.
#' }
#'
#' The conventional VIP threshold of 1 is displayed as a reference in
#' the ranking plot. Features with VIP scores greater than or equal to
#' 1 are commonly considered to have above-average importance in the
#' model. However, this threshold is not a statistical significance test
#' and should not be interpreted as evidence of differential abundance.
#'
#' The abundance heatmap provides a complementary descriptive view of
#' the selected features. Mean normalized abundances are calculated
#' separately for each experimental group using all available samples
#' with valid group assignments. Z-scores are then calculated across
#' group means for each feature, allowing visualization of relative
#' abundance patterns between groups.
#'
#' For PLS-DA, VIP scores originate from the fitted model, whereas the
#' abundance heatmap uses the normalized data available in the project.
#' Therefore, the heatmap is descriptive and does not represent the
#' model's training data or an additional statistical test.
#'
#' The function requires normalized metabolomics data and a valid
#' grouping variable to generate the abundance heatmap.
#'
#' @examples
#' \dontrun{
#' # Extract VIP scores from the first PLS-DA component
#' my_project <- metabol_vip(
#'   project = my_project,
#'   method = "plsda",
#'   component = 1,
#'   top_n = 20
#' )
#'
#' # Extract VIP scores from the second PLS-DA component
#' my_project <- metabol_vip(
#'   project = my_project,
#'   method = "plsda",
#'   component = 2,
#'   top_n = 20
#' )
#'
#' # Extract predictive VIP scores from OPLS-DA
#' my_project <- metabol_vip(
#'   project = my_project,
#'   method = "oplsda",
#'   vip_type = "predictive",
#'   top_n = 20
#' )
#'
#' # Extract orthogonal VIP scores from OPLS-DA
#' my_project <- metabol_vip(
#'   project = my_project,
#'   method = "oplsda",
#'   vip_type = "orthogonal",
#'   top_n = 20
#' )
#'
#' # Specify a grouping variable and disable visualization
#' my_project <- metabol_vip(
#'   project = my_project,
#'   method = "plsda",
#'   component = 1,
#'   group_col = "Group",
#'   plot = FALSE,
#'   verbose = FALSE
#' )
#' }
#'
#' @seealso
#' \code{\link{metabol_plsda}},
#' \code{\link{metabol_oplsda}},
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_heatmap}}
#'
#' @export

metabol_vip <- function(
    project,
    method = c("plsda", "oplsda"),
    component = 1,
    vip_type = c("predictive", "orthogonal"),
    top_n = 20,
    group_col = NULL,
    plot = TRUE,
    verbose = TRUE
) {

# =============================================================================
# 0. Check dependencies
# =============================================================================

if (plot) {
.check_dependencies(c(
  "ggplot2",
  "patchwork"
))
}

# =============================================================================
# 1. Get active project
# =============================================================================

proj <- project

# =============================================================================
# 2. Validate input and arguments
# =============================================================================

# ===============================================
# 2.1. Project validation
# ===============================================

if (!inherits(proj, "metabol_project")) {
  stop(
    "'project' must be a metabol_project object.",
    call. = FALSE
  )
}

# ===============================================
# 2.2. Method
# ===============================================

method <- match.arg(
  method,
  choices = c("plsda", "oplsda")
)

# ===============================================
# 2.3. Component
# ===============================================

if (method == "plsda") {

  if (!is.numeric(component) ||
      length(component) != 1L ||
      is.na(component) ||
      !is.finite(component) ||
      component < 1 ||
      component != floor(component)) {

    stop(
      "'component' must be a positive integer for PLS-DA.",
      call. = FALSE
    )
  }

  component <- as.integer(component)

}

# ===============================================
# 2.4. VIP type
# ===============================================

if (method == "oplsda") {

  vip_type <- match.arg(
    vip_type,
    choices = c("predictive", "orthogonal")
  )

}

# ===============================================
# 2.5. Top N
# ===============================================

if (!is.numeric(top_n) ||
    length(top_n) != 1L ||
    is.na(top_n) ||
    !is.finite(top_n) ||
    top_n < 1 ||
    top_n != floor(top_n)) {

  stop(
    "'top_n' must be a positive integer.",
    call. = FALSE
  )
}

top_n <- as.integer(top_n)

# ===============================================
# 2.6. Group column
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

# ===============================================
# 2.7. Logical arguments
# ===============================================

logical_args <- list(
  plot = plot,
  verbose = verbose
)

invalid_logical <- names(logical_args)[
  !vapply(
    logical_args,
    function(x) {
      is.logical(x) &&
        length(x) == 1L &&
        !is.na(x)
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
# 3. Retrieve selected analysis
# =============================================================================

analysis <- switch(
  method,
  plsda = .get_plsda_data(proj),
  oplsda = .get_oplsda_data(proj)
)

if (is.null(analysis)) {
  stop(
    sprintf(
      "No %s analysis was found in the project. Run metabol_%s() first.",
      toupper(method),
      method
    ),
    call. = FALSE
  )
}

# =============================================================================
# 4. Extract VIP scores
# =============================================================================

vip_data <- .extract_metabol_vip(
  analysis = analysis,
  method = method,
  component = component,
  vip_type = vip_type
)

if (nrow(vip_data) == 0L) {
  stop(
    "No valid VIP scores were available for the selected analysis.",
    call. = FALSE
  )
}

# Select top-ranked features
vip_data <- vip_data[
  order(vip_data$VIP, decreasing = TRUE),
  ,
  drop = FALSE
]

top_vip <- utils::head(vip_data, top_n)

if (nrow(top_vip) == 0L) {
  stop(
    "No features are available for VIP visualization.",
    call. = FALSE
  )
}

if (verbose && nrow(top_vip) < top_n) {
  message(
    sprintf(
      "Only %d valid VIP scores were available; all will be displayed.",
      nrow(top_vip)
    )
  )
}

# =============================================================================
# 5. Retrieve grouping variable
# =============================================================================

if (is.null(group_col)) {

  group_col <- switch(
    method,
    plsda = analysis$processing_info$group_col,
    oplsda = analysis$parameters$group_col
  )

}

if (is.null(group_col) ||
    !is.character(group_col) ||
    length(group_col) != 1L ||
    is.na(group_col) ||
    trimws(group_col) == "") {

  stop(
    "Could not retrieve a valid grouping variable from the selected analysis.",
    call. = FALSE
  )

}

# Retrieve normalization method
normalization_method <- switch(
  method,
  plsda = analysis$processing_info$normalization_method,
  oplsda = analysis$parameters$normalization_method
)

# =============================================================================
# 6. Prepare VIP visualization data
# =============================================================================

vip_plot_data <- .prepare_metabol_vip_plot_data(
  project = proj,
  top_vip = top_vip,
  group_col = group_col
)

# Update selected VIP features after matrix validation
top_vip <- vip_plot_data$top_vip

# =============================================================================
# 7. Generate VIP plots
# =============================================================================

plots <- list(
  vip = NULL,
  heatmap = NULL,
  combined = NULL
)

if (plot) {

  # ===============================================
  # 7.1 VIP ranking
  # ===============================================

  # Preserve VIP ranking order across both plots
  feature_levels <- rev(
    as.character(vip_plot_data$top_vip$Feature)
  )

  vip_plot_data$top_vip$Feature <- factor(
    vip_plot_data$top_vip$Feature,
    levels = feature_levels
  )

  vip_plot_data$heatmap_data$Feature <- factor(
    vip_plot_data$heatmap_data$Feature,
    levels = feature_levels
  )

  vip_plot <- ggplot2::ggplot(
    vip_plot_data$top_vip,
    ggplot2::aes(
      x = .data$VIP,
      y = .data$Feature
    )
  ) +

    ggplot2::geom_col(
      fill = "#3976A8",
      width = 0.7
    ) +

    ggplot2::geom_vline(
      xintercept = 1,
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +

    ggplot2::labs(
      title = "VIP ranking",
      x = "VIP score",
      y = NULL
    ) +

    ggplot2::theme_minimal(base_size = 11) +

    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 12
      ),
      axis.text.y = ggplot2::element_text(
        size = 10
      ),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )


  # ===============================================
  # 7.2 Group-wise abundance heatmap
  # ===============================================

  heatmap_plot <- ggplot2::ggplot(
    vip_plot_data$heatmap_data,
    ggplot2::aes(
      x = .data$Group,
      y = .data$Feature,
      fill = .data$Zscore
    )
  ) +

    ggplot2::geom_tile(
      color = "white",
      linewidth = 0.3
    ) +

    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      na.value = "grey85",
      name = "Z-score"
    ) +

    ggplot2::labs(
      title = "Abundance",
      x = NULL,
      y = NULL
    ) +

    ggplot2::theme_minimal(base_size = 10) +

    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 11
      ),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        size = 10
      ),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "right"
    )

  # ===============================================
  # 7.3 Combine plots
  # ===============================================

  method_label <- switch(
    method,
    plsda = "PLS-DA",
    oplsda = "OPLS-DA"
  )

  plot_title <- if (method == "plsda") {
    paste0(method_label, " VIP analysis: component ", component)
  } else {
    paste0(
      method_label,
      " VIP analysis: ",
      vip_type,
      " scores"
    )
  }

  combined_plot <- vip_plot +
    heatmap_plot +

    patchwork::plot_layout(
      widths = c(1.6, 0.4)
    ) +

    patchwork::plot_annotation(
      title = plot_title
    )

  # Store plots
  plots$vip <- vip_plot
  plots$heatmap <- heatmap_plot
  plots$combined <- combined_plot

}

# =============================================================================
# 8. Display plots
# =============================================================================

if (plot) {
  print(plots$combined)
}

# =============================================================================
# 9. Organize VIP results
# =============================================================================

selected_vip_type <- if (method == "oplsda") {
  vip_type
} else {
  "predictive"
}

obj <- list(

  timestamp = Sys.time(),

  method = method,

  vip_type = selected_vip_type,

  component = if (method == "plsda") {
    component
  } else {
    NULL
  },

  vip = vip_data,
  top_vip = vip_plot_data$top_vip,
  mean_matrix = vip_plot_data$mean_matrix,
  zscore_matrix = vip_plot_data$zscore_matrix,
  heatmap_data = vip_plot_data$heatmap_data,
  group_distribution = vip_plot_data$sample_counts,

  parameters = list(
    group_col = group_col,
    top_n_requested = top_n,
    top_n_displayed = nrow(vip_plot_data$top_vip),
    method = method,
    vip_type = selected_vip_type,
    component = if (method == "plsda") component else NULL
  ),

  processing_info = list(
    sample_col = vip_plot_data$sample_col,
    n_samples = vip_plot_data$n_samples,
    normalization_method = normalization_method,
    group_levels = vip_plot_data$group_levels,
    abundance_summary = "Group-wise mean of normalized abundances",
    heatmap_scaling = "Z-score across group means for each feature",
    vip_source = if (method == "plsda") {
      "PLS-DA model"
    } else {
      "OPLS-DA model"
    }
  ),

  plots = plots

)

class(obj) <- "metabol_vip"

# =============================================================================
# 10. Attach to project
# =============================================================================

proj <- .attach_to_project(
  proj,
  obj,
  slot = "analyses",
  subtype = "vip"
)

# =============================================================================
# 11. Print analysis summary
# =============================================================================

if (verbose) {

  .print_header("VIP Analysis")

  # =============================================
  # 11.1. Analysis summary
  # =============================================

  .print_block("Analysis Summary", function() {

    cat(
      "Method:                    ",
      toupper(method),
      "\n"
    )

    if (method == "plsda") {

      cat(
        "Component:                 ",
        component,
        "\n"
      )

    } else {

      cat(
        "VIP type:                  ",
        vip_type,
        "\n"
      )

    }

    cat(
      "Grouping variable:         ",
      group_col,
      "\n"
    )

    cat(
      "Normalization:             ",
      normalization_method,
      "\n"
    )

    cat(
      "Samples:                   ",
      vip_plot_data$n_samples,
      "\n"
    )

    cat(
      "Groups:                    ",
      length(vip_plot_data$group_levels),
      "\n"
    )

  })

  # =============================================
  # 11.2. VIP ranking
  # =============================================

  .print_block("VIP Ranking", function() {

    cat(
      "Available VIP scores:      ",
      nrow(vip_data),
      "\n"
    )

    cat(
      "Selected features:         ",
      nrow(vip_plot_data$top_vip),
      "\n"
    )

    cat(
      "Top N requested:           ",
      top_n,
      "\n"
    )

    cat(
      "VIP range:                 ",
      sprintf(
        "%.3f - %.3f",
        min(vip_data$VIP),
        max(vip_data$VIP)
      ),
      "\n"
    )

    cat(
      "Features with VIP >= 1:    ",
      sum(vip_data$VIP >= 1),
      "\n"
    )

  })

  # =============================================
  # 11.3. Group distribution
  # =============================================

  .print_block("Group Distribution", function() {

    group_summary <- paste(
      sprintf(
        "%s (n=%d)",
        vip_plot_data$sample_counts$Group,
        vip_plot_data$sample_counts$N
      ),
      collapse = ", "
    )

    cat(
      "Samples per group:         ",
      group_summary,
      "\n"
    )
  })

  # =============================================
  # 11.4. OPLS-DA interpretation
  # =============================================

  if (method == "oplsda" && vip_type == "orthogonal") {

    .print_block("Orthogonal scores Interpretation", function() {

      cat(
        "Orthogonal VIP scores represent the contribution\n"
      )

      cat(
        "of each feature to X variation unrelated to Y.\n"
      )

      cat(
        "They should not be interpreted as discriminative biomarkers.\n"
      )
    })
  }

}

# =============================================================================
# 12. Return updated project
# =============================================================================

return(invisible(proj))

}
