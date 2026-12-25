#' Initialize a metabolomics project
#'
#' @description
#' Creates an empty metabolomics project to organize input data,
#' preprocessing results, and downstream analyses within a
#' centralized project object.
#'
#' @param project_name Optional character string specifying the project
#' name. If \code{NULL}, the default name \code{"metabol_project"} is used.
#'
#' @return
#' Invisibly returns an object of class \code{metabol_project}, containing
#' the following components:
#' \describe{
#'  \item{project_info}{A list containing project metadata, including
#'  a unique identifier \code{id}, project name \code{name}, and creation
#'  timestamp \code{created}.}
#'  \item{input}{A list reserved for original input data. The
#'  \code{metabol_data} element is initialized as \code{NULL}.}
#'  \item{data}{An initially empty list for processed data, such as
#'  normalized feature matrices.}
#'  \item{analyses}{An initially empty list for downstream analytical
#'  results.}
#'  \item{version}{The version of \code{autometabR} used to initialize
#'  the project.}
#' }
#'
#' @details
#' Each project receives a unique identifier generated using a universally
#' unique identifier (UUID), as well as a creation timestamp.
#'
#' The \code{metabol_project} object serves as the central container
#' throughout the \code{autometabR} workflow. Imported data, preprocessing
#' results, and analytical outputs are organized into dedicated
#' components, helping maintain data traceability and reproducibility.
#'
#' The project is initialized without metabolomics data. Use
#' [metabol_import()] to add quantitative feature data and sample
#' metadata.
#'
#' @examples
#' # Initialize a new metabolomics project
#'   my_project <- metabol_project()
#'
#' # Initialize a project with a custom name
#' another_project <- metabol_project(
#'   project_name = "another_name"
#' )
#'
#' # Inspect project metadata
#' my_project$project_info
#'
#' # Inspect the project structure
#' str(my_project)
#'
#' @seealso
#' \code{\link{metabol_import}},
#' \code{\link{metabol_qc}},
#' \code{\link{metabol_normalize}},
#' \code{\link{metabol_compare}}
#'
#' @export

metabol_project <- function(
    project_name = NULL) {

  project_id <- uuid::UUIDgenerate()

  obj <- list(

    project_info = list(
      id = project_id,
      name = if (is.null(project_name)) {
        "metabol_project"
      } else {
        project_name
      },
      created = Sys.time()
    ),

    input = list(
      metabol_data = NULL
    ),

    data = list(),
    analyses = list(),

    version = as.character(
      utils::packageVersion("autometabR")
    )
  )

  class(obj) <- "metabol_project"

  message("New metabolomics project initialized.")

  invisible(obj)
}
