# Settings shared by the Study I and Study II paper workflows.
study_paper_lane <- function(study, lane, args) {
  if (any(c("phase", "component", "stage", "competitors") %in% names(args))) {
    stop("This script runs the complete paper workload; select methods if needed, not phase/component/stage")
  }
  action <- if (is.null(args$action)) "plan" else args$action
  if (!action %in% c("plan", "data", "run", "report")) stop("action must be plan, data, run or report")
  if (!is.null(args$profile) && args$profile != "paper") stop("Use profile=paper")
  if (is.null(args$cores)) args$cores <- "12"
  budget <- suppressWarnings(as.integer(args$cores))
  if (length(budget) != 1L || is.na(budget) || budget < 4L ||
      as.character(budget) != as.character(args$cores)) {
    stop("Paper reproduction requires an integer cores budget >=4, retaining four chains per fit")
  }
  args$action <- action
  args$profile <- "paper"
  if (is.null(args$output)) {
    args$output <- file.path(path.expand("~/eivGP-results"), paste(study, lane, sep = "-"))
  }

  original <- if (lane == "eivGP") "FULL" else c("UC-GP", "LVGP", "EzGP")
  extra <- if (lane == "competitors") paste0(original, "-CC") else if (study == "study2") "CUT"
  available <- c(original, extra)
  selected <- if (is.null(args$methods)) available else strsplit(args$methods, ",", fixed = TRUE)[[1L]]
  if (!length(selected) || anyDuplicated(selected) || any(!selected %in% available)) {
    stop("Allowed methods: ", paste(available, collapse = ", "))
  }
  core_methods <- intersect(selected, original)
  core <- NULL
  if (length(core_methods)) {
    core <- args[intersect(names(args), study_paper_core_options)]
    core$component <- if (lane == "eivGP") "core" else "core-competitors"
    core$competitors <- if (lane == "eivGP") "none" else paste(core_methods, collapse = ",")
  }
  list(args = args, selected = selected, core = core)
}

study_paper_core_options <- c("action", "profile", "output", "data-root", "cores", "mixing-plots",
                              "checkpoint-seconds", "checkpoint-iterations", "checkpoint-after-seconds")

study_paper_check_settings <- function(args, allowed, fixed) {
  unknown <- setdiff(names(args), allowed)
  if (length(unknown)) stop("Unknown options: ", paste(unknown, collapse = ", "))
  for (key in intersect(names(args), names(fixed))) {
    if (!identical(as.character(args[[key]]), fixed[[key]])) {
      stop("Paper fixes ", key, "=", fixed[[key]], "; use the package API for sensitivity studies")
    }
  }
}

# Read the selected core tables for a manuscript study from a saved result archive.
study_paper_tables <- function(study, repo_root, results_root, tables_dir = "",
                               competitor_dir = NULL, mixing_plots = FALSE) {
  if (nzchar(tables_dir)) {
    source <- tables_dir
  } else {
    manifest <- file.path(repo_root, "paper", "manifests", study, "manifest.json")
    export <- jsonlite::read_json(manifest)$current_primary_export$raw_tables
    source <- file.path(results_root, export)
  }
  if (!file.exists(file.path(source, "predictive_metrics.csv"))) {
    stop("Selected paper export not found: ", source)
  }
  results <- eivGP::read_study_results(source, competitor_dir)
  if (isTRUE(mixing_plots)) eivGP::save_mixing_plots(source)
  list(source = source, summary = eivGP::summarize_comparison(results),
       diagnostics = results$diagnostics)
}
