# Run the method CLIs in independent processes and verify overlapping ownership.
# The returned launcher is also used for the reuse and combined-report checks.
check_concurrent_cli <- function(app, repo, common, out, groups, timeout) {
  run <- function(group, extra = character(), label = group) {
    script <- file.path(repo, "tools", paste0(app, "-", group, ".R"))
    log <- file.path(out, paste0(label, ".log"))
    system2(file.path(R.home("bin"), "Rscript"), shQuote(c(script, common, extra)),
            stdout = log, stderr = log)
  }

  locks <- file.path(out, "run", "_meta/locks", paste0(groups, ".lock/owner.json"))
  jobs <- lapply(groups, function(group) parallel::mcparallel(run(group), mc.set.seed = FALSE))
  start <- proc.time()[["elapsed"]]
  succeeded <- logical()
  overlap <- FALSE
  while (length(jobs)) {
    overlap <- overlap || all(file.exists(locks))
    done <- parallel::mccollect(jobs, wait = FALSE)
    if (length(done)) {
      succeeded <- c(succeeded, vapply(done, identical, logical(1), 0L))
      jobs <- Filter(function(job) !as.character(job$pid) %in% names(done), jobs)
    }
    if (proc.time()[["elapsed"]] - start > timeout)
      stop("Concurrent CLI check timed out. Inspect the logs and stop its workers in ", out)
    if (length(jobs)) Sys.sleep(0.1)
  }
  stopifnot(overlap, length(succeeded) == length(groups), all(succeeded))
  run
}
