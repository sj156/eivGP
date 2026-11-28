# Author: Xinye Chen. ADNI and OAI group ownership and immutable fitting provenance.
repo <- Sys.getenv("EIVGP_TEST_REPO")
stopifnot(nzchar(repo))

for (app in c("adni", "oai")) {
  entry <- new.env(parent = globalenv())
  sys.source(file.path(repo, "tools", paste0(app, "-tools.R")), envir = entry)
  api <- entry[[paste0(app, "_load_api")]](repo)
  lock <- api[[paste0(app, "_execution_lock")]]
  identity <- api[[paste0(app, "_workflow_identity")]]

  testthat::test_that(paste(app, "allows independent writers and blocks conflicting locks"), {
    root <- tempfile()
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    set.seed(19)
    rng <- .Random.seed
    held <- paste(toupper(app), "lock is held")
    locks <- file.path(root, "_meta/locks", paste0(c("eivGP", "competitors"), ".lock"))
    lock(root, "eivGP", function() {
      testthat::expect_error(lock(root, "eivGP", function() NULL), held)
      testthat::expect_error(lock(root, "report", function() NULL), held)
      lock(root, "competitors", function() {
        testthat::expect_true(all(file.exists(file.path(locks, "owner.json"))))
      })
    })
    testthat::expect_identical(.Random.seed, rng)
    testthat::expect_false(any(dir.exists(locks)))
    testthat::expect_error(lock(root, "eivGP", function() stop("worker error")), "worker error")
    testthat::expect_false(dir.exists(locks[1]))
    dir.create(file.path(root, ".application.lock"))
    testthat::expect_error(lock(root, "competitors", function() NULL), "earlier exclusive executor")
  })

  testthat::test_that(paste(app, "preserves old receipts and rejects numerical changes"), {
    root <- tempfile()
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    # Early OAI results also used the ADNI schema name.
    old <- list(schema = "adni-upstream-screening-v2", application = list(old = "abc"),
                modules = "same", burn = 5000L, stages = 50000L, chains = 4L,
                inputs = "fixed", plan = app)
    path <- file.path(root, "workflow_identity.rds")
    saveRDS(old, path)
    before <- tools::md5sum(path)
    current <- old
    current$schema <- paste0(app, "-upstream-screening-v2")
    current$application <- setNames(list("def"), app)
    testthat::expect_identical(identity(path, current), old)
    testthat::expect_identical(tools::md5sum(path), before)
    current$burn <- 500L
    testthat::expect_error(identity(path, current), "settings, package modules or inputs differ")
    testthat::expect_identical(tools::md5sum(path), before)
  })
}
