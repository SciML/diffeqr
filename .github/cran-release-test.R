workflow <- yaml::read_yaml(".github/workflows/cran-release.yml")
build_job <- workflow$jobs[["build-check"]]
attach_job <- workflow$jobs$attach

find_step <- function(job, name) {
  found <- Filter(function(step) identical(step$name, name), job$steps)
  if (length(found) != 1L) stop("Expected one step named ", name)
  found[[1]]
}

# Runs the workflow's own `run` blocks in a fixture package, resolving step and job outputs
run_workflow <- function(tag = "", event = "workflow_dispatch", attach = TRUE,
                         tamper_after = "", rules = "required_reviewers") {
  work <- tempfile()
  log <- tempfile()
  dir.create(file.path(work, "bin"), recursive = TRUE)
  old_wd <- setwd(work)
  on.exit({
    setwd(old_wd)
    unlink(c(work, log), recursive = TRUE)
  })
  writeLines(c(
    "Package: releasefixture",
    "Version: 2.1.0",
    "Title: Release Workflow Test Fixture",
    "Description: A source tarball for testing the workflow.",
    'Authors@R: person("Test", "Author", email = "test@example.org", role = c("aut", "cre"))',
    "License: MIT"
  ), "DESCRIPTION")
  writeLines(character(), "NAMESPACE")
  reviewers <- if (rules == "required_reviewers") ',"reviewers":[{"type":"User"}]' else ""
  writeLines(sprintf('{"protection_rules":[{"type":"%s"%s}]}', rules, reviewers), "environment.json")
  writeLines(c(
    "#!/bin/bash",
    'if [ "$1" = api ]; then',
    '  [ "$2" = repos/owner/repo/environments/cran-submission ] || exit 1',
    '  exec jq -r "$4" environment.json',
    "fi",
    'echo "$*" >> uploads',
    'sha256sum "${@: -1}" >> uploads'
  ), "bin/gh")
  Sys.chmod("bin/gh", "755")

  context <- list("secrets.GITHUB_TOKEN" = "token", "github.event.release.tag_name" = tag)
  lookup <- function(value) {
    if (!startsWith(value, "${{")) return(value)
    key <- trimws(gsub("^\\$\\{\\{|\\}\\}$", "", value))
    if (is.null(context[[key]])) "" else context[[key]]
  }
  env <- c(
    "LC_ALL=C.UTF-8", "GITHUB_OUTPUT=output", "GITHUB_STEP_SUMMARY=summary",
    "GITHUB_REPOSITORY=owner/repo", paste0("GITHUB_EVENT_NAME=", event),
    paste0("PATH=", shQuote(paste0(file.path(work, "bin"), ":", Sys.getenv("PATH"))))
  )
  messages <- character()
  run_step <- function(job, name) {
    step <- find_step(job, name)
    step_env <- vapply(step$env, function(value) shQuote(lookup(value)), "")
    command <- if (identical(step$shell, "Rscript --vanilla {0}")) {
      list("Rscript", c("--vanilla", "-e", shQuote(step$run)))
    } else {
      list("bash", c("-e", "-c", shQuote(step$run)))
    }
    file.create("output")
    status <- system2(command[[1]], command[[2]], stdout = log, stderr = log,
                      env = c(env, paste0(names(step_env), "=", step_env, recycle0 = TRUE)))
    messages <<- c(messages, readLines(log))
    writeLines(readLines(log))
    for (line in readLines("output")) {
      key <- paste0("steps.", step$id, ".outputs.", sub("=.*", "", line))
      context[[key]] <<- sub("^[^=]*=", "", line)
    }
    status
  }
  tamper <- function(name) {
    if (tamper_after == name) cat(" ", file = Sys.glob("*.tar.gz"), append = TRUE)
  }

  failed <- ""
  for (name in c("Validate release metadata", "Build source tarball", "Verify checked tarball")) {
    if (run_step(build_job, name) != 0L) {
      failed <- name
      break
    }
    tamper(name)
  }
  for (name in names(build_job$outputs)) {
    context[[paste0("needs.build-check.outputs.", name)]] <- lookup(build_job$outputs[[name]])
  }
  if (failed == "" && attach) {
    tamper("download")
    for (step in Filter(function(step) !is.null(step$run), attach_job$steps)) {
      if (run_step(attach_job, step$name) != 0L) {
        failed <- step$name
        break
      }
    }
  }
  list(failed = failed, messages = messages,
       outputs = lapply(build_job$outputs, lookup),
       tarball = file.exists("releasefixture_2.1.0.tar.gz"),
       uploads = if (file.exists("uploads")) readLines("uploads") else character())
}

dispatch <- run_workflow(attach = FALSE)
stopifnot(
  dispatch$failed == "",
  identical(dispatch$outputs$tarball, "releasefixture_2.1.0.tar.gz"),
  dispatch$tarball
)

wrong_tag <- run_workflow("v2.0.0", event = "release")
stopifnot(
  wrong_tag$failed == "Validate release metadata",
  any(grepl("must match DESCRIPTION version v2.1.0", wrong_tag$messages, fixed = TRUE)),
  !wrong_tag$tarball,
  length(wrong_tag$uploads) == 0L
)

unchanged <- run_workflow("v2.1.0")
stopifnot(
  unchanged$failed == "",
  grepl("^[0-9a-f]{64}$", unchanged$outputs$sha256),
  identical(unchanged$uploads, c(
    "release upload --repo owner/repo -- v2.1.0 releasefixture_2.1.0.tar.gz",
    paste0(unchanged$outputs$sha256, "  releasefixture_2.1.0.tar.gz")
  ))
)

blocked <- list(
  "Verify checked tarball" = run_workflow("v2.1.0", tamper_after = "Build source tarball"),
  "Attach checked tarball for manual CRAN submission" = run_workflow("v2.1.0", tamper_after = "download"),
  "Require an environment reviewer" = run_workflow("v2.1.0", rules = "branch_policy")
)
for (name in names(blocked)) {
  stopifnot(blocked[[name]]$failed == name, length(blocked[[name]]$uploads) == 0L)
}

# A failed check or verification must skip every later step and the attach job
check <- find_step(build_job, "R CMD check --as-cran")
gated <- c(
  list(check, find_step(build_job, "Verify checked tarball"),
       find_step(build_job, "Upload checked tarball")),
  attach_job$steps
)
stopifnot(
  identical(attach_job$needs, "build-check"),
  identical(attach_job$`if`, "github.event_name == 'release'"),
  identical(attach_job$environment, "cran-submission"),
  identical(check$env$NOT_CRAN, "true"),
  vapply(gated, function(step) is.null(step$`if`), TRUE),
  vapply(c(build_job$steps, attach_job$steps),
         function(step) is.null(step[["continue-on-error"]]), TRUE)
)
cat("CRAN release workflow tests passed\n")
