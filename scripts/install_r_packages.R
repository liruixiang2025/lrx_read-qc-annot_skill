#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript install_r_packages.R <packages.txt> [r_libs_user] [cran_mirror]")
}

pkg_file <- args[[1]]
r_libs_user <- ifelse(length(args) >= 2, args[[2]], "")
cran_mirror <- ifelse(length(args) >= 3, args[[3]], "https://cloud.r-project.org")

if (r_libs_user != "") {
  dir.create(r_libs_user, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(r_libs_user, .libPaths()))
}

lines <- readLines(pkg_file, warn = FALSE, encoding = "UTF-8")
pkgs <- trimws(lines)
pkgs <- pkgs[pkgs != ""]
pkgs <- pkgs[!startsWith(pkgs, "#")]

if (length(pkgs) == 0) {
  message("[INFO] No extra R packages requested.")
  quit(save = "no", status = 0)
}

failed <- c()
for (pkg in pkgs) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    message("[OK] Already installed: ", pkg)
    next
  }
  message("[INFO] Installing: ", pkg)
  ok <- TRUE
  tryCatch(
    install.packages(pkg, repos = cran_mirror, dependencies = TRUE),
    error = function(e) {
      message("[WARN] Failed to install ", pkg, ": ", conditionMessage(e))
      ok <<- FALSE
    }
  )
  if (!ok || !requireNamespace(pkg, quietly = TRUE)) {
    failed <- c(failed, pkg)
  }
}

if (length(failed) > 0) {
  message("[WARN] Some packages failed: ", paste(failed, collapse = ", "))
  quit(save = "no", status = 1)
}

message("[OK] Requested R packages installed.")
