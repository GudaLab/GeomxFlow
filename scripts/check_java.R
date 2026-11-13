# check_java.R -----------------------------------------------------------
# Diagnostic for the "JAVA_HOME cannot be determined from the Registry" error
# raised when RBioFormats / SpatialOmicsOverlay load rJava.
#
# Run from the app root:
#   source("scripts/check_java.R")
# ------------------------------------------------------------------------

app_root <- normalizePath(
  getOption("gdsp.davis.app_root", unset = getwd()),
  winslash = "/", mustWork = FALSE
)

# Pull in configure_java_home() and friends without booting the whole app.
if (!exists("configure_java_home", inherits = TRUE)) {
  global_path <- file.path(app_root, "global.R")
  if (!file.exists(global_path)) {
    global_path <- "global.R"
  }
  if (file.exists(global_path)) {
    lines <- readLines(global_path, warn = FALSE)
    start <- grep("^java_home_is_valid <- function", lines)
    end <- grep("^configure_java_home <- function", lines)
    if (length(start) == 1L && length(end) == 1L) {
      block <- lines[start:length(lines)]
      stop_at <- grep("^configure_java_home\\(\\)$", block)
      if (length(stop_at) >= 1L) {
        block <- block[seq_len(stop_at[1] - 1L)]
      }
      eval(parse(text = paste(block, collapse = "\n")), envir = globalenv())
    }
  }
}

hr <- function(title) {
  cat("\n", strrep("-", 68), "\n", title, "\n", strrep("-", 68), "\n", sep = "")
}

hr("R session")
cat("R version    : ", R.version.string, "\n", sep = "")
cat("Architecture : ", R.version$arch, "  (needs a matching JDK)\n", sep = "")
cat("Platform     : ", R.version$platform, "\n", sep = "")
cat("Library paths:\n")
cat(paste0("  - ", .libPaths(), collapse = "\n"), "\n", sep = "")

hr("Environment")
java_home_env <- Sys.getenv("JAVA_HOME", unset = "")
cat("JAVA_HOME             : ", if (nzchar(java_home_env)) java_home_env else "<not set>", "\n", sep = "")
cat("GDSP_DAVIS_JAVA_HOME  : ",
    { v <- Sys.getenv("GDSP_DAVIS_JAVA_HOME", unset = ""); if (nzchar(v)) v else "<not set>" },
    "\n", sep = "")

if (exists("java_home_is_valid")) {
  cat("JAVA_HOME usable      : ",
      if (nzchar(java_home_env)) java_home_is_valid(java_home_env) else FALSE,
      "\n", sep = "")
}

hr("java.exe on PATH")
java_exe <- Sys.which("java")
if (nzchar(java_exe)) {
  cat("Found: ", java_exe, "\n", sep = "")
  ver <- tryCatch(
    system2(java_exe, "-version", stdout = TRUE, stderr = TRUE),
    error = function(e) paste("could not run java -version:", conditionMessage(e))
  )
  cat(paste0("  ", ver, collapse = "\n"), "\n", sep = "")
} else {
  cat("java.exe is not on PATH.\n")
}

hr("Java installations detected")
detected <- character()
if (exists("java_home_from_registry")) {
  reg <- java_home_from_registry()
  cat("From Windows registry (", length(reg), "):\n", sep = "")
  if (length(reg) > 0) cat(paste0("  - ", reg, collapse = "\n"), "\n", sep = "") else cat("  (none)\n")
  detected <- c(detected, reg)
}
if (exists("java_home_from_filesystem")) {
  fs <- java_home_from_filesystem()
  cat("From common install paths (", length(fs), "):\n", sep = "")
  if (length(fs) > 0) cat(paste0("  - ", fs, collapse = "\n"), "\n", sep = "") else cat("  (none)\n")
  detected <- c(detected, fs)
}

detected <- unique(detected[nzchar(detected)])
if (length(detected) > 0 && exists("java_home_is_valid")) {
  cat("\nUsable (contains jvm.dll / libjvm):\n")
  usable <- detected[vapply(detected, java_home_is_valid, logical(1))]
  if (length(usable) > 0) {
    cat(paste0("  - ", usable, collapse = "\n"), "\n", sep = "")
  } else {
    cat("  (none -- these look like JREs without a server JVM, or are incomplete)\n")
  }
}

hr("Package load test")
test_pkg <- function(pkg) {
  installed <- nzchar(system.file(package = pkg))
  if (!installed) {
    cat(sprintf("%-22s NOT INSTALLED\n", pkg))
    return(invisible(FALSE))
  }
  ok <- tryCatch({
    suppressPackageStartupMessages(loadNamespace(pkg))
    TRUE
  }, error = function(e) {
    cat(sprintf("%-22s INSTALLED, FAILED TO LOAD\n", pkg))
    cat("    ", conditionMessage(e), "\n", sep = "")
    FALSE
  })
  if (isTRUE(ok)) cat(sprintf("%-22s OK\n", pkg))
  invisible(ok)
}

invisible(lapply(c("rJava", "RBioFormats", "SpatialOmicsOverlay", "XML"), test_pkg))

hr("Next steps")
cat(
  "If rJava failed above:\n",
  "  1. Install a JDK matching R's architecture shown at the top of this report.\n",
  "     Temurin JDK 17 or 21 (x64) from https://adoptium.net is a safe choice.\n",
  "  2. Restart R completely (RStudio: Session > Restart R). Environment\n",
  "     variables set by an installer are not picked up by a running session.\n",
  "  3. If the JDK lives somewhere unusual, set this before launching the app:\n",
  "       Sys.setenv(GDSP_DAVIS_JAVA_HOME = \"C:/Path/To/jdk-21\")\n",
  "  4. If rJava was installed BEFORE Java, reinstall it:\n",
  "       install.packages(\"rJava\", type = \"binary\")\n",
  sep = ""
)
cat("\n")
