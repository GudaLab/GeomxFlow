options(stringsAsFactors = FALSE)
upload_limit_gb <- suppressWarnings(as.numeric(Sys.getenv("GDSP_DAVIS_MAX_UPLOAD_GB", unset = "10")))
if (!is.finite(upload_limit_gb) || upload_limit_gb <= 0) {
  upload_limit_gb <- 10
}
options(shiny.maxRequestSize = upload_limit_gb * 1024^3)

if (is.null(getOption("repos")) || identical(unname(getOption("repos")[["CRAN"]]), "@CRAN@")) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}

detect_app_root <- function() {
  frame_dirs <- vapply(sys.frames(), function(env) {
    ofile <- get0("ofile", envir = env, inherits = FALSE)
    if (!is.character(ofile) || length(ofile) != 1L || !nzchar(ofile)) {
      return("")
    }

    normalizePath(dirname(ofile), winslash = "/", mustWork = FALSE)
  }, character(1))

  frame_dirs <- frame_dirs[nzchar(frame_dirs)]
  if (length(frame_dirs) > 0) {
    return(normalizePath(frame_dirs[[length(frame_dirs)]], winslash = "/", mustWork = TRUE))
  }

  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

APP_ROOT <- detect_app_root()
options(gdsp.davis.app_root = APP_ROOT)

configure_app_cache <- function() {
  configured <- trimws(Sys.getenv("GDSP_DAVIS_CACHE_DIR", unset = ""))
  candidates <- unique(c(
    configured,
    file.path(APP_ROOT, ".gdsp_davis_state", "r-cache"),
    file.path(tempdir(), "GeomxFlow-r-cache")
  ))
  candidates <- candidates[nzchar(candidates)]

  for (path in candidates) {
    writable <- tryCatch({
      dir.create(path, recursive = TRUE, showWarnings = FALSE)
      if (!dir.exists(path)) {
        FALSE
      } else {
        probe <- tempfile(pattern = ".write_test_", tmpdir = path)
        created <- isTRUE(file.create(probe))
        if (file.exists(probe)) {
          unlink(probe, force = TRUE)
        }
        created
      }
    }, warning = function(w) FALSE, error = function(e) FALSE)

    if (isTRUE(writable)) {
      cache_dir <- normalizePath(path, winslash = "/", mustWork = TRUE)
      Sys.setenv(R_USER_CACHE_DIR = cache_dir)
      options(gdsp.davis.cache_dir = cache_dir)
      return(invisible(cache_dir))
    }
  }

  stop(
    "GeomxFlow could not create a writable R package cache. Set GDSP_DAVIS_CACHE_DIR to a writable directory.",
    call. = FALSE
  )
}

# RBioFormats downloads its Bio-Formats Java library while its namespace is
# loaded. Configure a writable, persistent cache before any package checks so
# an installed package is not incorrectly reported as missing.
configure_app_cache()

# ---------------------------------------------------------------------------
# Java / rJava bootstrap
#
# RBioFormats -> SpatialOmicsOverlay depend on rJava, whose .onLoad resolves a
# JVM from JAVA_HOME and falls back to the Windows registry. When neither is
# available the namespace fails with:
#   "JAVA_HOME cannot be determined from the Registry"
#
# rJava also requires a JVM whose architecture matches R (a 64-bit R needs a
# 64-bit JDK). This helper resolves JAVA_HOME *before* any package is loaded so
# the overlay stage does not fail at runtime.
# ---------------------------------------------------------------------------

java_home_is_valid <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !dir.exists(path)) {
    return(FALSE)
  }

  # A usable JAVA_HOME contains the JVM shared library.
  jvm_candidates <- c(
    file.path(path, "bin", "server", "jvm.dll"),
    file.path(path, "bin", "client", "jvm.dll"),
    file.path(path, "jre", "bin", "server", "jvm.dll"),
    file.path(path, "lib", "server", "libjvm.so"),
    file.path(path, "lib", "server", "libjvm.dylib"),
    file.path(path, "jre", "lib", "server", "libjvm.so")
  )

  any(file.exists(jvm_candidates))
}

java_home_from_registry <- function() {
  if (.Platform$OS.type != "windows") {
    return(character())
  }

  keys <- c(
    "SOFTWARE\\JavaSoft\\JDK",
    "SOFTWARE\\JavaSoft\\Java Development Kit",
    "SOFTWARE\\JavaSoft\\JRE",
    "SOFTWARE\\JavaSoft\\Java Runtime Environment"
  )

  found <- character()
  for (key in keys) {
    for (hive in c("HLM", "HCU")) {
      entry <- tryCatch(
        utils::readRegistry(key, hive = hive, maxdepth = 2),
        error = function(e) NULL
      )
      if (is.null(entry)) {
        next
      }

      homes <- unlist(
        lapply(entry, function(node) {
          if (is.list(node)) node[["JavaHome"]] else NULL
        }),
        use.names = FALSE
      )
      found <- c(found, as.character(homes))
    }
  }

  unique(found[nzchar(found)])
}

java_home_from_filesystem <- function() {
  roots <- character()

  if (.Platform$OS.type == "windows") {
    program_dirs <- unique(c(
      Sys.getenv("ProgramFiles", unset = "C:/Program Files"),
      Sys.getenv("ProgramW6432", unset = ""),
      "C:/Program Files"
    ))
    program_dirs <- program_dirs[nzchar(program_dirs)]

    vendor_dirs <- c(
      "Eclipse Adoptium", "Java", "Microsoft", "Amazon Corretto",
      "AdoptOpenJDK", "Zulu", "BellSoft", "RedHat", "JetBrains"
    )

    for (base in program_dirs) {
      for (vendor in vendor_dirs) {
        vendor_path <- file.path(base, vendor)
        if (dir.exists(vendor_path)) {
          roots <- c(roots, list.dirs(vendor_path, recursive = FALSE))
        }
      }
    }
  } else {
    for (base in c("/usr/lib/jvm", "/usr/java", "/Library/Java/JavaVirtualMachines")) {
      if (dir.exists(base)) {
        roots <- c(roots, list.dirs(base, recursive = FALSE))
      }
    }
    roots <- c(roots, file.path(roots, "Contents", "Home"))
  }

  roots <- unique(roots[nzchar(roots)])
  if (length(roots) == 0) {
    return(character())
  }

  # Prefer the newest-looking JDK so a stale JRE does not win.
  roots[order(basename(roots), decreasing = TRUE)]
}

configure_java_home <- function(verbose = TRUE) {
  configured <- trimws(Sys.getenv("GDSP_DAVIS_JAVA_HOME", unset = ""))
  current <- trimws(Sys.getenv("JAVA_HOME", unset = ""))

  if (nzchar(current) && java_home_is_valid(current)) {
    options(gdsp.davis.java_home = current)
    return(invisible(current))
  }

  candidates <- unique(c(
    configured,
    java_home_from_registry(),
    java_home_from_filesystem()
  ))
  candidates <- candidates[nzchar(candidates)]

  for (candidate in candidates) {
    if (!java_home_is_valid(candidate)) {
      next
    }

    java_home <- normalizePath(candidate, winslash = "/", mustWork = FALSE)
    Sys.setenv(JAVA_HOME = java_home)

    # rJava needs jvm.dll on the search path on Windows.
    if (.Platform$OS.type == "windows") {
      jvm_dirs <- c(
        file.path(java_home, "bin"),
        file.path(java_home, "bin", "server")
      )
      jvm_dirs <- jvm_dirs[dir.exists(jvm_dirs)]
      if (length(jvm_dirs) > 0) {
        path_sep <- .Platform$path.sep
        old_path <- Sys.getenv("PATH")
        new_dirs <- setdiff(
          normalizePath(jvm_dirs, winslash = "\\", mustWork = FALSE),
          strsplit(old_path, path_sep, fixed = TRUE)[[1]]
        )
        if (length(new_dirs) > 0) {
          Sys.setenv(PATH = paste(c(new_dirs, old_path), collapse = path_sep))
        }
      }
    }

    options(gdsp.davis.java_home = java_home)
    if (isTRUE(verbose)) {
      message("GeomxFlow: using JAVA_HOME = ", java_home)
    }
    return(invisible(java_home))
  }

  options(gdsp.davis.java_home = NA_character_)
  if (isTRUE(verbose)) {
    warning(
      "GeomxFlow could not locate a Java installation. The Spatial Overlay step ",
      "(RBioFormats / SpatialOmicsOverlay) will fail until a JDK matching this R ",
      "build's architecture (", R.version$arch, ") is installed. Install Temurin ",
      "JDK 17 or 21, or set GDSP_DAVIS_JAVA_HOME to an existing JDK directory. ",
      "Run scripts/check_java.R for a full diagnostic.",
      call. = FALSE
    )
  }

  invisible(NA_character_)
}

configure_java_home()

APP_STAGE_PACKAGES <- list(
  startup = c("shiny", "bslib", "DT", "shinythemes", "shinyWidgets", "networkD3", "curl", "png"),
  # sidebar dashboard layout; checked at startup but not attached, so that
  # shinydashboard::box() never masks graphics::box() in the plotting code
  dashboard = c("shinydashboard"),
  setup = c("readxl", "dplyr", "ggplot2", "ggforce", "ggalluvial", "DT", "networkD3", "curl"),
  geomx = c(
    "NanoStringNCTools", "GeomxTools", "Biobase", "dplyr", "ggplot2",
    "reshape2", "cowplot", "umap", "Rtsne", "pheatmap", "ggrepel", "tidyr", "scales", "limma"
  ),
  batch_ruv4 = c("standR"),
  clustering = character(),
  overlay = c("RBioFormats", "SpatialOmicsOverlay", "XML"),
  pathway = c("readr", "stringr", "clusterProfiler", "enrichplot", "msigdbr", "igraph", "tidygraph", "ggraph", "GOSemSim", "GO.db", "DOSE", "fgsea")
)

APP_BIOC_PACKAGES <- c(
  "NanoStringNCTools",
  "GeomxTools",
  "Biobase",
  "limma",
  "standR",
  "RBioFormats",
  "SpatialOmicsOverlay",
  "clusterProfiler",
  "enrichplot",
  "GOSemSim",
  "GO.db",
  "DOSE",
  "fgsea",
  "org.Hs.eg.db",
  "org.Mm.eg.db"
)

APP_ALL_PACKAGES <- unique(c(
  APP_STAGE_PACKAGES$startup,
  unlist(APP_STAGE_PACKAGES[setdiff(names(APP_STAGE_PACKAGES), "startup")], use.names = FALSE),
  "org.Hs.eg.db",
  "org.Mm.eg.db"
))

APP_CRAN_PACKAGES <- setdiff(APP_ALL_PACKAGES, APP_BIOC_PACKAGES)

install_cran_packages <- function(pkgs) {
  if (length(pkgs) == 0) {
    return(invisible(NULL))
  }

  message("Installing missing CRAN packages: ", paste(pkgs, collapse = ", "))
  install.packages(pkgs, dependencies = TRUE)
}

install_bioc_packages <- function(pkgs) {
  if (length(pkgs) == 0) {
    return(invisible(NULL))
  }

  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", dependencies = TRUE)
  }

  message("Installing missing Bioconductor packages: ", paste(pkgs, collapse = ", "))
  BiocManager::install(pkgs, ask = FALSE, update = FALSE)
}

ensure_app_packages <- function(stage = "startup", attach = TRUE) {
  stages <- unique(as.character(stage))
  unknown <- setdiff(stages, names(APP_STAGE_PACKAGES))
  if (length(unknown) > 0) {
    stop("Unknown application package stage(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }

  packages <- unique(unlist(APP_STAGE_PACKAGES[stages], use.names = FALSE))
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing R packages required for the ", paste(stages, collapse = "/"),
      " stage: ", paste(missing, collapse = ", "),
      ". Restart GeomxFlow to install them automatically (the dependency check in global.R), or install them with ",
      "install_app_packages().",
      call. = FALSE
    )
  }

  if (!isTRUE(attach)) {
    return(invisible(packages))
  }

  invisible(lapply(packages, function(pkg) {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
    )
  }))
}

# Installs every package of the given stages (used by administrators who want
# to provision a new environment in one call; the start-up check below installs
# only what is missing).
install_app_packages <- function(stages = names(APP_STAGE_PACKAGES)) {
  packages <- unique(unlist(APP_STAGE_PACKAGES[intersect(stages, names(APP_STAGE_PACKAGES))], use.names = FALSE))
  install_cran_packages(intersect(packages, APP_CRAN_PACKAGES))
  install_bioc_packages(intersect(packages, APP_BIOC_PACKAGES))
  invisible(packages)
}

## Check packages and install ##
# Every package GeomxFlow needs is checked before the app starts and missing
# ones are installed automatically (scripts/davis_packages.R, the same check in
# all six SpatioProfiler apps): CRAN with install.packages(), Bioconductor with
# BiocManager::install(ask = FALSE, update = FALSE) and GitHub with
# remotes::install_github(upgrade = "never"). Only missing packages are
# installed, so a set-up computer starts at once, in RStudio or with
# Rscript -e "shiny::runApp()" on Linux.
#   core      the app stops with a clear message if one cannot be installed
#   optional  one page or method each (overlay, batch correction, enrichment,
#             deconvolution, pathway / TF activity); a failed install only
#             disables that step
# GDSPDAVIS_SKIP_DEPCHECK=1 (or DAVIS_SKIP_DEPCHECK=1) skips the check, e.g. on
# a server with a read-only library.
sys.source(file.path(APP_ROOT, "scripts", "davis_packages.R"), envir = environment())
GDSP_PACKAGES_CORE <- c(
  shiny = "CRAN", bslib = "CRAN", DT = "CRAN", shinythemes = "CRAN", shinyWidgets = "CRAN",
  shinydashboard = "CRAN", shinycssloaders = "CRAN", networkD3 = "CRAN", curl = "CRAN", png = "CRAN",
  readxl = "CRAN", dplyr = "CRAN", tidyr = "CRAN", purrr = "CRAN", rlang = "CRAN", readr = "CRAN",
  stringr = "CRAN", ggplot2 = "CRAN", ggforce = "CRAN", ggalluvial = "CRAN", ggrepel = "CRAN",
  reshape2 = "CRAN", cowplot = "CRAN", umap = "CRAN", Rtsne = "CRAN",
  pheatmap = "CRAN", scales = "CRAN", later = "CRAN",
  NanoStringNCTools = "Bioc", GeomxTools = "Bioc", Biobase = "Bioc", limma = "Bioc")
GDSP_PACKAGES_OPTIONAL <- c(
  XML = "CRAN", msigdbr = "CRAN", patchwork = "CRAN", S4Vectors = "Bioc", SummarizedExperiment = "Bioc", igraph = "CRAN", tidygraph = "CRAN", ggraph = "CRAN",
  standR = "Bioc", RBioFormats = "Bioc", SpatialOmicsOverlay = "Bioc", SpatialExperiment = "Bioc",
  clusterProfiler = "Bioc", enrichplot = "Bioc", GOSemSim = "Bioc", GO.db = "Bioc", DOSE = "Bioc",
  fgsea = "Bioc", AnnotationDbi = "Bioc", org.Hs.eg.db = "Bioc", org.Mm.eg.db = "Bioc",
  SpatialDecon = "Bioc", decoupleR = "Bioc", progeny = "Bioc", dorothea = "Bioc")
davis_check_packages("GeomxFlow", GDSP_PACKAGES_CORE, GDSP_PACKAGES_OPTIONAL)

ensure_app_packages("startup")
ensure_app_packages("dashboard", attach = FALSE)

script_dir <- file.path(APP_ROOT, "scripts")
if (!dir.exists(script_dir)) {
  stop("Could not find the app scripts directory at ", script_dir, call. = FALSE)
}

# Only source application helpers. Standalone maintenance/build scripts may
# legitimately inspect command-line arguments and must not execute at startup.
script_files <- list.files(script_dir, pattern = "^helpers_.*\\.R$", full.names = TRUE)
app_env <- environment()
invisible(lapply(sort(script_files), function(path) {
  sys.source(path, envir = app_env)
}))

# Theme, colours, enrichment plots, ZIP layout and session boxes shared by the
# six SpatioProfiler apps; pathway / TF activity networks (scripts/davis_methods.R).
sys.source(file.path(script_dir, "davis_common.R"), envir = app_env)
sys.source(file.path(script_dir, "davis_methods.R"), envir = app_env)
# Manual page with the values and times of the reference run (scripts/gdsp_manual.R)
sys.source(file.path(script_dir, "gdsp_manual_run.R"), envir = app_env)
sys.source(file.path(script_dir, "gdsp_manual.R"), envir = app_env)
if (requireNamespace("ggplot2", quietly = TRUE)) ggplot2::theme_set(davis_theme())

# Echo the R commands of the analysis pipelines in the live run log and drive
# the live progress bar from them (scripts/helpers_run_console.R).
gdsp_console_instrument_pipelines(app_env)

default_dt_options <- list(
  pageLength = 10,
  scrollX = TRUE,
  autoWidth = TRUE,
  lengthMenu = c(10, 25, 50, 100)
)
