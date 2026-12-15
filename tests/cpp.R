# Run the C++ suite under `R CMD check` (#12).
#
# This package ships headers and nothing else -- no R code, no compiled code --
# so without this file `R CMD check` validates essentially nothing. The point is
# not to duplicate the GitHub Actions workflow: it is that a `LinkingTo: phylloptim`
# consumer's own `R CMD check`, on their machine and their toolchain, tells them
# when a header stops compiling. That is the failure mode that matters for a
# header-only package, and it is invisible to every other check R runs here.
#
# Two deliberate choices:
#
#   * Compile with R's *configured* compiler (`R CMD config CXX20`) rather than
#     whatever `c++` is on PATH, because that is the compiler a consumer builds
#     with.
#   * Compile against the *installed* headers rather than ../../inst/include.
#     Under `R CMD check` those are different directories, and the installed one
#     is what a consumer gets -- so this also catches an install that failed to
#     ship a header the others include.
#
# WHY NOT JUST CALL `make -C tests/cpp`, which is what a developer runs? Because
# `tests/cpp/Makefile` uses GNU extensions (`?=`, `$(shell)`, `$(wildcard)`,
# `ifeq`), and `R CMD check` scans every Makefile in the tarball and warns about
# them. The sanctioned way to silence that is `SystemRequirements: GNU make` --
# but that would be a false statement about this package. Installing it requires
# no make whatsoever; only its own test harness does, and a `LinkingTo: phylloptim`
# consumer would inherit a declared dependency they do not have. So the Makefile
# stays for developers and is left out of the tarball (see .Rbuildignore), and
# the sources are compiled directly here.

cpp_dir <- if (dir.exists("cpp")) "cpp" else file.path("tests", "cpp")

if (!dir.exists(cpp_dir)) {
  stop("cannot find the C++ suite; looked for 'cpp' and 'tests/cpp' from ",
       getwd())
}

# --- Is there a toolchain to test with? -------------------------------------
#
# A binary-only R installation with no Rtools / no command-line tools has no
# compiler, and there is nothing this file can meaningfully do there. Skip
# loudly rather than fail: a missing toolchain is not a broken header.

bail <- function(...) {
  # On CI the toolchain is there by construction, so a skip is a fault to report,
  # not a machine to excuse.
  if (nzchar(Sys.getenv("CI"))) stop(..., " The C++ suite was not run.")
  message("SKIP: ", ..., "\n  The C++ suite was not run.")
  quit(save = "no", status = 0)
}

rcmd <- function(what) {
  paste(system2(file.path(R.home("bin"), "R"), c("CMD", "config", what),
                stdout = TRUE, stderr = FALSE), collapse = " ")
}

cxx <- rcmd("CXX20")
cxxstd <- rcmd("CXX20STD")
if (!nzchar(trimws(cxx))) {
  bail("R has no C++20 compiler configured (`R CMD config CXX20` is empty).")
}

# --- Where the headers live --------------------------------------------------
#
# BH and odelia are LinkingTo, so they are installed whenever this is checked.
# They are in Suggests as well because --as-cran runs the tests with a library of
# Depends, Imports and Suggests alone, which leaves LinkingTo out and skipped this.

deps <- vapply(c("phylloptim", "BH", "odelia"),
               function(p) system.file("include", package = p),
               character(1))
missing <- names(deps)[!nzchar(deps)]
if (length(missing)) {
  bail("headers not found for: ", paste(missing, collapse = ", "), ".")
}

# --- Bit-exact where that is achievable, tolerant everywhere else -----------
#
# The golden file was generated on macOS/arm64 and is bit-exact only there;
# libm's exp/pow are not bit-reproducible across platforms and never were. This
# mirrors the same decision in .github/workflows/cpp-tests.yml -- see the long
# comment above main() in tests/cpp/test_golden.cpp for why it is per-field and
# why it is not a loosening.

sysinfo <- Sys.info()
on_generating_platform <-
  identical(unname(sysinfo[["sysname"]]), "Darwin") &&
  identical(unname(sysinfo[["machine"]]), "arm64")
golden_args <- if (on_generating_platform) character() else "--cross-platform"

# --- Build and run -----------------------------------------------------------
#
# Flags mirror tests/cpp/Makefile. They are deliberately not shared with it --
# the point of compiling here is to use R's toolchain rather than the Makefile's
# -- so keep the two in step if you change either.

message("Building the C++ suite with:")
message("  CXX     ", cxx, " ", cxxstd)
message("  leaf    ", deps[["phylloptim"]])
message("  BH      ", deps[["BH"]])
message("  odelia  ", deps[["odelia"]])
message("  golden  ", if (length(golden_args)) golden_args else "bit-exact")

owd <- setwd(cpp_dir)   # both golden readers take their file relatively
on.exit(setwd(owd), add = TRUE)

includes <- c("-I", shQuote(deps[["phylloptim"]]),
              "-isystem", shQuote(deps[["odelia"]]),
              "-isystem", shQuote(deps[["BH"]]))

# ⚠️ Every program under tests/cpp/ belongs in this list, and in tests/cpp/Makefile,
# CMakeLists.txt and cpp-tests.yml. #64 is what a program in none of them turns into.
#
# test_transpose is the one exclusion and it cannot be lifted here. It records, so it
# needs the tape out of odelia's src/Tape.cpp -- 129 undefined references without it,
# xad::Tape<double,1>::active_tape_ among them -- and an INSTALLED odelia ships
# headers only. The one other route, linking the installed odelia.so, drags libR.so
# in behind it and so needs an R configured --enable-R-shlib, which a consumer's need
# not be. CMakeLists.txt states the same exclusion as `if(EXISTS .../src/Tape.cpp)`,
# and `make all` and cpp-tests.yml both run it from a checkout, where the tape is.
# --- How many processes ------------------------------------------------------
#
# The sources compile side by side, and test_leaf runs as one shard per process
# beside the other programs (see in_this_shard() in cpp/leaf_harness.hpp).
# --as-cran sets _R_CHECK_LIMIT_CORES_, which asks a check to use two cores at
# most; CI's workflow lifts it to use every core. Windows runs one at a time.
limit <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
cores <- if (.Platform$OS.type == "windows") {
  1L
} else if (limit %in% c("", "false")) {
  max(1L, parallel::detectCores(), na.rm = TRUE)
} else {
  2L
}
message("  cores   ", cores)

# Each command is a character vector, joined into one shell command as system2
# joins it; returns each one's output and exit status. Several run at once through
# `xargs -P`, each from a script that writes its log and status to a file: R's
# system2() inside a forked mclapply child failed intermittently on macOS with
# "error in running command".
run_one <- function(cmd) {
  out <- suppressWarnings(system2(cmd[[1]], cmd[-1], stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  list(out = out, status = if (is.null(status)) 0L else status)
}
run_all <- function(cmds) {
  if (cores == 1L) return(lapply(cmds, run_one))
  dir <- tempfile("cpp-runs-")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  n <- seq_along(cmds)
  logs <- file.path(dir, paste0(n, ".log"))
  status <- file.path(dir, paste0(n, ".status"))
  for (i in n) {
    writeLines(c(paste("cd", shQuote(getwd())),
                 paste(paste(cmds[[i]], collapse = " "), ">", shQuote(logs[i]), "2>&1"),
                 paste("echo $? >", shQuote(status[i]))),
               file.path(dir, paste0(i, ".sh")))
  }
  system2("sh", c("-c", shQuote(paste("cd", shQuote(dir), "&& printf '%s\\n'",
                                      paste0(n, ".sh", collapse = " "),
                                      "| xargs -n 1 -P", cores, "sh"))))
  setNames(lapply(n, function(i) list(
    out = if (file.exists(logs[i])) readLines(logs[i], warn = FALSE) else character(),
    status = if (file.exists(status[i])) as.integer(readLines(status[i], warn = FALSE)[1])
             else -1L)), names(cmds))
}

flags <- c(cxxstd, "-O2", "-ffp-contract=on", "-Wall", "-Wextra",
           "-Wno-unused-parameter", includes)
leaf_src <- c("test_leaf.cpp", sort(Sys.glob("test_leaf_*.cpp")))
leaf_obj <- sub("[.]cpp$", ".o", leaf_src)
whole <- c("test_supplied_rows", "test_golden", "test_primitives")

compiles <- c(
  setNames(Map(function(src, obj) c(cxx, flags, "-c", shQuote(src), "-o", shQuote(obj)),
               leaf_src, leaf_obj), leaf_src),
  setNames(lapply(whole, function(p) c(cxx, flags, shQuote(paste0(p, ".cpp")),
                                       "-o", shQuote(p))), paste0(whole, ".cpp")))
built <- run_all(compiles)
built[["test_leaf"]] <- if (all(vapply(built[leaf_src], `[[`, 0L, "status") == 0L)) {
  run_all(list(c(cxx, cxxstd, shQuote(leaf_obj), "-o", "test_leaf")))[[1]]
} else {
  list(out = character(), status = 1L)
}
for (name in names(built)) {
  message("\n== ", name)
  if (length(built[[name]]$out)) message(paste(built[[name]]$out, collapse = "\n"))
  if (built[[name]]$status != 0) {
    stop(name, " did not compile (exit ", built[[name]]$status, "). A header in the\n",
         "  installed package is broken for anything that LinkingTo's it.")
  }
}

runs <- c(
  setNames(lapply(seq_len(cores) - 1L, function(i)
    c("./test_leaf", "--shard", paste0(i, "/", cores))),
    paste0("test_leaf shard ", seq_len(cores) - 1L, "/", cores)),
  list(test_supplied_rows = "./test_supplied_rows",
       test_golden = c("./test_golden", golden_args),
       test_primitives = c("./test_primitives", golden_args)))
ran <- run_all(runs)
failed <- character()
for (name in names(ran)) {
  message("\n== ", name)
  message(paste(ran[[name]]$out, collapse = "\n"))
  if (ran[[name]]$status != 0) failed <- c(failed, name)
}
if (length(failed)) {
  stop(paste(failed, collapse = ", "), " failed.\n",
       "  If test_primitives failed, read its per-TIER table first: the lowest\n",
       "  tier that moved is the cause and the ones above it are consequences.\n",
       "  If the golden comparison failed, read the worst-relative-difference\n",
       "  line it printed first: ~1e-15 is cross-platform libm and not a\n",
       "  regression, ~1e-4 is a real change in behaviour.")
}
