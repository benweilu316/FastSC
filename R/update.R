# Only check in the interactive parent. All HTTP work uses a private curl
# pool, pumped by zero-wait callbacks while R is idle.
.fastsc_updates <- new.env(parent = emptyenv())

.fastsc_updates_enabled <- function() {
  interactive() && isTRUE(getOption("fastsc.check_updates", TRUE)) &&
    !tolower(Sys.getenv("FASTSC_CHECK_UPDATES")) %in% c("0", "false", "no", "off") &&
    !tolower(Sys.getenv("CI")) %in% c("1", "true", "yes") &&
    !nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))
}

.fastsc_release_version <- function(tag) {
  if (!is.character(tag) || length(tag) != 1L || is.na(tag) ||
      !grepl("^v?[0-9]{1,8}\\.[0-9]{1,8}\\.[0-9]{1,8}$", tag)) return(NULL)
  sub("^v", "", tag)
}

.fastsc_latest_release <- function(response) {
  if (!isTRUE(response$status_code == 200L) || !is.raw(response$content) ||
      length(response$content) > 262144L) return(NULL)
  x <- tryCatch(jsonlite::parse_json(rawToChar(response$content)),
                error = function(e) NULL)
  if (!is.list(x) || !identical(x$draft, FALSE) ||
      !identical(x$prerelease, FALSE)) return(NULL)
  .fastsc_release_version(x$tag_name)
}

.fastsc_cached_release <- function(path, now = Sys.time()) {
  if (!file.exists(path)) return(NULL)
  info <- file.info(path)
  age <- as.numeric(difftime(now, info$mtime, units = "secs"))
  if (!is.finite(age) || age < 0 || age >= 86400 || info$isdir ||
      info$size > 80L) return(NULL)
  lines <- readLines(path, n = 2L, warn = FALSE)
  if (length(lines) != 2L || is.null(.fastsc_release_version(lines[1L])) ||
      !lines[2L] %in% c("seen", "unseen")) return(NULL)
  list(version = lines[1L], seen = lines[2L] == "seen")
}

.fastsc_note_release <- function(current, latest, path, cached = FALSE) {
  latest <- .fastsc_release_version(latest)
  if (is.null(latest)) return(invisible(NULL))
  newer <- package_version(latest) > package_version(current)
  if (newer) {
    packageStartupMessage(sprintf(
      "[FastSC] \u53ef\u66f4\u65b0 v%s \u2192 v%s  https://github.com/benweilu316/FastSC/releases/latest",
      current, latest))
  }
  if (!cached || newer) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE, mode = "0700")
    tmp <- tempfile("release-", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    writeLines(c(latest, if (newer) "seen" else "unseen"), tmp)
    file.rename(tmp, path)
  }
  invisible(NULL)
}

.fastsc_fetch_release <- function(done, active) {
  pool <- curl::new_pool()
  handle <- curl::new_handle(useragent = "FastSC-release-check",
                             followlocation = FALSE, connecttimeout = 2L,
                             timeout = 5L, maxfilesize = 262144L)
  curl::curl_fetch_multi(
    "https://api.github.com/repos/benweilu316/FastSC/releases/latest",
    handle = handle, pool = pool,
    done = function(response) {
      if (active()) done(.fastsc_latest_release(response))
    },
    fail = function(reason) invisible(NULL))
  deadline <- Sys.time() + 7
  poll <- function() {
    tryCatch({
      if (!active() || Sys.time() >= deadline) {
        curl::multi_cancel(handle)
      } else if (curl::multi_run(timeout = 0, pool = pool)$pending > 0L) {
        later::later(poll, delay = 0.1, loop = later::global_loop())
      }
    }, error = function(e) NULL, warning = function(w) NULL)
    invisible(NULL)
  }
  poll()
}

.fastsc_start_update <- function(current, path, active, fetch = .fastsc_fetch_release) {
  if (!active()) return(invisible(NULL))
  cached <- .fastsc_cached_release(path)
  if (!is.null(cached)) {
    if (!cached$seen) .fastsc_note_release(current, cached$version, path, TRUE)
  } else {
    fetch(function(version) {
      if (active()) .fastsc_note_release(current, version, path)
    }, active)
  }
  invisible(NULL)
}

.fastsc_schedule_update <- function() {
  tryCatch({
    if (isTRUE(.fastsc_updates$scheduled) || !.fastsc_updates_enabled())
      return(invisible(NULL))
    .fastsc_updates$scheduled <- TRUE
    if (!requireNamespace("later", quietly = TRUE)) return(invisible(NULL))
    pid <- Sys.getpid()
    ns <- asNamespace("FastSC")
    current <- as.character(getNamespaceVersion(ns))
    active <- function() {
      identical(pid, Sys.getpid()) && .fastsc_updates_enabled() &&
        "FastSC" %in% loadedNamespaces() && identical(ns, asNamespace("FastSC"))
    }
    later::later(function() {
      tryCatch({
        if (active() && requireNamespace("curl", quietly = TRUE) &&
            requireNamespace("jsonlite", quietly = TRUE)) {
          path <- file.path(tools::R_user_dir("FastSC", "cache"), "release-v1.txt")
          .fastsc_start_update(current, path, active)
        }
      }, error = function(e) NULL, warning = function(w) NULL)
      invisible(NULL)
    }, delay = 0.25, loop = later::global_loop())
  }, error = function(e) NULL, warning = function(w) NULL)
  invisible(NULL)
}

.onAttach <- function(libname, pkgname) {
  .fastsc_schedule_update()
}
