#' Inspect Guarded `/dev/shm` RAM-Disk & Local SSD Storage Status
#'
#' Checks available physical RAM (`MemAvailable`), `/dev/shm` tmpfs free space,
#' and user-writable non-rotational local SSDs (`ROTA=0`) on Linux servers
#' before staging large alignment reference indices.
#'
#' @return A list with `os`, `mem_avail_gb`, `mem_total_gb`, `shm_avail_gb`,
#'   `recommended_tmp`, and `raw_output`. On non-Linux systems, returns a
#'   lightweight status list with `supported = FALSE`.
#' @export
fastsc_shm_status <- function() {
  if (!identical(Sys.info()[["sysname"]], "Linux")) {
    return(list(
      supported       = FALSE,
      os              = Sys.info()[["sysname"]],
      mem_avail_gb    = NA_real_,
      shm_avail_gb    = NA_real_,
      recommended_tmp = tempdir()
    ))
  }
  script <- system.file("scripts", "fastsc_shm_stage.sh", package = "FastSC")
  out <- if (nzchar(script) && file.exists(script)) {
    suppressWarnings(system2("bash", args = shQuote(c(script, "status")), stdout = TRUE, stderr = TRUE))
  } else {
    character(0)
  }
  mem_avail <- NA_real_
  mem_total <- NA_real_
  if (file.exists("/proc/meminfo")) {
    mi <- readLines("/proc/meminfo", warn = FALSE)
    ma <- grep("^MemAvailable:", mi, value = TRUE)
    mt <- grep("^MemTotal:", mi, value = TRUE)
    if (length(ma) > 0L) mem_avail <- as.numeric(gsub("[^0-9]", "", ma[1L])) / 1048576
    if (length(mt) > 0L) mem_total <- as.numeric(gsub("[^0-9]", "", mt[1L])) / 1048576
  }
  shm_avail <- NA_real_
  if (dir.exists("/dev/shm")) {
    df_out <- suppressWarnings(system2("df", args = shQuote(c("-BG", "--output=avail", "/dev/shm")), stdout = TRUE, stderr = FALSE))
    if (length(df_out) >= 2L) shm_avail <- as.numeric(gsub("[^0-9]", "", df_out[2L]))
  }
  rec_tmp <- if (nzchar(script) && file.exists(script)) {
    suppressWarnings(system2("bash", args = shQuote(c(script, "detect-fast-tmp", "20", "64", tempdir())), stdout = TRUE, stderr = FALSE))
  } else {
    tempdir()
  }
  list(
    supported       = TRUE,
    os              = "Linux",
    mem_avail_gb    = round(mem_avail, 1),
    mem_total_gb    = round(mem_total, 1),
    shm_avail_gb    = shm_avail,
    recommended_tmp = if (length(rec_tmp) >= 1L) rec_tmp[1L] else tempdir(),
    raw_output      = out
  )
}

#' Stage or Release Large Alignment Reference Indices in `/dev/shm` Safely
#'
#' Wrapper around `inst/scripts/fastsc_shm_stage.sh` that copies a STAR or
#' aligner reference directory from NFS/HDD into `/dev/shm/fastsc_<tag>` using
#' `flock` concurrency control and strict `MemAvailable` headroom verification.
#' Falls back gracefully to `src_dir` when RAM headroom is insufficient.
#'
#' @param action `"stage"` (copy into `/dev/shm`) or `"release"` (delete stage).
#' @param src_dir Source reference index directory (required for `"stage"`).
#' @param tag Short alphanumeric identifier for `/dev/shm/fastsc_<tag>`.
#' @param min_free_ram_gb Minimum physical RAM headroom (GB) that must remain
#'   available after staging (default `64L`).
#' @return For `"stage"`, the staged path (or `src_dir` if headroom guard
#'   triggered). For `"release"`, invisibly returns `TRUE`.
#' @export
fastsc_shm_stage <- function(action = c("stage", "release"),
                             src_dir = NULL,
                             tag = "star_ref",
                             min_free_ram_gb = 64L) {
  action <- match.arg(action)
  if (!identical(Sys.info()[["sysname"]], "Linux")) {
    warning("fastsc_shm_stage() requires Linux /dev/shm; returning original path.")
    return(if (identical(action, "stage")) src_dir else invisible(FALSE))
  }
  script <- system.file("scripts", "fastsc_shm_stage.sh", package = "FastSC")
  if (!nzchar(script) || !file.exists(script)) {
    stop("Bundled fastsc_shm_stage.sh not found in FastSC installation.")
  }
  if (identical(action, "stage")) {
    if (is.null(src_dir) || !dir.exists(src_dir)) stop("src_dir not found: ", src_dir)
    stage_args <- c(
      script, "stage", path.expand(src_dir), as.character(tag)[1L],
      as.character(as.integer(min_free_ram_gb)), as.character(Sys.getpid())
    )
    res <- system2("bash", args = shQuote(stage_args), stdout = TRUE)
    rc <- attr(res, "status")
    if (!is.null(rc) && !identical(as.integer(rc), 0L)) {
      stop("fastsc_shm_stage.sh stage exited with non-zero status: ", rc)
    }
    if (length(res) < 1L || !nzchar(res[length(res)])) {
      stop("fastsc_shm_stage.sh stage returned empty output.")
    }
    return(res[length(res)])
  } else {
    rel_args <- c(script, "release", as.character(tag)[1L], as.character(Sys.getpid()))
    rc <- system2("bash", args = shQuote(rel_args))
    if (!identical(as.integer(rc), 0L)) {
      stop("fastsc_shm_stage.sh release exited with non-zero status: ", rc)
    }
    return(invisible(TRUE))
  }
}

#' High-Speed STARsolo Upstream Alignment Wrapper (CellRanger 7/8 Matched)
#'
#' Launches FastSC's bundled `fastsc_align.sh` pipeline combining `STAR-avx2`
#' (>= 2.7.11), `igzip`/`pigz` high-throughput FASTQ streaming, guarded
#' `/dev/shm` genome index staging, and CellRanger-style intronic/UMI
#' quantification (`--soloFeatures GeneFull_Ex50pAS`, `EmptyDrops_CR`,
#' `1MM_CR`, `MultiGeneUMI_CR`).
#'
#' @param sample_id Sample identifier.
#' @param r1 Character vector of R1 FASTQ(.gz) file path(s).
#' @param r2 Character vector of R2 FASTQ(.gz) file path(s).
#' @param genome_dir Path to a STAR (>= 2.7.11) genome index directory.
#' @param whitelist Path to 10X/platform cell barcode whitelist (`.txt` or `.txt.gz`).
#' @param out_dir Output directory (will contain `filtered_feature_bc_matrix/`).
#' @param chemistry Library chemistry preset: `"10x_5p_r2"` (default, fastest
#'   in the original benchmark), `"10x_5p_pe"`,
#'   `"10x_3p_v3"`, `"10x_3p_v2"`, or `"10x_3p_v4"`.
#' @param threads Integer thread count or `"auto"` (load-aware up to 40).
#' @param shm_mode `"/dev/shm"` staging policy: `"stage"` (default), `"loadkeep"`, or `"none"`.
#' @param keep_shm Logical; keep staged index in `/dev/shm` after exit for
#'   multi-sample batch reuse (default `FALSE`).
#' @param keep_bam Logical; emit sorted BAM (default `FALSE` for maximum throughput).
#' @param features STARsolo feature mode (default `"GeneFull_Ex50pAS"`).
#' @param star_bin Optional explicit path to `STAR-avx2` / `STAR`.
#' @param pe_mate_rescue Enable mate-level annotation and UMI checks for 5-prime
#'   pairs. Requires the companion FastSC 4.0.4 build of STAR 2.7.11b via
#'   star_bin or in the installed package's exec directory. Default off.
#' @param barcode_suffix Optional suffix (e.g., `"-1"`) appended to
#'   `filtered_feature_bc_matrix/barcodes.tsv.gz` for exact CellRanger/VDJ parity
#'   (default `""`).
#' @param dry_run Logical; if `TRUE`, returns the constructed command arguments
#'   without executing (useful for verification and cross-platform tests).
#' @param shm_tag Alphanumeric identifier for `/dev/shm/fastsc_<shm_tag>`
#'   staging isolation across concurrent runs/genomes (default `"star_ref"`).
#' @return A list with `status`, `command`, `matrix_dir`, and `summary_file`.
#' @export
fastsc_starsolo <- function(sample_id,
                            r1,
                            r2,
                            genome_dir,
                            whitelist,
                            out_dir,
                            chemistry = c("10x_5p_r2", "10x_5p_pe", "10x_3p_v3", "10x_3p_v2", "10x_3p_v4"),
                            threads = "auto",
                            shm_mode = c("stage", "loadkeep", "none"),
                            keep_shm = FALSE,
                            keep_bam = FALSE,
                            features = "GeneFull_Ex50pAS",
                            star_bin = NULL,
                            barcode_suffix = "",
                            dry_run = FALSE,
                            shm_tag = "star_ref",
                            pe_mate_rescue = FALSE) {
  chemistry <- match.arg(chemistry)
  if (!is.logical(pe_mate_rescue) || length(pe_mate_rescue)!=1L || is.na(pe_mate_rescue))
    stop("pe_mate_rescue must be TRUE or FALSE")
  if (pe_mate_rescue) {
    if (chemistry != "10x_5p_pe" || !identical(features, "GeneFull_Ex50pAS"))
      stop("pe_mate_rescue requires 10x_5p_pe and GeneFull_Ex50pAS")
    if (is.null(star_bin))
      star_bin <- system.file("exec", "STAR-2.7.11b-fastsc-pe", package = "FastSC")
    if (!is.character(star_bin) || length(star_bin)!=1L || is.na(star_bin) || !nzchar(star_bin))
      stop("pe_mate_rescue needs the FastSC 4.0.4 PE engine via star_bin")
  }
  shm_mode <- match.arg(shm_mode)
  shm_tag <- as.character(shm_tag)[1L]
  if (is.na(shm_tag) || !grepl("^[A-Za-z0-9._-]+$", shm_tag)) {
    stop("Invalid shm_tag (allowed: A-Za-z0-9._-): ", shm_tag)
  }
  script <- system.file("scripts", "fastsc_align.sh", package = "FastSC")
  if (!nzchar(script) || !file.exists(script)) {
    stop("Bundled fastsc_align.sh not found in FastSC installation.")
  }
  args <- c(
    script,
    "--id", as.character(sample_id)[1L],
    "--r1", paste(path.expand(r1), collapse = ","),
    "--r2", paste(path.expand(r2), collapse = ","),
    "--genome", path.expand(genome_dir),
    "--whitelist", path.expand(whitelist),
    "--outdir", path.expand(out_dir),
    "--chemistry", chemistry,
    "--threads", as.character(threads)[1L],
    "--shm-mode", shm_mode,
    "--shm-tag", shm_tag,
    "--features", features
  )
  if (pe_mate_rescue) args <- c(args, "--pe-mate-rescue")
  if (isTRUE(keep_shm)) args <- c(args, "--keep-shm")
  if (isTRUE(keep_bam)) args <- c(args, "--keep-bam")
  if (!is.null(star_bin) && nzchar(star_bin)) args <- c(args, "--star-bin", path.expand(star_bin))
  if (!is.null(barcode_suffix) && nzchar(barcode_suffix)) {
    args <- c(args, "--barcode-suffix", as.character(barcode_suffix)[1L])
  }

  matrix_dir <- file.path(path.expand(out_dir), "filtered_feature_bc_matrix")
  summary_file <- file.path(path.expand(out_dir), "fastsc_align_summary.tsv")
  quoted_args <- shQuote(args)
  cmd_str <- paste(c("bash", quoted_args), collapse = " ")

  if (isTRUE(dry_run)) {
    return(list(
      status       = 0L,
      dry_run      = TRUE,
      command      = cmd_str,
      args         = args,
      matrix_dir   = matrix_dir,
      summary_file = summary_file
    ))
  }
  if (!identical(Sys.info()[["sysname"]], "Linux")) {
    stop("fastsc_starsolo() execution is supported on Linux servers (use dry_run = TRUE to inspect commands).")
  }
  rc <- system2("bash", args = quoted_args)
  if (!identical(as.integer(rc), 0L)) {
    stop("fastsc_align.sh exited with non-zero status: ", rc)
  }
  req_files <- file.path(matrix_dir, c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))
  if (!dir.exists(matrix_dir) || any(!file.exists(req_files)) ||
      any(is.na(file.info(req_files)$size) | file.info(req_files)$size <= 0)) {
    stop("fastsc_align.sh reported success, but required output matrix files are missing or empty in: ", matrix_dir)
  }
  list(
    status       = as.integer(rc),
    dry_run      = FALSE,
    command      = cmd_str,
    matrix_dir   = matrix_dir,
    summary_file = summary_file
  )
}
