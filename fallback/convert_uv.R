#!/usr/bin/env Rscript
# convert_uv.R - pull the UV/PDA traces straight out of Shimadzu .lcd files.
#
# ProteoWizard converts the MS part of a .lcd but drops the UV channels, so this
# covers the other half. It writes <name>_UV.csv next to each .lcd, which lcms_fig.py
# picks up automatically. No LabSolutions, no manual ASCII export.
#
#   Rscript convert_uv.R <folder-or-file> [...]
#
# One-off install:
#   install.packages("chromConverter", repos = "https://cloud.r-project.org")
#
# Output: rt_min, then one column per wavelength, intensities in mV (already scaled
# by chromConverter, so they match the LabSolutions ASCII export).
# Also writes <name>_meta.txt with the run metadata the .lcd carries.

suppressMessages({
  if (!requireNamespace("chromConverter", quietly = TRUE))
    stop("chromConverter is not installed. Run: install.packages(\"chromConverter\", repos = \"https://cloud.r-project.org\")")
  library(chromConverter)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- "."

files <- unlist(lapply(args, function(p) {
  if (dir.exists(p)) list.files(p, pattern = "\\.lcd$", full.names = TRUE, ignore.case = TRUE) else p
}))
files <- unique(files)
if (!length(files)) stop("no .lcd files found")

# Retention times: chromConverter puts them in the rownames. If they are not usable,
# rebuild them from the time_range / time_interval attributes, anchored on the END of
# the run -- the reader drops the duplicated t = 0 point, so the series starts one
# interval in (1800 points over a 15 min run, 0.00833 .. 15.000).
get_times <- function(x) {
  n <- nrow(x)
  rn <- suppressWarnings(as.numeric(rownames(x)))
  if (length(rn) == n && !anyNA(rn) && n > 1 && all(diff(rn) > 0)) return(rn)
  tr <- attr(x, "time_range")
  iv <- attr(x, "time_interval")
  if (!is.null(tr) && !is.null(iv) && is.finite(iv) && iv > 0)
    return(seq(to = tr[2], by = iv, length.out = n))
  if (!is.null(tr)) return(seq(tr[1], tr[2], length.out = n))
  seq_len(n)
}

channel_name <- function(x, fallback) {
  wl <- attr(x, "wavelength")
  if (!is.null(wl) && is.finite(wl)) return(format(wl, trim = TRUE))
  # e.g. "A, 254nm" -> "254"
  m <- regmatches(fallback, regexpr("[0-9]+(\\.[0-9]+)?(?=\\s*nm)", fallback, perl = TRUE))
  if (length(m)) m else fallback
}

write_meta <- function(x, out) {
  keys <- c("sample_name", "sample_id", "instrument", "detector_model", "operator",
            "run_datetime", "method", "batch", "sample_injection_volume",
            "detector_y_unit", "time_unit", "source_file")
  lines <- character(0)
  for (k in keys) {
    v <- attr(x, k)
    if (!is.null(v) && length(v) == 1 && !is.na(v))
      lines <- c(lines, paste0(k, "\t", as.character(v)))
  }
  mp <- attr(x, "method_params")
  if (!is.null(mp$pump$flow_mL_min)) lines <- c(lines, paste0("flow_mL_min\t", mp$pump$flow_mL_min))
  if (!is.null(mp$column$temperature_C)) lines <- c(lines, paste0("column_temp_C\t", mp$column$temperature_C))
  if (length(lines)) writeLines(lines, out)
}

to_frame <- function(d) {
  # what = "chroms": a named list of one-column data frames, one per detector channel
  if (is.list(d) && !is.data.frame(d)) {
    nms <- names(d)
    if (is.null(nms)) nms <- paste0("ch", seq_along(d))
    fr <- NULL
    wls <- character(0)
    for (i in seq_along(d)) {
      x <- d[[i]]
      if (is.null(fr)) fr <- data.frame(rt_min = get_times(x))
      vals <- x[[1]]
      if (length(vals) != nrow(fr)) {
        warning(sprintf("channel '%s' has %d points, expected %d - skipped", nms[i], length(vals), nrow(fr)))
        next
      }
      wls <- c(wls, channel_name(x, nms[i]))
      fr[[paste0("v", i)]] <- as.numeric(vals)
    }
    if (is.null(fr) || ncol(fr) < 2) stop("no usable UV channels")
    names(fr) <- c("rt_min", make.unique(wls, sep = "_"))
    return(list(frame = fr, first = d[[1]]))
  }
  # what = "pda": one data frame, rows = times, columns = wavelengths
  fr <- data.frame(rt_min = get_times(d))
  for (j in seq_len(ncol(d))) fr[[colnames(d)[j]]] <- as.numeric(d[[j]])
  names(fr) <- c("rt_min", make.unique(sub("\\s*nm$", "", colnames(d)), sep = "_"))
  list(frame = fr, first = d)
}

read_one <- function(f) {
  for (what in c("chroms", "pda")) {
    r <- try(read_shimadzu_lcd(f, what = what, format_out = "data.frame"), silent = TRUE)
    if (!inherits(r, "try-error")) {
      res <- try(to_frame(r), silent = TRUE)
      if (!inherits(res, "try-error")) return(c(res, list(what = what)))
    }
  }
  NULL
}

ok <- 0
for (f in files) {
  out <- sub("\\.lcd$", "_UV.csv", f, ignore.case = TRUE)
  res <- read_one(f)
  if (is.null(res)) {
    cat(sprintf("%s: FAILED - no UV/PDA data could be read\n", basename(f)))
    next
  }
  fr <- res$frame
  fr$rt_min <- round(fr$rt_min, 6)
  write.csv(fr, out, row.names = FALSE, quote = FALSE)
  write_meta(res$first, sub("\\.lcd$", "_meta.txt", f, ignore.case = TRUE))
  cat(sprintf("%s -> %s  (%s, %d points, %.4f-%.3f min, channels: %s)\n",
              basename(f), basename(out), res$what, nrow(fr),
              min(fr$rt_min), max(fr$rt_min), paste(names(fr)[-1], collapse = ", ")))
  ok <- ok + 1
}
cat(sprintf("\n%d of %d file(s) converted.\n", ok, length(files)))
