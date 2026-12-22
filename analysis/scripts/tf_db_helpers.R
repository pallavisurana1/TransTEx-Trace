# Readers for TF-target resources, shared by 25_ and 26_ scripts.
# Put the downloaded files in one folder (DB_DIR). File names are matched by pattern:
#   TRRUST     : *trrust*      (trrust_rawdata.human.tsv: TF, target, mode, PMID; no header)
#   KnockTF    : *knocktf*     (table of knockdown/knockout differential expression;
#                               needs TF, target gene, log2FC and P columns)
#   hTFtarget  : *htftarget*   (TF-target table; TF and target columns, optional tissue)
#   ChIP peaks : *peaks*.bed(.gz) (optional, for TSS-level checks: chrom, start, end, TF[, tissue])
# Column names are detected by pattern. If detection fails the script stops and lists the
# columns it found, so rename them or edit the patterns below.
suppressPackageStartupMessages(library(data.table))

find_col <- function(d, patterns, what) {
  hit <- NULL
  for (p in patterns) {
    hit <- grep(p, names(d), ignore.case = TRUE, value = TRUE)
    if (length(hit)) break
  }
  if (!length(hit)) stop(sprintf("Could not find the %s column. Columns present: %s", what,
                                 paste(names(d), collapse = ", ")), call. = FALSE)
  hit[1L]
}

read_trrust <- function(path) {
  d <- fread(path, header = FALSE, sep = "\t", quote = "", fill = TRUE)
  stopifnot(ncol(d) >= 3L)
  setnames(d, 1:3, c("TF", "target", "mode"))
  unique(d[, .(source = "TRRUST", TF = toupper(TF), target = toupper(target),
               tissue = NA_character_, score = NA_real_)], by = c("TF", "target"))
}

# KnockTF: keep a target as regulated when |log2FC| >= lfc and P <= p in that experiment.
read_knocktf <- function(path, lfc = 1, p = 0.05) {
  d <- fread(path, quote = "", fill = TRUE)
  tf <- find_col(d, c("^TF$", "tf_?name", "^TF", "regulator"), "TF")
  tg <- find_col(d, c("^target", "^gene", "gene_?symbol"), "target gene")
  fc <- find_col(d, c("log2_?fc", "log_?fc", "fold"), "log2 fold change")
  pv <- find_col(d, c("^p_?val", "pvalue", "^p$", "p\\.?val"), "P value")
  ti <- grep("tissue|biosample|sample_?type", names(d), ignore.case = TRUE, value = TRUE)
  message("KnockTF columns: TF=", tf, " target=", tg, " log2FC=", fc, " P=", pv,
          " tissue=", if (length(ti)) ti[1L] else "none")
  x <- d[abs(as.numeric(get(fc))) >= lfc & as.numeric(get(pv)) <= p]
  x[, .(source = "KnockTF", TF = toupper(get(tf)), target = toupper(get(tg)),
        tissue = if (length(ti)) as.character(get(ti[1L])) else NA_character_,
        score = as.numeric(get(fc)))]
}

read_htftarget <- function(path) {
  d <- fread(path, quote = "", fill = TRUE)
  tf <- find_col(d, c("^TF$", "tf_?name", "^TF"), "TF")
  tg <- find_col(d, c("^target", "^gene", "gene_?symbol"), "target gene")
  ti <- grep("tissue|biosample|cell", names(d), ignore.case = TRUE, value = TRUE)
  message("hTFtarget columns: TF=", tf, " target=", tg, " tissue=", if (length(ti)) ti[1L] else "none")
  d[, .(source = "hTFtarget", TF = toupper(get(tf)), target = toupper(get(tg)),
        tissue = if (length(ti)) as.character(get(ti[1L])) else NA_character_, score = NA_real_)]
}

# Returns one table of unique (source, TF, target[, tissue]) rows from every file found.
load_tf_databases <- function(db_dir) {
  pick <- function(pattern) {
    paths <- list.files(db_dir, recursive = TRUE, full.names = TRUE)
    paths <- paths[grepl(pattern, substring(paths, nchar(db_dir) + 2L), ignore.case = TRUE)]
    paths <- paths[grepl("[.](txt|tsv|csv)([.]gz)?$", paths, ignore.case = TRUE)]
    if (length(paths) > 1L) stop("Multiple files for ", pattern, ": ", paste(paths, collapse = ", "))
    paths
  }
  parts <- list()
  f <- pick("trrust");    if (length(f)) parts$TRRUST   <- read_trrust(f[1L])
  f <- pick("knocktf");   if (length(f)) parts$KnockTF  <- read_knocktf(f[1L])
  f <- pick("htftarget"); if (length(f)) parts$hTFtarget <- read_htftarget(f[1L])
  if (!length(parts)) stop("No TRRUST/KnockTF/hTFtarget files found in ", db_dir, call. = FALSE)
  db <- unique(rbindlist(parts, use.names = TRUE))
  db <- db[nzchar(TF) & nzchar(target) & !is.na(TF) & !is.na(target)]
  message("Loaded: ", paste(sprintf("%s=%s edges", names(parts), format(sapply(parts, nrow), big.mark = ",")),
                            collapse = "; "))
  db
}

# Optional ChIP peak table (BED-like). Columns: chrom, start, end, TF[, tissue]. 0-based starts are fine.
load_tf_peaks <- function(path, tfs = NULL) {
  d <- fread(path, header = FALSE, fill = TRUE)
  stopifnot(ncol(d) >= 4L)
  setnames(d, 1:4, c("chrom", "start", "end", "TF"))
  d[, TF := toupper(TF)]
  if (!any(grepl("^chr", d$chrom))) d[, chrom := paste0("chr", chrom)]
  if (!is.null(tfs)) d <- d[TF %chin% toupper(tfs)]
  d[, `:=`(start = as.integer(start), end = as.integer(end))]
  d[, .(chrom, start, end, TF)]
}
