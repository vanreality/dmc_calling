#!/usr/bin/env Rscript
# ============================================================
# DMC analysis with DSS (v2.5) from CpG bedGraph files
# - Input folder contains: {sample}-[N|T]_CpG.bedGraph
#   * 'N' = Normal (control group), 'T' = Tumor (treatment group)
#   * bedGraph:
#       line1: starts with 'track' (comment)
#       from line2: 6 columns: chr start end meth_rate meth_count unmeth_count
# - Filtering:
#     MIN_COV = 5 (per-sample coverage threshold)
#     MIN_SAMPLES_PER_GROUP = 3 (per group, sites must be covered in >=3 samples)
# - Output: DMC_results.tsv (tab-separated)
# - Usage:
#     Rscript dss_dmc.R --in_dir=./bam_rmdup --out_dmc=./DMC_results.tsv
# ============================================================

options(stringsAsFactors = FALSE)
options(warn = 1)  # show warnings as they occur

suppressPackageStartupMessages({
  library(data.table)
  library(DSS)
})

# ---------------- Parameters (fixed by requirement) ----------------
MIN_COV <- 5
MIN_SAMPLES_PER_GROUP <- 3
DEFAULT_P_THRESH <- 1e-3  # p-value threshold for callDML()

# --------------- Simple argument parsing (key=val) ----------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  kv <- list(in_dir = "./bam_rmdup",
             out_dmc = "DMC_results.tsv",
             p_thresh = DEFAULT_P_THRESH)
  if (length(args) > 0) {
    for (a in args) {
      if (grepl("^--", a)) {
        parts <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
        key <- parts[1]
        val <- ifelse(length(parts) == 2, parts[2], NA_character_)
        if (!is.na(val) && nzchar(val)) {
          if (key == "in_dir")   kv$in_dir   <- val
          if (key == "out_dmc")  kv$out_dmc  <- val
          if (key == "p_thresh") kv$p_thresh <- as.numeric(val)
        }
      }
    }
  }
  kv
}

args <- parse_args()
message("[Args] in_dir   = ", args$in_dir)
message("[Args] out_dmc  = ", args$out_dmc)
message("[Args] p_thresh = ", args$p_thresh)

# ----------------- Version check for DSS >= 2.5 -------------------
dss_ver <- as.character(utils::packageVersion("DSS"))
message("[Info] DSS version: ", dss_ver)
if (package_version(dss_ver) < package_version("2.5.0")) {
  warning("DSS >= 2.5.0 is recommended; your version is ", dss_ver)
}

# ---------------------- Filename utilities ------------------------
# Expecting filenames like: {sampleBase}-N_CpG.bedGraph OR {sampleBase}-T_CpG.bedGraph
parse_name_group <- function(fname) {
  bn <- basename(fname)
  m <- regexec("^(.*)-([NT])_CpG\\.bedGraph$", bn)
  xs <- regmatches(bn, m)[[1]]
  if (length(xs) != 3) {
    stop(sprintf("File name does not match pattern '*-[N|T]_CpG.bedGraph': %s", bn))
  }
  list(sample_base = xs[2], group = xs[3])  # "N" or "T"
}

# ---------------------- Reader to DSS format ----------------------
# For each file, return data.frame with columns: chr, pos (1-based), N, X
read_bedgraph_to_dss <- function(fpath) {
  # Skip 'track' line
  dt <- suppressWarnings(
    fread(fpath, skip = 1L, header = FALSE, showProgress = FALSE)
  )
  if (ncol(dt) < 6) {
    stop(sprintf("Unexpected column count in %s; expected 6 data columns after header.", fpath))
  }
  setnames(dt, c("chr", "start", "end", "meth_rate", "meth_count", "unmeth_count"))

  # Convert to DSS columns
  dt[, pos := as.integer(start) + 1L]  # bedGraph start is 0-based; CpG position is start+1
  dt[, N   := as.integer(meth_count) + as.integer(unmeth_count)]
  dt[, X   := as.integer(meth_count)]

  # Keep valid rows (N > 0), aggregate duplicates if any
  dt <- dt[N > 0, .(chr, pos, N, X)]
  dt <- dt[, .(N = sum(N), X = sum(X)), by = .(chr, pos)]
  setorder(dt, chr, pos)
  as.data.frame(dt)
}

# --------------------------- Main flow ----------------------------
# 1) Collect files
files <- list.files(args$in_dir, pattern = "_CpG\\.bedGraph$", full.names = TRUE)
if (length(files) == 0L) {
  stop(sprintf("No '*_CpG.bedGraph' files found under: %s", args$in_dir))
}

# 2) Load samples and tag unique names with _N/_T to avoid name collision
dat_list <- list()  # named list of data.frames (chr, pos, N, X)
grp_map  <- c()     # named vector: names = unique sample names, values = "N"/"T"

for (f in files) {
  info <- parse_name_group(f)
  unique_sample <- paste0(info$sample_base, "_", info$group)  # e.g., sample1_N, sample1_T
  message(sprintf("[Load] %s -> sample=%s, group=%s", basename(f), unique_sample, info$group))
  df <- read_bedgraph_to_dss(f)
  if (nrow(df) == 0L) {
    warning(sprintf("No valid rows after filtering N>0 in %s; skipped.", f))
    next
  }
  dat_list[[unique_sample]] <- df
  grp_map[unique_sample] <- info$group
}

if (length(dat_list) == 0L) stop("No valid samples loaded after reading all files.")

normal_samples <- names(grp_map[grp_map == "N"])
tumor_samples  <- names(grp_map[grp_map == "T"])
if (length(normal_samples) == 0L) stop("No Normal (-N) samples detected.")
if (length(tumor_samples)  == 0L) stop("No Tumor (-T) samples detected.")

message("[Info] Control (Normal) samples:   ", paste(normal_samples, collapse = ", "))
message("[Info] Treatment (Tumor) samples: ", paste(tumor_samples,  collapse = ", "))

# 3) Per-sample coverage filter (N >= MIN_COV)
message(sprintf("[Filter] Per-sample coverage: keep sites with N >= %d", MIN_COV))
dat_list <- lapply(dat_list, function(df) df[df$N >= MIN_COV, ])

# Remove samples that became empty after per-sample filter
empty_samples <- names(dat_list)[vapply(dat_list, nrow, integer(1)) == 0L]
if (length(empty_samples)) {
  warning("Samples empty after per-sample filtering removed: ", paste(empty_samples, collapse = ", "))
  dat_list[empty_samples] <- NULL
  grp_map <- grp_map[names(dat_list)]
  normal_samples <- names(grp_map[grp_map == "N"])
  tumor_samples  <- names(grp_map[grp_map == "T"])
  if (length(normal_samples) == 0L) stop("No Normal samples left after filtering.")
  if (length(tumor_samples)  == 0L) stop("No Tumor samples left after filtering.")
}

# 4) Build presence table and enforce per-group site coverage
#    Requirement: each retained site must be covered in >= MIN_SAMPLES_PER_GROUP
#    samples in BOTH groups (i.e., >=3 Normal and >=3 Tumor)
message(sprintf("[Filter] Per-group site presence: keep sites with >= %d samples per group",
                MIN_SAMPLES_PER_GROUP))

# Make a long table: (chr, pos, sample, group)
dt_all <- rbindlist(lapply(names(dat_list), function(s) {
  d <- as.data.table(dat_list[[s]])[, .(chr, pos)]
  d[, sample := s]
  d[, group  := ifelse(endsWith(s, "_N"), "N", "T")]
  d
}), use.names = TRUE)

# Distinct rows
dt_all <- unique(dt_all, by = c("chr", "pos", "sample", "group"))

# Count #samples per (chr,pos,group), then cast wide
counts <- dt_all[, .(n = uniqueN(sample)), by = .(chr, pos, group)]
counts_wide <- dcast(counts, chr + pos ~ group, value.var = "n", fill = 0)

# Rename to clear names and filter
if (!"N" %in% names(counts_wide)) counts_wide[, N := 0L]
if (!"T" %in% names(counts_wide)) counts_wide[, T := 0L]
setnames(counts_wide, old = c("N", "T"), new = c("nN", "nT"))

keep_sites <- counts_wide[nN >= MIN_SAMPLES_PER_GROUP & nT >= MIN_SAMPLES_PER_GROUP, .(chr, pos)]
if (nrow(keep_sites) == 0L) {
  stop("No sites satisfy per-group presence filter; try lowering thresholds or check data.")
}

# 5) Subset each sample to kept sites only
setkey(keep_sites, chr, pos)
dat_list <- lapply(dat_list, function(df) {
  d <- as.data.table(df)
  setkey(d, chr, pos)
  out <- d[keep_sites, nomatch = 0L]
  as.data.frame(out)
})

# Remove samples that became empty after group-presence filtering
empty_samples2 <- names(dat_list)[vapply(dat_list, nrow, integer(1)) == 0L]
if (length(empty_samples2)) {
  warning("Samples empty after per-group presence filtering removed: ",
          paste(empty_samples2, collapse = ", "))
  dat_list[empty_samples2] <- NULL
  grp_map <- grp_map[names(dat_list)]
  normal_samples <- names(grp_map[grp_map == "N"])
  tumor_samples  <- names(grp_map[grp_map == "T"])
  if (length(normal_samples) == 0L) stop("No Normal samples left after group filter.")
  if (length(tumor_samples)  == 0L) stop("No Tumor samples left after group filter.")
}

# 6) Build BSseq object for DSS
message("[DSS] Constructing BSseq object...")
bsobj <- makeBSseqData(dat = dat_list, sampleNames = names(dat_list))

# 7) Run two-group DML test (Normal = control, Tumor = treatment)
message("[DSS] Running DMLtest (control = Normal, treatment = Tumor)...")
dmlTest <- DMLtest(
  bsobj,
  group1 = normal_samples,   # control
  group2 = tumor_samples     # treatment
)

# 8) Call DMCs
message(sprintf("[DSS] Calling DMCs with p.threshold = %g ...", args$p_thresh))
dmc <- callDML(dmlTest, p.threshold = args$p_thresh)

# 9) Write result
if (nrow(dmc) == 0L) {
  warning("No DMCs detected at current threshold; writing empty header.")
  hdr <- data.frame(chr = character(), pos = integer(), mu1 = numeric(), mu2 = numeric(),
                    diff = numeric(), pval = numeric(), fdr = numeric())
  write.table(hdr, file = args$out_dmc, sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  fwrite(dmc, file = args$out_dmc, sep = "\t", quote = FALSE)
}
message("[Done] DMC results written to: ", args$out_dmc)