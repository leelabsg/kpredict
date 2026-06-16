# =============================================================================
# utils.R
# Shared helpers for QTL colocalization and association analyses.
# =============================================================================

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)))
  }
  getwd()
}

get_arg_value <- function(flag, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  eq_pattern <- paste0("^", flag, "=")
  eq_hit <- grep(eq_pattern, args, value = TRUE)
  if (length(eq_hit) > 0) return(sub(eq_pattern, "", eq_hit[1]))

  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[idx + 1])

  default
}

load_analysis_config <- function(default_path = "config.R") {
  config_path <- get_arg_value("--config", default_path)
  if (!file.exists(config_path)) {
    stop(
      "Config file not found: ", config_path,
      "\nCopy config_template.R to config.R, edit paths, then pass --config config.R."
    )
  }
  env <- new.env(parent = baseenv())
  sys.source(config_path, envir = env)
  as.list(env, all.names = TRUE)
}

cfg_get <- function(cfg, name, default = NULL, required = FALSE) {
  if (!is.null(cfg[[name]])) return(cfg[[name]])
  if (required) stop("Missing required config object: ", name)
  default
}

require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Please install required R package(s): ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

require_columns <- function(dt, cols, context = "input") {
  missing <- setdiff(cols, names(dt))
  if (length(missing) > 0) {
    stop(context, " is missing required column(s): ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

safe_start <- function(x) pmax(1, as.numeric(x))

sanitize_filename <- function(x) {
  gsub("[^A-Za-z0-9_.-]", "_", as.character(x))
}

normalize_chr <- function(x) {
  gsub("^chr", "", as.character(x), ignore.case = TRUE)
}

median_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  stats::median(x)
}

zscore <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  s <- stats::sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - m) / s
}

log_transform_then_zscore <- function(x, colname = NULL) {
  x <- suppressWarnings(as.numeric(x))
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  if (all(x > 0, na.rm = TRUE)) {
    x <- log(x)
  } else if (all(x >= 0, na.rm = TRUE)) {
    x <- log1p(x)
  } else {
    warning("Negative values in ", colname %||% "column", "; skipping log transform")
  }
  zscore(x)
}

preprocess_omics_table <- function(dt, data_type = c("protein", "metabolite", "none"), id_col = "user_id") {
  data_type <- match.arg(data_type)
  dt <- data.table::copy(dt)
  cols <- setdiff(names(dt), c(id_col, "date"))
  if (length(cols) == 0) return(dt)

  if (data_type == "protein") {
    dt[, (cols) := lapply(.SD, zscore), .SDcols = cols]
  } else if (data_type == "metabolite") {
    for (cc in cols) dt[[cc]] <- log_transform_then_zscore(dt[[cc]], colname = cc)
  }
  dt
}

drop_optional_date <- function(dt) {
  dt <- data.table::copy(dt)
  if ("date" %in% names(dt)) dt[, date := NULL]
  dt
}

to_binary_exposure <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(!is.na(x) & x > 0, 1, 0)
}

classify_outcome <- function(x) {
  v <- unique(stats::na.omit(suppressWarnings(as.numeric(x))))
  if (length(v) > 0 && all(v %in% c(0, 1))) "binary" else "continuous"
}

list_qtl_files <- function(source_cfg, omics_type = NULL) {
  base_dir <- source_cfg$base_dir
  pattern <- source_cfg$file_pattern %||% "\\.txt(\\.gz)?$"
  id_strip <- source_cfg$id_strip %||% pattern

  if (is.null(base_dir) || !dir.exists(base_dir)) {
    warning("QTL base_dir does not exist for ", omics_type %||% "source", ": ", base_dir)
    return(data.table::data.table(omics_type = character(), file = character(), omics = character()))
  }

  files <- list.files(base_dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  data.table::data.table(
    omics_type = omics_type %||% NA_character_,
    file = files,
    omics = sub(id_strip, "", basename(files))
  )
}

read_saige_sumstats <- function(file) {
  header <- names(data.table::fread(file, nrows = 0))
  wanted <- c("MarkerID", "CHR", "POS", "Allele1", "Allele2", "AF_Allele2", "BETA", "SE", "N", "p.value_gc")
  dt <- data.table::fread(file, select = intersect(wanted, header))

  data.table::setnames(dt, "MarkerID", "snp", skip_absent = TRUE)
  data.table::setnames(dt, "CHR", "chr", skip_absent = TRUE)
  data.table::setnames(dt, "POS", "pos", skip_absent = TRUE)
  data.table::setnames(dt, "Allele1", "a1", skip_absent = TRUE)
  data.table::setnames(dt, "Allele2", "a2", skip_absent = TRUE)
  data.table::setnames(dt, "BETA", "beta", skip_absent = TRUE)
  data.table::setnames(dt, "SE", "se", skip_absent = TRUE)
  data.table::setnames(dt, "p.value_gc", "p", skip_absent = TRUE)

  require_columns(dt, c("snp", "chr", "pos", "a1", "a2", "beta", "se"), context = basename(file))

  dt[, chr := normalize_chr(chr)]
  dt[, pos := suppressWarnings(as.numeric(pos))]
  dt[, beta := suppressWarnings(as.numeric(beta))]
  dt[, se := suppressWarnings(as.numeric(se))]
  dt[, a1 := toupper(as.character(a1))]
  dt[, a2 := toupper(as.character(a2))]

  if ("AF_Allele2" %in% names(dt)) {
    dt[, maf := pmin(suppressWarnings(as.numeric(AF_Allele2)), 1 - suppressWarnings(as.numeric(AF_Allele2)))]
  } else if (!"maf" %in% names(dt)) {
    dt[, maf := NA_real_]
  }
  if (!"N" %in% names(dt)) dt[, N := NA_real_]
  dt[, N := suppressWarnings(as.numeric(N))]

  dt <- dt[!is.na(chr) & !is.na(pos) & !is.na(snp)]
  dt <- dt[!is.na(beta) & !is.na(se) & se > 0]
  dt
}

read_gwas_sumstats <- function(file, column_map = list()) {
  default_map <- list(
    chr = "Chr_hg38",
    pos = "Pos_hg38",
    snp = "MarkerName_hg38",
    a1 = "EA",
    a2 = "NEA",
    beta = "Beta",
    se = "SE",
    p = "P",
    eaf = "EAF",
    n = "Neff"
  )
  column_map <- utils::modifyList(default_map, column_map)

  dt <- data.table::fread(file)
  for (target in names(column_map)) {
    source <- column_map[[target]]
    if (!is.null(source) && !is.na(source) && source %in% names(dt)) {
      data.table::setnames(dt, source, target, skip_absent = TRUE)
    }
  }

  data.table::setnames(dt, "n", "N", skip_absent = TRUE)
  require_columns(dt, c("chr", "pos", "a1", "a2", "beta", "se"), context = basename(file))

  dt[, chr := normalize_chr(chr)]
  dt[, pos := suppressWarnings(as.numeric(pos))]
  dt[, beta := suppressWarnings(as.numeric(beta))]
  dt[, se := suppressWarnings(as.numeric(se))]
  dt[, a1 := toupper(as.character(a1))]
  dt[, a2 := toupper(as.character(a2))]

  if (!"snp" %in% names(dt)) dt[, snp := paste(chr, pos, sep = ":")]
  if ("eaf" %in% names(dt)) {
    dt[, eaf := suppressWarnings(as.numeric(eaf))]
    dt[, maf := pmin(eaf, 1 - eaf)]
  } else if (!"maf" %in% names(dt)) {
    dt[, maf := NA_real_]
  }
  if (!"N" %in% names(dt)) dt[, N := NA_real_]
  dt[, N := suppressWarnings(as.numeric(N))]

  dt <- dt[!is.na(chr) & !is.na(pos)]
  dt <- dt[!is.na(beta) & !is.na(se) & se > 0]
  dt
}

is_palindromic <- function(a1, a2) {
  a1 <- toupper(as.character(a1))
  a2 <- toupper(as.character(a2))
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

harmonize_by_snp <- function(d1, d2, ld_mat, snp_order, min_snps = 5, drop_palindromic = TRUE) {
  common <- Reduce(intersect, list(d1$snp, d2$snp, rownames(ld_mat)))
  if (length(common) < min_snps) return(NULL)
  common <- snp_order[snp_order %in% common]

  d1m <- data.table::copy(d1[match(common, d1[["snp"]])])
  d2m <- data.table::copy(d2[match(common, d2[["snp"]])])

  keep <- !is.na(d1m$beta) & !is.na(d2m$beta) &
    !is.na(d1m$se) & !is.na(d2m$se) & d1m$se > 0 & d2m$se > 0
  d1m <- d1m[keep]
  d2m <- d2m[keep]
  if (nrow(d1m) < min_snps) return(NULL)

  d1m[, `:=`(a1 = toupper(a1), a2 = toupper(a2))]
  d2m[, `:=`(a1 = toupper(a1), a2 = toupper(a2))]

  same <- d1m$a1 == d2m$a1 & d1m$a2 == d2m$a2
  flip <- d1m$a1 == d2m$a2 & d1m$a2 == d2m$a1
  keep_allele <- same | flip
  d1m <- d1m[keep_allele]
  d2m <- d2m[keep_allele]
  flip <- flip[keep_allele]
  if (nrow(d1m) < min_snps) return(NULL)

  if (isTRUE(drop_palindromic)) {
    keep_nonpal <- !is_palindromic(d1m$a1, d1m$a2)
    d1m <- d1m[keep_nonpal]
    d2m <- d2m[keep_nonpal]
    flip <- flip[keep_nonpal]
    if (nrow(d1m) < min_snps) return(NULL)
  }

  d2m[flip, beta := -beta]

  dup_keep <- !duplicated(d1m$snp)
  d1m <- d1m[dup_keep]
  d2m <- d2m[dup_keep]
  if (nrow(d1m) < min_snps) return(NULL)

  final_snps <- d1m$snp
  ld_match <- ld_mat[final_snps, final_snps, drop = FALSE]
  list(d1 = d1m, d2 = d2m, ld = ld_match)
}

harmonize_by_position <- function(qtl, gwas, ld_mat, snp_order, min_snps = 5, drop_palindromic = TRUE) {
  q <- data.table::copy(qtl[!duplicated(pos)])
  g <- data.table::copy(gwas[!duplicated(pos)])
  common_pos <- intersect(q$pos, g$pos)
  if (length(common_pos) < min_snps) return(NULL)

  q <- q[match(common_pos, q[["pos"]])]
  g <- g[match(common_pos, g[["pos"]])]
  g[, snp := q$snp]

  harmonize_by_snp(q, g, ld_mat, snp_order, min_snps = min_snps, drop_palindromic = drop_palindromic)
}

make_coloc_dataset <- function(dt, ld_mat = NULL, trait_type = "quant", case_proportion = NA_real_) {
  d <- list(
    snp = dt$snp,
    beta = suppressWarnings(as.numeric(dt$beta)),
    varbeta = suppressWarnings(as.numeric(dt$se))^2,
    type = trait_type,
    position = suppressWarnings(as.numeric(dt$pos))
  )
  if (!is.null(ld_mat)) d$LD <- ld_mat

  n_value <- median_or_na(dt$N)
  if (is.finite(n_value)) d$N <- n_value

  if ("maf" %in% names(dt) && !all(is.na(dt$maf))) {
    d$MAF <- suppressWarnings(as.numeric(dt$maf))
  }

  if (identical(trait_type, "cc")) {
    if (!is.finite(case_proportion) || case_proportion <= 0 || case_proportion >= 1) {
      stop("Case-control coloc dataset requires case_proportion strictly between 0 and 1.")
    }
    d$s <- case_proportion
  }
  d
}

make_ld_matrix <- function(snps, chr, start, end, out_prefix, plink_bin, ref_dir,
                           ref_prefix = "chr", threads = 1, keep_files = FALSE) {
  if (Sys.which(plink_bin) == "" && !file.exists(plink_bin)) {
    stop("PLINK binary not found: ", plink_bin)
  }

  bfile <- file.path(ref_dir, paste0(ref_prefix, chr))
  expected <- paste0(bfile, c(".bed", ".bim", ".fam"))
  if (!all(file.exists(expected))) {
    stop("Missing PLINK reference files for chr", chr, ": ", paste(expected[!file.exists(expected)], collapse = ", "))
  }

  tmp_snplist <- tempfile(fileext = ".txt")
  writeLines(unique(as.character(snps)), tmp_snplist)

  generated <- paste0(out_prefix, c(".ld", ".snplist", ".log", ".nosex"))
  if (!isTRUE(keep_files)) {
    on.exit(unlink(unique(c(tmp_snplist, generated))), add = TRUE)
  } else {
    on.exit(unlink(tmp_snplist), add = TRUE)
  }

  args <- c(
    "--bfile", bfile,
    "--chr", as.character(chr),
    "--from-bp", as.character(floor(as.numeric(start))),
    "--to-bp", as.character(ceiling(as.numeric(end))),
    "--extract", tmp_snplist,
    "--r", "square",
    "--write-snplist",
    "--out", out_prefix,
    "--threads", as.character(threads)
  )

  plink_out <- tryCatch(
    system2(plink_bin, args = args, stdout = TRUE, stderr = TRUE),
    error = function(e) e
  )
  if (inherits(plink_out, "error")) stop("PLINK execution failed: ", plink_out$message)
  status <- attr(plink_out, "status") %||% 0
  if (!identical(as.integer(status), 0L)) {
    msg <- paste(tail(as.character(plink_out), 20), collapse = "\n")
    stop("PLINK returned non-zero exit status ", status, ".\n", msg)
  }

  snplist_file <- paste0(out_prefix, ".snplist")
  ld_file <- paste0(out_prefix, ".ld")
  if (!file.exists(snplist_file) || !file.exists(ld_file)) {
    stop("PLINK did not produce expected LD output files for prefix: ", out_prefix)
  }

  actual_snp_order <- readLines(snplist_file)
  ld_mat <- as.matrix(data.table::fread(ld_file, header = FALSE))
  if (nrow(ld_mat) != length(actual_snp_order) || ncol(ld_mat) != length(actual_snp_order)) {
    stop("LD matrix dimension does not match PLINK SNP order for prefix: ", out_prefix)
  }
  rownames(ld_mat) <- colnames(ld_mat) <- actual_snp_order
  list(snps = actual_snp_order, ld = ld_mat, bfile = bfile)
}

extract_cs_snps <- function(susie_obj, idx) {
  idx <- as.character(idx)
  cs <- susie_obj$sets$cs
  if (!is.null(cs) && !is.null(cs[[idx]])) paste(names(cs[[idx]]), collapse = ",") else NA_character_
}

write_session_info <- function(outdir, filename = "sessionInfo.txt") {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  capture.output(utils::sessionInfo(), file = file.path(outdir, filename))
  invisible(TRUE)
}
