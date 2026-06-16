#!/usr/bin/env Rscript
# =============================================================================
# run_coloc_gwas.R
#
# Colocalization of QTL signals against an external GWAS trait, for example T2D.
# Summary statistics are harmonized by genomic position and allele labels, while
# LD is computed from the QTL-side SNPs.
# =============================================================================

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "utils.R"))
require_packages(c("data.table", "coloc"))
library(data.table)
library(coloc)

cfg <- load_analysis_config(file.path(script_dir, "config_template.R"))
qtl_sources <- cfg_get(cfg, "qtl_sources", required = TRUE)
plink_cfg <- cfg_get(cfg, "plink", required = TRUE)
gwas_cfg <- cfg_get(cfg, "gwas_coloc", required = TRUE)

gwas <- gwas_cfg$gwas
if (is.null(gwas)) stop("gwas_coloc$gwas must be defined in the config.")

regions_file <- gwas_cfg$regions_file %||% cfg$region_generation$out_file
outdir <- gwas_cfg$outdir %||% file.path("results", "coloc_qtl_vs_gwas")
min_snps <- gwas_cfg$min_snps %||% 5
drop_palindromic <- gwas_cfg$drop_palindromic %||% TRUE
make_plots <- gwas_cfg$make_plots %||% TRUE

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
temp_ld_dir <- file.path(outdir, "temp_ld_files")
dir.create(temp_ld_dir, showWarnings = FALSE, recursive = TRUE)

trait <- gwas$trait %||% "GWAS_trait"
gwas_type <- gwas$type %||% "quant"
gwas_case_proportion <- suppressWarnings(as.numeric(gwas$case_proportion %||% NA_real_))
if (identical(gwas_type, "cc") && !is.finite(gwas_case_proportion)) {
  if (isTRUE(gwas$allow_quant_approximation_if_s_missing)) {
    warning("GWAS type is case-control but case_proportion is missing. Using trait_type='quant' by explicit config override.")
    gwas_type <- "quant"
  } else {
    stop("For case-control GWAS coloc, set gwas_coloc$gwas$case_proportion = cases / (cases + controls), ",
         "or set allow_quant_approximation_if_s_missing = TRUE to explicitly use a quantitative approximation.")
  }
}

regions_all <- fread(regions_file)
require_columns(regions_all, c("omics_type", "omics", "region_id", "region_name", "chr", "start", "end"), context = regions_file)
regions_all[, chr := normalize_chr(chr)]
if (!is.null(gwas_cfg$omics_types_to_run)) regions_all <- regions_all[omics_type %in% gwas_cfg$omics_types_to_run]

regions <- regions_all[, .(
  omics_type = omics_type,
  omics = omics,
  cs = region_id,
  region_name = region_name,
  chr = chr,
  start = safe_start(start),
  end = as.numeric(end),
  lead_marker = lead_marker
)]

start_idx <- as.integer(get_arg_value("--start", gwas_cfg$start_idx %||% 1L))
end_idx <- as.integer(get_arg_value("--end", gwas_cfg$end_idx %||% nrow(regions)))
start_idx <- max(1L, start_idx)
end_idx <- min(nrow(regions), end_idx)
if (end_idx < start_idx) stop("Invalid region index range: start_idx > end_idx")
regions <- regions[start_idx:end_idx]

message("Total regions to process: ", nrow(regions), " (indices ", start_idx, "-", end_idx, ")")

omics_file_index <- lapply(names(qtl_sources), function(ot) list_qtl_files(qtl_sources[[ot]], ot))
omics_file_index <- rbindlist(omics_file_index, use.names = TRUE, fill = TRUE)

sumstats <- read_gwas_sumstats(gwas$file, column_map = gwas$column_map %||% list())
message("GWAS variants loaded: ", nrow(sumstats))

all_abf <- list()
all_susie <- list()

for (i in seq_len(nrow(regions))) {
  reg <- regions[i]
  omics_type <- reg$omics_type
  omics_id <- reg$omics
  cs_id <- reg$cs
  region_name <- reg$region_name
  chr_i <- normalize_chr(reg$chr)
  start <- reg$start
  end <- reg$end
  safe_region <- sanitize_filename(region_name)

  message("\n==== [", i, "/", nrow(regions), "] ", omics_type, ": ", omics_id,
          " | CS: ", cs_id, " | ", region_name,
          " | chr", chr_i, ":", start, "-", end, " ====")

  if (is.null(qtl_sources[[omics_type]])) {
    message("  -> No QTL source config for omics_type ", omics_type, "; skipping.")
    next
  }
  p_row <- omics_file_index[omics_file_index$omics_type == omics_type & omics_file_index$omics == omics_id]
  if (nrow(p_row) == 0) {
    message("  -> No QTL file for ", omics_type, ": ", omics_id, "; skipping.")
    next
  }

  pq <- read_saige_sumstats(p_row$file[1])
  pq_sub <- pq[chr == chr_i & pos >= start & pos <= end]
  if (nrow(pq_sub) < min_snps) {
    message("  -> Not enough QTL SNPs in region: ", nrow(pq_sub))
    next
  }

  ld_out_prefix <- file.path(temp_ld_dir, paste0("ld_", safe_region, "_chr", chr_i))
  ld_obj <- tryCatch(
    make_ld_matrix(
      snps = pq_sub$snp,
      chr = chr_i,
      start = start,
      end = end,
      out_prefix = ld_out_prefix,
      plink_bin = plink_cfg$bin,
      ref_dir = plink_cfg$ref_dir,
      ref_prefix = plink_cfg$ref_prefix %||% "chr",
      threads = plink_cfg$threads %||% 1,
      keep_files = plink_cfg$keep_temp_ld_files %||% FALSE
    ),
    error = function(e) {
      message("  -> PLINK LD failed for ", region_name, ": ", e$message)
      NULL
    }
  )
  if (is.null(ld_obj)) next

  gw_sub <- sumstats[chr == chr_i & pos >= start & pos <= end]
  if (nrow(gw_sub) == 0L) {
    message("  -> No GWAS SNPs in region.")
    next
  }

  hm <- harmonize_by_position(
    qtl = pq_sub,
    gwas = gw_sub,
    ld_mat = ld_obj$ld,
    snp_order = ld_obj$snps,
    min_snps = min_snps,
    drop_palindromic = drop_palindromic
  )
  if (is.null(hm)) {
    message("  -> Not enough harmonized QTL/GWAS SNPs.")
    next
  }

  d1 <- make_coloc_dataset(hm$d1, ld_mat = hm$ld, trait_type = "quant")
  d2 <- make_coloc_dataset(hm$d2, ld_mat = hm$ld, trait_type = gwas_type, case_proportion = gwas_case_proportion)

  s1 <- tryCatch(runsusie(d1), error = function(e) {
    message("    -> runsusie(QTL) failed: ", e$message)
    NULL
  })
  s2 <- tryCatch(runsusie(d2), error = function(e) {
    message("    -> runsusie(GWAS) failed: ", e$message)
    NULL
  })

  if (isTRUE(make_plots) && !is.null(s1) && !is.null(s2)) {
    plot_path <- file.path(outdir, paste0("plot_", safe_region, "_chr", chr_i, "_", start, ".png"))
    grDevices::png(plot_path, width = 800, height = 1000)
    old_par <- graphics::par(mfrow = c(2, 1))
    tryCatch(plot_dataset(d1, susie_obj = s1, main = paste0(omics_type, ": ", omics_id, " (", region_name, ")")),
             error = function(e) message("Error plotting QTL: ", e$message))
    tryCatch(plot_dataset(d2, susie_obj = s2, main = paste0("GWAS: ", trait, " (", region_name, ")")),
             error = function(e) message("Error plotting GWAS: ", e$message))
    graphics::par(old_par)
    grDevices::dev.off()
  }

  cr <- tryCatch(coloc.abf(d1, d2), error = function(e) {
    message("    -> coloc.abf failed: ", e$message)
    NULL
  })
  if (!is.null(cr)) {
    s <- cr$summary
    all_abf[[length(all_abf) + 1L]] <- data.table(
      method = "coloc.abf",
      omics_type = omics_type,
      omics = omics_id,
      cs = cs_id,
      region_name = region_name,
      chr = chr_i,
      start = start,
      end = end,
      gwas_trait = trait,
      gwas_type = gwas_type,
      nsnp = as.numeric(s["nsnps"]),
      PP.H0 = as.numeric(s["PP.H0.abf"]),
      PP.H1 = as.numeric(s["PP.H1.abf"]),
      PP.H2 = as.numeric(s["PP.H2.abf"]),
      PP.H3 = as.numeric(s["PP.H3.abf"]),
      PP.H4 = as.numeric(s["PP.H4.abf"])
    )
  }

  if (!is.null(s1) && !is.null(s2)) {
    sr <- tryCatch(coloc.susie(s1, s2), error = function(e) {
      message("    -> coloc.susie failed: ", e$message)
      NULL
    })
    if (!is.null(sr) && !is.null(sr$summary) && nrow(sr$summary) > 0) {
      s_df <- as.data.table(sr$summary)
      for (k in seq_len(nrow(s_df))) {
        curr <- s_df[k]
        id1 <- as.character(curr$idx1)
        id2 <- as.character(curr$idx2)
        all_susie[[length(all_susie) + 1L]] <- data.table(
          method = "coloc.susie",
          omics_type = omics_type,
          omics = omics_id,
          cs = cs_id,
          region_name = region_name,
          chr = chr_i,
          start = start,
          end = end,
          gwas_trait = trait,
          gwas_type = gwas_type,
          nsnp = as.numeric(curr$nsnps),
          PP.H0 = as.numeric(curr$PP.H0.abf),
          PP.H1 = as.numeric(curr$PP.H1.abf),
          PP.H2 = as.numeric(curr$PP.H2.abf),
          PP.H3 = as.numeric(curr$PP.H3.abf),
          PP.H4 = as.numeric(curr$PP.H4.abf),
          idx1 = id1,
          idx2 = id2,
          cs_snps_qtl = extract_cs_snps(s1, id1),
          cs_snps_gwas = extract_cs_snps(s2, id2)
        )
      }
    }
  }
}

abf_out <- file.path(outdir, paste0("coloc_abf_", sanitize_filename(trait), "_combined.tsv"))
susie_out <- file.path(outdir, paste0("coloc_susie_", sanitize_filename(trait), "_combined.tsv"))
combined_out <- file.path(outdir, paste0("coloc_", sanitize_filename(trait), "_combined.tsv"))

if (length(all_abf) > 0) {
  fwrite(rbindlist(all_abf, fill = TRUE), abf_out, sep = "\t")
  message("[DONE] Wrote ABF results: ", abf_out)
} else {
  message("[DONE] No ABF results generated.")
}

if (length(all_susie) > 0) {
  fwrite(rbindlist(all_susie, fill = TRUE), susie_out, sep = "\t")
  message("[DONE] Wrote SuSiE results: ", susie_out)
} else {
  message("[DONE] No SuSiE results generated.")
}

if (length(all_abf) + length(all_susie) > 0) {
  fwrite(rbindlist(c(all_abf, all_susie), fill = TRUE), combined_out, sep = "\t")
  message("[DONE] Wrote combined coloc results: ", combined_out)
}

write_session_info(outdir, "sessionInfo_run_coloc_gwas.txt")
message("Done.")
