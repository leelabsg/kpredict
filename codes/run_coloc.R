#!/usr/bin/env Rscript
# =============================================================================
# run_coloc.R
#
# Colocalization between an anchor QTL panel and one or more comparison QTL
# panels, for example pQTL versus targeted/NMR metabolite QTLs.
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
coloc_cfg <- cfg_get(cfg, "omics_coloc", required = TRUE)

regions_file <- coloc_cfg$regions_file %||% cfg$region_generation$out_file
outdir <- coloc_cfg$outdir %||% file.path("results", "coloc_pqtl_vs_mqtl")
min_snps <- coloc_cfg$min_snps %||% 5
drop_palindromic <- coloc_cfg$drop_palindromic %||% TRUE
write_per_region <- coloc_cfg$write_per_region %||% FALSE

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
temp_ld_dir <- file.path(outdir, "temp_ld_files")
dir.create(temp_ld_dir, showWarnings = FALSE, recursive = TRUE)

anchor_type <- coloc_cfg$anchor_omics_type %||% "pQTL"
compare_types <- coloc_cfg$compare_omics_types %||% "mQTL"

if (is.null(qtl_sources[[anchor_type]])) stop("No qtl_sources entry for anchor omics type: ", anchor_type)
missing_compare <- setdiff(compare_types, names(qtl_sources))
if (length(missing_compare) > 0) stop("No qtl_sources entry for comparison omics type(s): ", paste(missing_compare, collapse = ", "))

regions_all <- fread(regions_file)
require_columns(regions_all, c("omics_type", "omics", "region_id", "region_name", "chr", "start", "end"), context = regions_file)
regions_all[, chr := normalize_chr(chr)]
regions <- regions_all[omics_type == anchor_type]
if (!is.null(coloc_cfg$anchor_filter)) regions <- regions[omics %in% coloc_cfg$anchor_filter]
regions <- regions[, .(
  omics = omics,
  cs = region_id,
  region_name = region_name,
  chr = chr,
  start = safe_start(start),
  end = as.numeric(end),
  lead_marker = lead_marker
)]

message("Total anchor regions: ", nrow(regions))
if (nrow(regions) == 0) stop("No regions to process for anchor omics type: ", anchor_type)

anchor_index <- list_qtl_files(qtl_sources[[anchor_type]], anchor_type)
compare_index <- rbindlist(lapply(compare_types, function(ct) list_qtl_files(qtl_sources[[ct]], ct)), use.names = TRUE, fill = TRUE)

if (!is.null(coloc_cfg$compare_filter_ids)) {
  filter_ids <- coloc_cfg$compare_filter_ids
  if (length(filter_ids) == 1 && is.character(filter_ids) && file.exists(filter_ids)) {
    filter_dt <- fread(filter_ids)
    id_col <- intersect(c("omics", "metabolite", "id"), names(filter_dt))[1]
    if (is.na(id_col)) stop("compare_filter_ids file must contain one of: omics, metabolite, id")
    filter_ids <- unique(trimws(as.character(filter_dt[[id_col]])))
  } else {
    filter_ids <- unique(trimws(as.character(filter_ids)))
  }
  compare_index <- compare_index[omics %in% filter_ids]
}

message("Anchor files: ", nrow(anchor_index))
message("Comparison files: ", nrow(compare_index))
message("Matched anchor omics: ", sum(unique(regions$omics) %in% anchor_index$omics))

all_abf <- list()
all_susie <- list()

for (i in seq_len(nrow(regions))) {
  reg <- regions[i]
  omics_id <- reg$omics
  cs_id <- reg$cs
  region_name <- reg$region_name
  chr_i <- normalize_chr(reg$chr)
  start <- reg$start
  end <- reg$end
  safe_region <- sanitize_filename(region_name)

  message("\n==== [", i, "/", nrow(regions), "] ", region_name,
          " | ", anchor_type, ": ", omics_id,
          " | chr", chr_i, ":", start, "-", end, " ====")

  p_row <- anchor_index[omics == omics_id]
  if (nrow(p_row) == 0) {
    message("  -> No anchor QTL file for ", omics_id, "; skipping.")
    next
  }

  pq <- read_saige_sumstats(p_row$file[1])
  pq_sub <- pq[chr == chr_i & pos >= start & pos <= end]
  if (nrow(pq_sub) < min_snps) {
    message("  -> Not enough anchor SNPs in region: ", nrow(pq_sub))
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

  region_abf <- list()
  region_susie <- list()

  for (j in seq_len(nrow(compare_index))) {
    compare_type <- compare_index$omics_type[j]
    compare_id <- compare_index$omics[j]
    compare_file <- compare_index$file[j]

    mq <- read_saige_sumstats(compare_file)
    mq_sub <- mq[chr == chr_i & pos >= start & pos <= end]
    if (nrow(mq_sub) == 0L) next

    hm <- harmonize_by_snp(
      d1 = pq_sub,
      d2 = mq_sub,
      ld_mat = ld_obj$ld,
      snp_order = ld_obj$snps,
      min_snps = min_snps,
      drop_palindromic = drop_palindromic
    )
    if (is.null(hm)) next

    d1 <- make_coloc_dataset(hm$d1, ld_mat = hm$ld, trait_type = "quant")
    d2 <- make_coloc_dataset(hm$d2, ld_mat = hm$ld, trait_type = "quant")

    cr <- tryCatch(coloc.abf(d1, d2), error = function(e) {
      message("    -> coloc.abf failed for ", omics_id, " vs ", compare_id, ": ", e$message)
      NULL
    })
    if (!is.null(cr)) {
      s <- cr$summary
      row <- data.table(
        method = "coloc.abf",
        anchor_omics_type = anchor_type,
        anchor = omics_id,
        cs = cs_id,
        region_name = region_name,
        chr = chr_i,
        start = start,
        end = end,
        compare_omics_type = compare_type,
        compare = compare_id,
        nsnp = as.numeric(s["nsnps"]),
        PP.H0 = as.numeric(s["PP.H0.abf"]),
        PP.H1 = as.numeric(s["PP.H1.abf"]),
        PP.H2 = as.numeric(s["PP.H2.abf"]),
        PP.H3 = as.numeric(s["PP.H3.abf"]),
        PP.H4 = as.numeric(s["PP.H4.abf"])
      )
      region_abf[[length(region_abf) + 1L]] <- row
      all_abf[[length(all_abf) + 1L]] <- row
    }

    s1 <- tryCatch(runsusie(d1), error = function(e) {
      message("    -> runsusie(d1) failed for ", omics_id, " vs ", compare_id, ": ", e$message)
      NULL
    })
    if (is.null(s1)) next

    s2 <- tryCatch(runsusie(d2), error = function(e) {
      message("    -> runsusie(d2) failed for ", omics_id, " vs ", compare_id, ": ", e$message)
      NULL
    })
    if (is.null(s2)) next

    sr <- tryCatch(coloc.susie(s1, s2), error = function(e) {
      message("    -> coloc.susie failed for ", omics_id, " vs ", compare_id, ": ", e$message)
      NULL
    })
    if (is.null(sr) || is.null(sr$summary) || nrow(sr$summary) == 0) next

    s_df <- as.data.table(sr$summary)
    for (k in seq_len(nrow(s_df))) {
      curr <- s_df[k]
      id1 <- as.character(curr$idx1)
      id2 <- as.character(curr$idx2)
      row <- data.table(
        method = "coloc.susie",
        anchor_omics_type = anchor_type,
        anchor = omics_id,
        cs = cs_id,
        region_name = region_name,
        chr = chr_i,
        start = start,
        end = end,
        compare_omics_type = compare_type,
        compare = compare_id,
        nsnp = as.numeric(curr$nsnps),
        PP.H0 = as.numeric(curr$PP.H0.abf),
        PP.H1 = as.numeric(curr$PP.H1.abf),
        PP.H2 = as.numeric(curr$PP.H2.abf),
        PP.H3 = as.numeric(curr$PP.H3.abf),
        PP.H4 = as.numeric(curr$PP.H4.abf),
        idx1 = id1,
        idx2 = id2,
        cs_snps_d1 = extract_cs_snps(s1, id1),
        cs_snps_d2 = extract_cs_snps(s2, id2)
      )
      region_susie[[length(region_susie) + 1L]] <- row
      all_susie[[length(all_susie) + 1L]] <- row
    }
  }

  if (isTRUE(write_per_region)) {
    if (length(region_abf) > 0) {
      fwrite(rbindlist(region_abf, fill = TRUE),
             file.path(outdir, paste0("coloc_abf_", safe_region, "_chr", chr_i, ".tsv")), sep = "\t")
    }
    if (length(region_susie) > 0) {
      fwrite(rbindlist(region_susie, fill = TRUE),
             file.path(outdir, paste0("coloc_susie_", safe_region, "_chr", chr_i, ".tsv")), sep = "\t")
    }
  }

  message("   -> ABF hits processed: ", length(region_abf), "; SuSiE rows: ", length(region_susie))
}

abf_out <- file.path(outdir, "coloc_abf_combined.tsv")
susie_out <- file.path(outdir, "coloc_susie_combined.tsv")
combined_out <- file.path(outdir, "coloc_combined.tsv")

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

write_session_info(outdir, "sessionInfo_run_coloc.txt")
message("Done.")
