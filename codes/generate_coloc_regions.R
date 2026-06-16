#!/usr/bin/env Rscript
# =============================================================================
# generate_coloc_regions.R
#
# Define colocalization regions from SAIGE QTL summary statistics.
# Paths and analysis parameters are read from config.R/config_template.R rather
# than being hard-coded in the script.
# =============================================================================

script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)) else getwd()
})
source(file.path(script_dir, "utils.R"))
require_packages(c("data.table", "GenomicRanges", "IRanges"))
library(data.table)
library(GenomicRanges)

cfg <- load_analysis_config(file.path(script_dir, "config_template.R"))
qtl_sources <- cfg_get(cfg, "qtl_sources", required = TRUE)
region_cfg <- cfg_get(cfg, "region_generation", required = TRUE)

p_threshold <- region_cfg$p_threshold %||% 5e-8
distance_for_lead <- region_cfg$distance_for_lead %||% 500000
flanking_window <- region_cfg$flanking_window %||% 500000
out_file <- region_cfg$out_file %||% file.path("results", "regions_with_info.csv")
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)

needed_cols <- c("MarkerID", "CHR", "POS", "AF_Allele2", "BETA", "SE", "p.value_gc")

load_coords <- function(source_name, source_cfg) {
  coord_file <- source_cfg$coord_file %||% NA_character_
  if (is.na(coord_file) || !nzchar(coord_file)) return(NULL)
  if (!file.exists(coord_file)) {
    message("[WARN] Coordinate file not found for ", source_name, ": ", coord_file,
            " -- cis/trans annotation will be NA.")
    return(NULL)
  }

  coord_cols <- source_cfg$coord_cols
  if (is.null(coord_cols)) stop("coord_cols must be specified when coord_file is provided for ", source_name)

  co <- fread(coord_file)
  require_columns(co, unname(coord_cols), context = paste0(source_name, " coordinate file"))
  co <- co[, unname(coord_cols), with = FALSE]
  setnames(co, c("id", "Chromosome", "Start", "End"))
  co[, Chromosome := normalize_chr(Chromosome)]
  co[, Start := as.numeric(Start)]
  co[, End := as.numeric(End)]
  co[, Cis_Start := pmax(1, Start - 1e6)]
  co[, Cis_End := End + 1e6]
  co
}

process_qtl_file <- function(file_path, omics_type, source_cfg, coords) {
  omics_id <- sub(source_cfg$id_strip %||% source_cfg$file_pattern, "", basename(file_path))
  has_coords <- !is.null(coords)
  feature_info <- if (has_coords) coords[id == omics_id] else NULL
  if (has_coords && nrow(feature_info) == 0) {
    message("[INFO] ", omics_type, ": ", omics_id, " not found in coordinate file; cis/trans = NA.")
    feature_info <- NULL
  }

  message("[RUN] ", omics_type, " : ", omics_id)

  header <- names(fread(file_path, nrows = 0))
  missing <- setdiff(needed_cols, header)
  if (length(missing) > 0) {
    message("[SKIP] ", omics_id, " missing required column(s): ", paste(missing, collapse = ", "))
    return(NULL)
  }

  dt <- tryCatch(
    fread(file_path, select = needed_cols),
    error = function(e) {
      message("[ERROR] fread failed for ", omics_id, ": ", e$message)
      NULL
    }
  )
  if (is.null(dt)) return(NULL)

  setnames(dt, "p.value_gc", "P")
  dt[, CHR := normalize_chr(CHR)]
  dt[, POS := as.numeric(POS)]
  dt[, P := as.numeric(P)]
  dt[, AF_Allele2 := as.numeric(AF_Allele2)]
  dt[, BETA := as.numeric(BETA)]
  dt[, SE := as.numeric(SE)]

  sig_snps <- dt[!is.na(P) & P < p_threshold & !is.na(CHR) & !is.na(POS)]
  if (nrow(sig_snps) == 0) {
    message("[SKIP] ", omics_id, " -- no significant SNPs.")
    return(NULL)
  }

  if (!is.null(feature_info)) {
    target_chr <- normalize_chr(feature_info$Chromosome[1])
    target_start <- feature_info$Start[1]
    sig_snps[, Dist_to_Feature := ifelse(CHR == target_chr, abs(POS - target_start), Inf)]
    sig_snps <- sig_snps[order(P, -AF_Allele2, Dist_to_Feature, POS)]
  } else {
    sig_snps[, Dist_to_Feature := NA_real_]
    sig_snps <- sig_snps[order(P, -AF_Allele2, POS)]
  }

  leads <- data.table()
  temp_snps <- copy(sig_snps)
  while (nrow(temp_snps) > 0) {
    lead <- temp_snps[1]
    leads <- rbindlist(list(leads, lead), use.names = TRUE, fill = TRUE)
    temp_snps <- temp_snps[!(CHR == lead$CHR & abs(POS - lead$POS) < distance_for_lead)]
  }
  if (nrow(leads) == 0) return(NULL)

  gr <- GRanges(
    seqnames = leads$CHR,
    ranges = IRanges(start = safe_start(leads$POS - flanking_window), end = leads$POS + flanking_window)
  )
  merged <- reduce(gr)
  regions <- as.data.table(as.data.frame(merged))
  setnames(regions, c("seqnames", "start", "end"), c("chr", "start", "end"))

  rbindlist(lapply(seq_len(nrow(regions)), function(i) {
    region_chr <- normalize_chr(regions$chr[i])
    region_start <- regions$start[i]
    region_end <- regions$end[i]

    snps_in_region <- sig_snps[CHR == region_chr & POS >= region_start & POS <= region_end]
    if (nrow(snps_in_region) == 0) return(NULL)

    if (!is.null(feature_info)) {
      best_snp <- snps_in_region[order(P, -AF_Allele2, Dist_to_Feature, POS)][1]
      is_cis <- any(region_chr == normalize_chr(feature_info$Chromosome) &
                      region_start <= feature_info$Cis_End &
                      region_end >= feature_info$Cis_Start)
      cis_trans <- ifelse(is_cis, "cis", "trans")
    } else {
      best_snp <- snps_in_region[order(P, -AF_Allele2, POS)][1]
      cis_trans <- NA_character_
    }

    data.table(
      omics_type = omics_type,
      omics = omics_id,
      chr = region_chr,
      start = region_start,
      end = region_end,
      lead_marker = best_snp$MarkerID,
      lead_pos = best_snp$POS,
      lead_maf = pmin(best_snp$AF_Allele2, 1 - best_snp$AF_Allele2),
      lead_beta = best_snp$BETA,
      lead_se = best_snp$SE,
      lead_p = best_snp$P,
      cis_trans = cis_trans
    )
  }), use.names = TRUE, fill = TRUE)
}

all_regions <- list()
for (omics_type in names(qtl_sources)) {
  source_cfg <- qtl_sources[[omics_type]]
  message("\n##### Omics: ", omics_type, " #####")
  qtl_index <- list_qtl_files(source_cfg, omics_type)
  message("[INFO] files found: ", nrow(qtl_index))
  if (nrow(qtl_index) == 0) next

  coords <- load_coords(omics_type, source_cfg)
  for (file_path in qtl_index$file) {
    res <- process_qtl_file(file_path, omics_type, source_cfg, coords)
    if (!is.null(res) && nrow(res) > 0) all_regions[[length(all_regions) + 1L]] <- res
  }
}

if (length(all_regions) == 0) {
  stop("No regions generated. Check input paths, p-value threshold, and required columns.")
}

final_regions <- rbindlist(all_regions, use.names = TRUE, fill = TRUE)
setorder(final_regions, omics_type, omics, chr, start, lead_p)
final_regions[, region_id := seq_len(.N), by = .(omics_type, omics)]
final_regions[, region_name := paste0(sanitize_filename(omics), "_R", region_id)]

final_regions <- final_regions[, .(
  omics_type, omics, region_id, region_name,
  chr, start, end,
  lead_marker, lead_pos, lead_maf, lead_beta, lead_se, lead_p,
  cis_trans
)]

fwrite(final_regions, out_file)
write_session_info(dirname(out_file), "sessionInfo_generate_coloc_regions.txt")
message("\n[DONE] Wrote: ", out_file)
message("[DONE] Number of regions: ", nrow(final_regions))
message("[DONE] By omics_type:")
print(final_regions[, .N, by = omics_type])
