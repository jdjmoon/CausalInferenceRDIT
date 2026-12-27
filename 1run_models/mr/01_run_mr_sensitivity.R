# Drug-target MR, main and sensitivity analyses (Tables S18, S19, S22, S23 and Figure S11).
# Reproduces the IVW and weighted-median estimates and adds per-SNP F-statistics, MR-Egger (slope and intercept), Cochran's Q,
# leave-one-out, single-SNP and MR-PRESSO. Seed 2024 fixes the weighted-median bootstrap and the MR-PRESSO simulations.
# Usage: Rscript 01_run_mr_sensitivity.R <exposure_file> <outcome_file> <label> <out_dir> <flip_for_drug: TRUE|FALSE> [protein1,protein2,...]
#   exposure_file: tab-separated instrument file. HMGCR: Statin_GWAS_0806.txt (chr rsid pos A1 A2 Freq.A1.1000G.EUR beta se P-value),
#                  the six GLGC 2013 variants of Carter et al. 2020 (Table S20). ACE: ACE_Paper_GWAS_4.txt (SNPs effect_allele other_allele
#                  eaf beta se p.value POS), the 14 ORIGIN serum ACE variants of Yarmolinsky et al. 2022 Table 1 (Table S21), oriented to the
#                  ACE-lowering allele (beta per effect allele in SD units of serum ACE).
#   outcome_file : UKB-PPP European pQTL look-up of the instrument positions, one row per SNP x protein, columns
#                  FILE (protein file name, gene first), FILE_Index, POS_19 (HMGCR) or POS (ACE), ALLELE1, ALLELE0, A1FREQ, BETA, SE, P.
#   flip_for_drug: TRUE for HMGCR (LDL-raising exposure, drug direction = -beta); FALSE for ACE (exposure already ACE-lowering).
#   proteins     : optional comma-separated list of outcome genes to keep (the 37 RDiT statin proteins; REN,ACE for ACE inhibitors).
# Environment used for the paper: R 4.3.2, TwoSampleMR 0.5.8, MRPRESSO 1.0 (sessionInfo_MR_coloc.txt). Author: Changhoon Kang.
suppressMessages({library(data.table); library(TwoSampleMR); library(MRPRESSO)})
set.seed(2024)
a <- commandArgs(trailingOnly = TRUE); exp_file <- a[1]; out_file <- a[2]; label <- a[3]; OUT <- paste0(a[4], "/"); flip <- as.logical(a[5])
keep <- if (length(a) >= 6) strsplit(a[6], ",")[[1]] else NULL; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cat("TwoSampleMR", as.character(packageVersion("TwoSampleMR")), " MRPRESSO", as.character(packageVersion("MRPRESSO")), " ", R.version.string, "\n")
raw <- fread(exp_file)
if ("rsid" %in% names(raw)) { cols <- list(snp = "pos", beta = "beta", se = "se", ea = "A1", oa = "A2", eaf = "Freq.A1.1000G.EUR", p = "P-value"); rs <- setNames(raw$rsid, as.character(raw$pos)); out_snp <- "POS_19"
} else { cols <- list(snp = "POS", beta = "beta", se = "se", ea = "effect_allele", oa = "other_allele", eaf = "eaf", p = "p.value"); rs <- setNames(raw$SNPs, as.character(raw$POS)); out_snp <- "POS" }
exp <- read_exposure_data(filename = exp_file, sep = "\t", snp_col = cols$snp, beta_col = cols$beta, se_col = cols$se, effect_allele_col = cols$ea,
                          other_allele_col = cols$oa, eaf_col = cols$eaf, pval_col = cols$p); exp$exposure <- label
inst <- data.table(SNP = exp$SNP, rsid = rs[as.character(exp$SNP)], EA = exp$effect_allele.exposure, OA = exp$other_allele.exposure, EAF = exp$eaf.exposure,
                   beta = exp$beta.exposure, se = exp$se.exposure, p = exp$pval.exposure)[, F_snp := (beta / se)^2]
fwrite(inst, paste0(OUT, label, "_instrument_F.csv")); print(inst)
prot <- fread(out_file); prot[, gene := sub("_.*", "", FILE)]; if (!is.null(keep)) prot <- prot[gene %in% keep]
tmpf <- tempfile(fileext = ".csv"); fwrite(prot, tmpf)
outc <- read_outcome_data(filename = tmpf, sep = ",", snp_col = out_snp, beta_col = "BETA", se_col = "SE", effect_allele_col = "ALLELE1", other_allele_col = "ALLELE0", eaf_col = "A1FREQ", phenotype_col = "FILE")
dat <- harmonise_data(exp, outc); dat$gene <- sub("_.*", "", dat$outcome); dat$rsid <- rs[as.character(dat$SNP)]
fwrite(as.data.table(dat), paste0(OUT, label, "_harmonised.csv"))                       # per-variant data (Table S31)
res <- mr(dat, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")); res$gene <- sub("_.*", "", res$outcome)
res$b_drug_direction <- if (flip) -res$b else res$b
het <- mr_heterogeneity(dat); ple <- mr_pleiotropy_test(dat); loo <- mr_leaveoneout(dat); sng <- mr_singlesnp(dat)
for (o in c("het", "ple", "loo", "sng")) assign(o, within(get(o), gene <- sub("_.*", "", outcome)))
fwrite(res, paste0(OUT, label, "_methods.csv")); fwrite(het, paste0(OUT, label, "_heterogeneity.csv")); fwrite(ple, paste0(OUT, label, "_egger_intercept.csv"))
fwrite(loo, paste0(OUT, label, "_leaveoneout.csv")); fwrite(sng, paste0(OUT, label, "_singlesnp.csv"))
pres <- rbindlist(lapply(split(dat, dat$outcome), function(d) {
  d <- d[d$mr_keep, ]; if (nrow(d) < 4) return(NULL)
  r <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure",
                          OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = d, NbDistribution = 2000, SignifThreshold = 0.05), error = function(e) NULL)
  if (is.null(r)) return(data.table(outcome = d$outcome[1], note = "mr_presso error"))
  m <- r$`Main MR results`; ol <- r$`MR-PRESSO results`$`Outlier Test`
  data.table(outcome = d$outcome[1], nsnp = nrow(d), raw_b = m$`Causal Estimate`[1], raw_se = m$Sd[1], raw_p = m$`P-value`[1],
             corrected_b = m$`Causal Estimate`[2], corrected_se = m$Sd[2], corrected_p = m$`P-value`[2],
             global_test_p = r$`MR-PRESSO results`$`Global Test`$Pvalue, n_outliers_p05 = if (is.data.frame(ol)) sum(ol$Pvalue < 0.05, na.rm = TRUE) else 0L)
}), fill = TRUE); pres$gene <- sub("_.*", "", pres$outcome); fwrite(pres, paste0(OUT, label, "_mrpresso.csv"))
# Benjamini-Hochberg over the outcomes, separately per method (the asterisks of Table S18)
res <- as.data.table(res)[, fdr := p.adjust(pval, "BH"), by = method]; fwrite(res, paste0(OUT, label, "_methods_fdr.csv")); cat("DONE\n")
