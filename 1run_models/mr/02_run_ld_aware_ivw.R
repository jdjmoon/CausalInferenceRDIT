# Correlated-instrument IVW and MR-Egger (MendelianRandomization package, Burgess et al. 2017) for the drug-target MR,
# using the signed correlation (r) matrix of the instrument variants from 1000 Genomes phase 3 Europeans, aligned to the exposure effect alleles.
# Usage: Rscript 02_run_ld_aware_ivw.R <harmonised_csv> <plink_raw> <label> <out_dir> <flip_for_drug: TRUE|FALSE>
#   harmonised_csv: <label>_harmonised.csv from 01_run_mr_sensitivity.R (has rsid and effect_allele.exposure)
#   plink_raw     : genotype dosages of the instrument variants in the 1000 Genomes EUR samples, from
#                   plink --bfile <1000G_EUR> --extract <rsid list> --recode A --out <prefix>   (columns rsID_<countedAllele>)
#                   (the r matrices used for the paper are provided as ld_hmgcr.ld / ld_ace14.ld with their .snplist files)
# Environment: R 4.3.2, MendelianRandomization 0.10.0. Author: Changhoon Kang.
suppressMessages({library(data.table); library(MendelianRandomization)})
a <- commandArgs(trailingOnly = TRUE); harm <- fread(a[1]); rawfile <- a[2]; label <- a[3]; OUT <- paste0(a[4], "/"); flip <- as.logical(a[5])
cat("MendelianRandomization", as.character(packageVersion("MendelianRandomization")), "\n")
harm <- harm[mr_keep == TRUE]; ea <- setNames(harm$effect_allele.exposure, harm$rsid)[!duplicated(harm$rsid)]
g <- fread(rawfile); g <- g[, 7:ncol(g)]                                   # drop FID IID PAT MAT SEX PHENOTYPE
nm <- sub("_[ACGT]$", "", names(g)); counted <- sub(".*_", "", names(g))
for (j in seq_along(nm)) if (counted[j] != ea[nm[j]]) g[[j]] <- 2 - g[[j]]  # count the exposure effect allele
setnames(g, nm); R <- cor(as.matrix(g), use = "pairwise.complete.obs")       # signed r, aligned to the effect alleles
stopifnot(all(unique(harm$rsid) %in% rownames(R)))                           # every instrument variant must be in the reference panel
out <- rbindlist(lapply(split(harm, harm$outcome), function(d) {
  d <- d[order(match(rsid, rownames(R)))]; Rd <- R[d$rsid, d$rsid]
  inp <- mr_input(bx = d$beta.exposure, bxse = d$se.exposure, by = d$beta.outcome, byse = d$se.outcome, correlation = Rd, snps = d$rsid)
  ivw_c <- MendelianRandomization::mr_ivw(inp, model = "random", correl = TRUE)
  ivw_u <- MendelianRandomization::mr_ivw(mr_input(bx = d$beta.exposure, bxse = d$se.exposure, by = d$beta.outcome, byse = d$se.outcome), model = "random")
  eg_c <- tryCatch(MendelianRandomization::mr_egger(inp, correl = TRUE), error = function(e) NULL)
  s <- if (flip) -1 else 1
  data.table(gene = sub("_.*", "", d$outcome[1]), nsnp = nrow(d),
             IVW_b = s * ivw_u@Estimate, IVW_se = ivw_u@StdError, IVW_p = ivw_u@Pvalue,
             IVWcorr_b = s * ivw_c@Estimate, IVWcorr_se = ivw_c@StdError, IVWcorr_p = ivw_c@Pvalue, IVWcorr_Q_p = ivw_c@Heter.Stat[2],
             Eggercorr_b = if (is.null(eg_c)) NA else s * eg_c@Estimate, Eggercorr_se = if (is.null(eg_c)) NA else eg_c@StdError.Est,
             Eggercorr_p = if (is.null(eg_c)) NA else eg_c@Pvalue.Est, Eggercorr_int_p = if (is.null(eg_c)) NA else eg_c@Pvalue.Int)
}))
out[, IVWcorr_fdr := p.adjust(IVWcorr_p, "BH")]
fwrite(out, paste0(OUT, label, "_LDaware.csv")); fwrite(as.data.table(R, keep.rownames = "rsid"), paste0(OUT, label, "_LDmatrix_r.csv"))
cat("signed r matrix:\n"); print(round(R, 2)); print(out[, .(gene, nsnp, IVW_p = signif(IVW_p, 2), IVWcorr_b = round(IVWcorr_b, 3), IVWcorr_se = round(IVWcorr_se, 3), IVWcorr_p = signif(IVWcorr_p, 2), IVWcorr_fdr = signif(IVWcorr_fdr, 2))])
