# Pruned-instrument sensitivity analysis: variants with pairwise r2 < 0.10 in 1000 Genomes phase 3 Europeans, keeping the variant with
# the smaller P value of each correlated pair. HMGCR: only rs12916 remains, so the Wald ratio from <label>_singlesnp.csv is reported.
# ACE: 12 of 14 variants remain (rs4968771 and rs28656895 removed); IVW, weighted median, MR-Egger, Cochran's Q, leave-one-out and MR-PRESSO are repeated.
# Usage: Rscript 03_run_pruned_instruments.R <harmonised_csv> <out_dir> <drop: comma-separated rsids>
suppressMessages({library(data.table); library(TwoSampleMR); library(MRPRESSO)})
set.seed(2024)
a <- commandArgs(trailingOnly = TRUE); h <- fread(a[1]); OUT <- paste0(a[2], "/"); drop <- strsplit(a[3], ",")[[1]]
d <- as.data.frame(h[!(rsid %in% drop)]); cat("SNPs kept:", length(unique(d$rsid)), "\n")
res <- mr(d, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")); het <- mr_heterogeneity(d); ple <- mr_pleiotropy_test(d); loo <- mr_leaveoneout(d)
pres <- rbindlist(lapply(split(d, d$outcome), function(x) {
  x <- x[x$mr_keep, ]
  r <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure", SdOutcome = "se.outcome", SdExposure = "se.exposure",
                 OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = x, NbDistribution = 2000, SignifThreshold = 0.05)
  m <- r$`Main MR results`; ol <- r$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
  data.table(outcome = x$outcome[1], presso_raw_b = m$`Causal Estimate`[1], presso_raw_p = m$`P-value`[1], presso_corr_b = m$`Causal Estimate`[2], presso_corr_p = m$`P-value`[2],
             presso_global_p = r$`MR-PRESSO results`$`Global Test`$Pvalue, presso_n_outliers = if (is.null(ol) || is.character(ol)) 0L else length(ol))
}))
for (o in c("res", "het", "ple", "loo", "pres")) fwrite(get(o), paste0(OUT, "pruned_", o, ".csv"))
print(res[, c("outcome", "method", "nsnp", "b", "se", "pval")]); print(pres)
