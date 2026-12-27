# Colocalization step 2 of 3: coloc.abf (single causal variant) between GLGC LDL cholesterol and each of the 18 IVW-significant
# statin proteins (UKB-PPP European pQTL) in the HMGCR +/- 500 kb window. Produces Table S24.
# Usage: Rscript 02_run_coloc_hmgcr.R <region_dir> <output_csv>
#   region_dir : output of 01_extract_hmgcr_regions.sh
# Environment used for the paper: R 4.3.2, coloc 5.2.3, data.table 1.18.4 (see sessionInfo_MR_coloc.txt).
# Author: Changhoon Kang.
suppressMessages({library(data.table); library(coloc)})
args <- commandArgs(trailingOnly = TRUE); R <- paste0(args[1], "/"); OUTCSV <- args[2]
genes <- fread(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "input_lists", "statin_18_proteins_ukbppp_files.tsv"), header = FALSE)$V1
ldl <- fread(paste0(R, "LDL_GLGC_HMGCR_region.tsv"))
ldl[, pos := as.integer(sub(".*:", "", SNP_hg19))][, A1 := toupper(A1)][, A2 := toupper(A2)]
ldl <- ldl[!is.na(beta) & se > 0]
setnames(ldl, c("beta", "se", "N", "Freq.A1.1000G.EUR", "P-value"), c("b_ldl", "se_ldl", "N_ldl", "eaf_ldl", "p_ldl"))
pal <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")   # strand-ambiguous pairs
res <- list()
for (g in genes) {
  pq <- fread(paste0(R, g, "_HMGCR_region.tsv"))
  pq[, pos := as.integer(sub("^5:([0-9]+):.*", "\\1", ID))]
  setnames(pq, c("ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "N", "LOG10P"), c("ea_pq", "oa_pq", "eaf_pq", "b_pq", "se_pq", "N_pq", "log10p_pq"))
  m <- merge(ldl, pq[, .(pos, ea_pq, oa_pq, eaf_pq, b_pq, se_pq, N_pq, log10p_pq)], by = "pos")   # match on hg19 position
  same <- m$A1 == m$ea_pq & m$A2 == m$oa_pq; flip <- m$A1 == m$oa_pq & m$A2 == m$ea_pq        # match alleles, flip the pQTL sign if reversed
  m <- m[same | flip]; m[flip[same | flip], `:=`(b_pq = -b_pq, eaf_pq = 1 - eaf_pq)]
  m <- m[!pal(A1, A2)]                      # drop strand-ambiguous SNPs
  m <- m[!duplicated(pos)]
  maf <- pmin(m$eaf_ldl, 1 - m$eaf_ldl); ok <- maf > 0.01 & maf < 0.99 & !is.na(maf); m <- m[ok]; maf <- maf[ok]   # MAF > 1 %
  d1 <- list(beta = m$b_ldl, varbeta = m$se_ldl^2, N = m$N_ldl, MAF = maf, type = "quant", snp = m$rsid, position = m$pos)
  d2 <- list(beta = m$b_pq, varbeta = m$se_pq^2, N = m$N_pq, MAF = maf, type = "quant", sdY = 1, snp = m$rsid, position = m$pos)
  ab  <- coloc.abf(d1, d2)                  # default priors p1 = p2 = 1e-4, p12 = 1e-5
  ab2 <- coloc.abf(d1, d2, p12 = 1e-6)      # conservative prior on a shared causal variant
  top_ldl <- m[which.max(abs(b_ldl / se_ldl))]; top_pq <- m[which.max(log10p_pq)]
  res[[g]] <- data.table(gene = g, nsnp_shared = nrow(m), ldl_lead = top_ldl$rsid, ldl_lead_p = top_ldl$p_ldl, pq_lead = top_pq$rsid, pq_lead_p = 10^-top_pq$log10p_pq,
                         PP.H0 = ab$summary["PP.H0.abf"], PP.H1 = ab$summary["PP.H1.abf"], PP.H2 = ab$summary["PP.H2.abf"], PP.H3 = ab$summary["PP.H3.abf"], PP.H4 = ab$summary["PP.H4.abf"],
                         PP.H4_p12_1e6 = ab2$summary["PP.H4.abf"])
  cat(sprintf("%-8s shared=%4d  LDL lead %s (P %.1e)  protein lead %s (P %.1e)  H3=%.3f H4=%.3f  H4(p12=1e-6)=%.3f\n", g, nrow(m), top_ldl$rsid, top_ldl$p_ldl, top_pq$rsid, 10^-top_pq$log10p_pq,
              ab$summary["PP.H3.abf"], ab$summary["PP.H4.abf"], ab2$summary["PP.H4.abf"]))
}
out <- rbindlist(res); fwrite(out, OUTCSV); cat("written", OUTCSV, "\n")
# Interpretation used in Table S24: PP.H4 > 0.8 shared causal variant; PP.H3 > 0.8 distinct variants; protein lead P >= 1e-5 in the window = not evaluable.
