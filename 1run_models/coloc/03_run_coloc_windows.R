# Colocalization step 3 of 3 (sensitivity): coloc.abf in narrower windows around HMGCR (gene body hg19 chr5:74,632,154-74,657,929
# +/- 500, 250, 100 and 50 kb), to limit the number of independent LDL signals in play (Document S1, MR section).
# Usage: Rscript 03_run_coloc_windows.R <region_dir> <output_csv>
suppressMessages({library(data.table); library(coloc)})
args <- commandArgs(trailingOnly = TRUE); R <- paste0(args[1], "/"); OUTCSV <- args[2]
genes <- fread(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "input_lists", "statin_18_proteins_ukbppp_files.tsv"), header = FALSE)$V1
ldl <- fread(paste0(R, "LDL_GLGC_HMGCR_region.tsv")); ldl[, pos := as.integer(sub(".*:", "", SNP_hg19))][, A1 := toupper(A1)][, A2 := toupper(A2)]
setnames(ldl, c("beta", "se", "N", "Freq.A1.1000G.EUR", "P-value"), c("b_ldl", "se_ldl", "N_ldl", "eaf_ldl", "p_ldl"))
pal <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
out <- list()
for (w in c(500000, 250000, 100000, 50000)) for (g in genes) {
  pq <- fread(paste0(R, g, "_HMGCR_region.tsv")); pq[, pos := as.integer(sub("^5:([0-9]+):.*", "\\1", ID))]
  setnames(pq, c("ALLELE1", "ALLELE0", "A1FREQ", "BETA", "SE", "N", "LOG10P"), c("ea_pq", "oa_pq", "eaf_pq", "b_pq", "se_pq", "N_pq", "log10p_pq"))
  m <- merge(ldl, pq[, .(pos, ea_pq, oa_pq, eaf_pq, b_pq, se_pq, N_pq, log10p_pq)], by = "pos")
  m <- m[pos >= 74632154 - w & pos <= 74657929 + w]
  same <- m$A1 == m$ea_pq & m$A2 == m$oa_pq; flip <- m$A1 == m$oa_pq & m$A2 == m$ea_pq; m <- m[same | flip]; m[flip[same | flip], b_pq := -b_pq]
  m <- m[!pal(A1, A2)][!duplicated(pos)]; maf <- pmin(m$eaf_ldl, 1 - m$eaf_ldl); ok <- maf > 0.01 & maf < 0.99 & !is.na(maf); m <- m[ok]; maf <- maf[ok]
  if (nrow(m) < 20) next
  d1 <- list(beta = m$b_ldl, varbeta = m$se_ldl^2, N = m$N_ldl, MAF = maf, type = "quant", snp = m$rsid)
  d2 <- list(beta = m$b_pq, varbeta = m$se_pq^2, N = m$N_pq, MAF = maf, type = "quant", sdY = 1, snp = m$rsid)
  s <- suppressMessages(coloc.abf(d1, d2))$summary
  out[[length(out) + 1]] <- data.table(gene = g, window_kb = w / 1000, nsnp = nrow(m), pq_lead_p = 10^-max(m$log10p_pq), H1 = s["PP.H1.abf"], H3 = s["PP.H3.abf"], H4 = s["PP.H4.abf"])
}
o <- rbindlist(out); fwrite(o, OUTCSV); print(o[H4 > 0.8, .(gene, window_kb, nsnp, H4 = round(H4, 3), H3 = round(H3, 3))])
