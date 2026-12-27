"""Consistency and power check reported beside Table S24: for each of the 18 proteins, the pQTL effect observed at the lead
instrument variant rs12916 (aligned to the LDL-raising allele) versus the effect expected under the IVW estimate
(expected beta = IVW estimate in LDL-raising orientation x LDL effect of rs12916, 0.073 SD per allele; expected z = expected beta / pQTL SE).
Usage: python 04_expected_vs_observed_z.py <region_dir> <ivw_results_csv> <output_csv>
  ivw_results_csv: gene, IVW_b_drug (drug direction, i.e. per unit LDL lowering) - e.g. the IVW columns of Table S22."""
import sys, pandas as pd, numpy as np
R, IVW, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
ivw = pd.read_csv(IVW); B_LDL = 0.073; EA = 'C'   # rs12916: LDL-raising allele C, beta 0.073 (GLGC, Table S20)
rows = []
for _, r in ivw.iterrows():
    pq = pd.read_csv(f'{R}/{r.gene}_HMGCR_region.tsv', sep='\t')
    x = pq[pq.ID.str.startswith('5:74656539:')].iloc[0]
    b = x.BETA if x.ALLELE1 == EA else -x.BETA                   # align to the LDL-raising allele
    exp_b = -r.IVW_b_drug * B_LDL                                 # IVW in LDL-raising orientation x LDL effect
    rows.append(dict(gene=r.gene, IVW_drug=r.IVW_b_drug, obs_b_rs12916=b, obs_z=b / x.SE, exp_b=exp_b, exp_z=exp_b / x.SE, ratio=(b / x.SE) / (exp_b / x.SE)))
pd.DataFrame(rows).to_csv(OUT, index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))
