# Causal Inference of Drug Effects on Metabolomics and Proteomics in UK Biobank

## Description
This repository contains the downstream analysis for the paper  "﻿Causal Inference of Drug Effects on Metabolomics and Proteomics in UK Biobank". 

## Content
The repository is organized into the following directories:
- [0data_processing](0data_processing): Scripts to aggregate covariates and processing omics biomarkers in the [UK Biobank](https://www.ukbiobank.ac.uk/) for use in different blood biomarkers.
  - [rdit_data_processing](0data_processing/1rdit_data_processing.py): Generates data for RDiT analysis.
  - [cross_sectional_association_data_processing](0data_processing/2cross_sectional_association_data_processing.R): Prepares data for cross-sectional association analysis.
  - [longitudinal_association_data_processing](0data_processing/3longitudinal_association_data_processing.R): Prepares data for longitudinal association analysis.
  - [rdit_data_intervention_processing](0data_processing/4rdit_data_intervention_processing.py): Prepares data for RDiT analysis of randomized interventions.
  - [prepare_dataset_liver_muscle_damage](0data_processing/5repare_dataset_liver_muscle_damage.ipynb): Prepares dataset for associations of statin-influenced proteins with liver and muscle damage.


- [1run_models](1run_models): Scripts to reproduce the analyses and evaluate the causal associations between the ATC Level 4 Prescription and each omics biomarker.
  - [rdit_analysis](1run_models/01rdit_analysis.py): Executes RDiT analysis.
  - [cross_sectional_association_analysis](1run_models/02cross_sectional_association_analysis.R): Executes cross-sectional association analysis.
  - [longitudinal_association_analysis](1run_models/03longitudinal_association_analysis.R): Runs longitudinal association analysis.
  - [run_intervention_analysis](1run_models/04run_intervention_analysis.py): Conducts random intervention analysis within RDiT.
  - [run_liver_muscle_damage_association](1run_models/05run_liver_muscle_damage_association.R): Runs associations of statin-influenced proteins with liver and muscle damage.
  - [rdit_power_analysis](1run_models/06rdit_power_analysis.py): Runs power analysis for the RDiT model.
  - [two_sample_MR_NMR_Metabolomics.R](1run_models/07two_sample_MR_NMR_Metabolomics.R): Conducts Mendelian Randomization (MR) analysis for NMR metabolites.
  - [two_sample_MR_Olink_Protein.R](1run_models/08two_sample_MR_Olink_Protein.R): Conducts MR analysis for proteins measured on the Olink platform.
  - [rdit_bandwidth_analysis](1run_models/09bandwidth_sensitivity.py): Runs bandwidth analysis of 0.5, 1, and 5 years for the RDiT model.
  - [rdit_donut_analysis](1run_models/10donut_analysis.py): Runs donut analysis for the RDiT model.
  - [run_enrichment_analysis](1run_models/11run_enrichment_analysis.R): Runs enrichGO and GSEA analysis.
  - [run_covariate_analysis](1run_models/12covariate_analysis.py): Runs covaraite continuity analysis.
  - [run_mr_analysis](1run_models/mr): Runs MR analysis.
  - [run_coloc_analysis](1run_models/coloc): Runs Coloc analysis.
  - [run_stratified_analysis](1run_models/13rdit_stratified_analysis.py): Runs stratified analysis for RDiT model.
  - The Regression Discontinuity in Time (RDiT) model applies [rdroubst package](https://github.com/rdpackages/rdrobust/tree/master).
  - The power analysis for the RDiT model utilizes [rdpower packge](https://rdpackages.github.io/rdpower/).
  - The Mendelian Randomization model uses [TwoSampleMR](https://mrcieu.github.io/TwoSampleMR/).
  
- [data](data): toy dataset created to run the models

- [result](result): Folder to save result from 1run_models

## Enviornment
- Python version: 3.12.12
- R version: 4.4.3
- R version: 4.3.2 (for separate MR and coloc analysis)

### Install environment
```
pip install -r requirements.txt
Rscript r_requirements.txt
```
