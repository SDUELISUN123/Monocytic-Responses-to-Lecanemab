# **Multi-omics profiling reveals an association between enhanced monocyte phagocytic signatures and lecanemab response in early Alzheimer’s disease**



Aidi Shan, Qingyuan Sun, Qingjie Lian et al.



## File correspondence

| Script                                          | Description                                                                                                                                                                                                            |
| ----------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `01_olink_paired_differential_analysis.R`       | Paired differential analysis of Olink NPX protein levels: baseline vs follow-up per protein, paired *t*-test + Cohen's *d*z, BH FDR, and CSV export.                                                                   |
| `02_lmm_lecanemab_regulated_proteins_and_rna.R` | Linear mixed models (lme4/lmerTest) on RNA and protein features; group × visit interaction with age, sex and a per-subject random intercept; BH-adjusted results.                                                      |
| `03_kegg_enrichment_analysis.R`                 | KEGG over-representation (clusterProfiler) for RNA, protein and LRARG gene lists, with Entrez mapping, optional backgrounds and pathway-size filters.                                                                  |
| `04_mendelian_randomization.R`                  | Two-sample MR workflow: instrument extraction, F-statistic filtering, exposure/outcome harmonisation, MR estimates, heterogeneity/pleiotropy tests, diagnostic plots and IVW-based filtering.                          |
| `05_seurat_pipeline.R`                          | QC, normalisation and DoubletFinder on 10X samples; sample merging and Harmony integration; first-pass annotation and per-lineage sub-clustering; final merge and marker dot plots.                                    |
| `06_cell_proportion_analysis_scrna_cohort.R`    | Longitudinal cell-composition analysis at months 0/3/6: stacked bars, paired box plots, exact paired Wilcoxon tests with BH option, cytotoxic-marker violin plots and group-level composition.                         |
| `07_differential_expression_analysis_scrna.R`   | Pseudobulk differential expression per cell type with batch in the model; supports edgeR LRT/QLF, limma trend/voom and DESeq2 LRT/Wald; volcano and DEG-count plots. Runs baseline vs month 6 and baseline vs month 3. |
| `08_cell_fraction_estimation_quantiseqr.R`      | quanTIseq immune-cell fraction estimation from bulk TPM, sample-name parsing, paired Wilcoxon V0 vs V1, paired box plots and baseline-referenced logFC time-course plots.                                              |
| `09_lrargs_score_calculation.R`                 | AUCell scoring of the LRARG / lecanemab-response gene set in single cells, added to Seurat metadata, with violin and feature plots by cell type.                                                                       |
| `10_phagocytosis_related_score_ssgsea.R`        | ssGSEA (GSVA) of immune/phagocytosis gene sets from a GMT file, paired Wilcoxon V0 vs V1, paired box plots and baseline-referenced logFC time-course plots.                                                            |
| `11_phagocytosis_related_score_aucell.R`        | Pseudobulk AUCell scores per patient/month/cell type from a GMT file, unpaired Wilcoxon tests across months, and annotated box plots.                                                                                  |
