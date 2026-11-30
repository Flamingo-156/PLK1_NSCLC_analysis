# PLK1-Associated Bioinformatic Analyses in NSCLC

Analysis scripts for the bioinformatic analyses of PLK1 in NSCLC.

## Contents

| File                  | Analysis                               |
| --------------------- | -------------------------------------- |
| `1.estimate.R`        | ESTIMATE immune/stromal scoring        |
| `2.immCor.R`          | ESTIMATE–CIBERSORT correlation         |
| `3.cluster.R`         | ConsensusClusterPlus clustering        |
| `4.Diff.R`            | Immune infiltration across clusters    |
| `5.cox.R`             | Cox model input preparation            |
| `6.Validation.R`      | 7:3 internal validation (ROC + KM)     |
| `7.pregsea.R`         | GSEA .cls/.gct generation              |
| `8.scRNA.R`           | Seurat + Harmony scRNA-seq integration |

## Requirements

R (≥ 4.0) with packages: `estimate`, `corrplot`, `ConsensusClusterPlus`, `ggpubr`, `survival`, `survminer`, `pROC`, `caret`, `glmnet`, `tidyverse`, `Seurat`, `harmony`, `clusterProfiler`, and related dependencies.
