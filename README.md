<img width="1427" height="856" alt="image" src="https://github.com/user-attachments/assets/45023852-7874-464e-bd18-aa8658376fdb" /># rice_iron_zinc_biofortification_transcriptomics
comparative transcriptomics of iron and zinc transporters in two contrasting rice genotypes (Z=Zag-V9 and G= GS-74)
Rice Fe/Zn Biofortification Transcriptomics

Comparative RNA-seq analysis pipeline investigating the transcriptional basis of differential iron (Fe) and zinc (Zn) biofortification capacity in rice, contrasting a high-accumulating genotype (Zag-V9) against a low-accumulating genotype (GS-74) across developmental stages and tissues.

Overview

Iron and zinc deficiencies affect over 2 billion people worldwide, and rice — a dietary staple for more than 3.5 billion people — naturally accumulates low levels of these micronutrients in grain. This project analyzes the transcriptomic differences underlying contrasting biofortification capacity between two rice genotypes to identify candidate transporter genes and regulatory transcription factor networks that could inform breeding or engineering strategies.

Genotypes compared:

Zag-V9 (Z) — pigmented, high Fe/Zn (Fe: 20.53 ppm, Zn: 53.41 ppm)
GS-74 (G) — non-pigmented, low Fe/Zn (Fe: 13.4 ppm, Zn: 23.71 ppm)

Design: 3 developmental stages (vegetative, milking/grain filling, dough) × root, shoot, leaf, and panicle tissues, spanning 26 RNA-seq datasets.
Pipeline : FastQC → Trimmomatic → STAR → featureCounts → EdgeR → downstream analysis

Repository structure

This repository contains R scripts for the transcriptomic analysis pipeline, organized by genotype and analysis type:

- Transporter gene expression: iron_zinc_transporters_Z.R, iron_zinc_transporters_G.R, iron_zinc_analysis_Z_vs_G.R
- Transcription factor analysis: TFanalysis_UPgenes_Z.R, TFanalysis_DOWNgenes_Z.R, TFanalysis_UPgenes_G.R, TF_analysis_combined.R
- Comparative analysis: ZversusG.R
- Visualization: DEG Plots.R, Top DEGheatmap_Z.R, UpsetPlots_Z.R, UpsetPlots_G.R, PCA.R

See the table below for a full script-to-purpose mapping.
