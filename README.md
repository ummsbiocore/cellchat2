CellChat2 is an open-source R toolkit for inferring, visualizing, and analyzing cell–cell communication networks from single-cell RNA-seq and spatial transcriptomics data. It features an expanded ligand–receptor database with functional annotations and comparative analysis capabilities across multiple biological conditions.

## Table of Contents
- [Features](#features)
- [Inputs](#inputs)
- [Outputs](#outputs)
- [Example Datasets](#example-datasets)

### Features

CellChat2;
* Systematically infers signaling interactions between cell populations using curated ligand–receptor pairs for both single-cell and spatially resolved transcriptomic datasets 
* Incorporates an enriched set of molecular interactions, including multimeric complexes and cofactors, with rich functional annotations to improve prediction accuracy 
* Employs social network analysis, pattern recognition, and manifold learning approaches to quantify communication strength, identify major signaling sources/targets, and compare networks across conditions 

Finally, two R shiny apps are generated with relevant plots in Rmarkdown format.

#### Key Use cases

* **Comparative Analysis Across Conditions:** Comparing inferred communication networks between different biological conditions (e.g., nonlesional vs. lesional skin) to identify conserved pathways, context-specific signaling, and major network rewiring.
* **Signaling Role Identification:** Applying network centrality metrics (e.g., in-degree, out-degree, betweenness) to predict dominant signal senders, receivers, mediators, and influencers within communication networks.


### Inputs
#### File inputs
**rds_file**
* Description: Two rds files (e.g., untreated vs treated) with processed Seurat object, including cell type annotations. Name of the file should be in the format of {sample_name}.rds. The files should be given as collection.
* Format: .rds
* Example File Path: /samples/ctrl.rds


#### Parameter inputs
**Organism**
* Organism the samples belong to.
* Available options are Human and Mouse

**Cell labels**
* Column name of the cell type annotations in the meta data.

**Ligand-receptor type**
* Subset CellChatDB databse by only including interactions of interest.
* To use all CellChatDB except for "Non-protein Signaling", select `except_nonprotein`, whereas to use all of CellChatDB, select `all`.

**Project expression data onto PPI network?**
* Use the function to project gene expression data onto protein-protein interaction (PPI) network. 
* A diffusion process is used to smooth genes’ expression values based on their neighbors’ defined in a high-confidence experimentally validated protein-protein network.
* This option is useful when analyzing single-cell data with shallow sequencing depth because the projection reduces the dropout effects of signaling genes, in particular for possible zero expression of subunits of ligands/receptors.

**Method**
* Method for calculating the average gene expression per cell group.
* The number of inferred ligand-receptor pairs clearly depends on the method for calculating the average gene expression per cell group.

**Trim**
* The fraction (0 to 0.25) of observations to be trimmed from each end of x before the mean is computed.

**Min. number of cells**
* The minimum number of cells required in each cell group for cell-cell communication.

**Subset cell groups?**
* Subset to certain cell groups. Used in `aggregateNet()` function.
 

### Outputs
#### Published outputs
**single_sample_analysis**
* Description: Rmarkdown style R shiny app for cell-cell communication analysis for each sample.
* Format: .rds
* Example File Path: /single_sample_analysis/stim_cellchat.rds
* Visualization App: CellChat2-signalling
* Location: single_sample_analysis

**comparison_analysis_result**
* Description: Rmarkdown style R shiny app for comparison analysis of multiple samples.
* Format: .rds
* Example File Path: /report_input_files/stim_cellchat.rds
* Visualization App: CellChat2
* Location: comparison_analysis_result

### Example Datasets
Example 1. PBMCs from SeuratData package (originally from Kang et al, 2017)
Source: http://seurat.nygenome.org/src/contrib/ifnb.SeuratData_3.1.0.tar.gz
Dataset: https://www.viafoundry.com/test_data/cellchat2/stim.rds (stimulation)
https://www.viafoundry.com/test_data/cellchat2/ctrl.rds (control)
