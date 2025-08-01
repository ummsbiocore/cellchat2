#!/usr/bin/env Rscript
library(CellChat)
library(Seurat)

args<-commandArgs(trailingOnly=TRUE)

obj <- args[[1]]
labels_col <- args[[2]]
db <- args[[3]]
subset_db <- args[[4]]
threads <- as.numeric(args[[5]])
smooth <- args[[6]]
cell_groups <- args[[7]]
cell_groups_sources <- args[[8]]
cell_groups_targets <- args[[9]]
trim <- args[[10]]
min_cells <- args[[11]]

trim <- ifelse(trim == "", NULL, as.numeric(trim))

CellChatDB <- ifelse (db == "human", "CellChatDB.human", "CellChatDB.mouse")
CellChatDB <- get(CellChatDB)

seurat_obj <- readRDS(obj)


data.input <- GetAssayData(seurat_obj, assay = 'RNA', layer = 'data') #normalized data matrix

labels_df <- seurat_obj[[labels_col]]
labels<-labels_df[[labels_col]]
names(labels)<-rownames(labels_df)

meta <- data.frame(labels = labels, row.names = names(labels))

#Idents(seurat_obj) <- labels_col
#data.input <- seurat_obj[["RNA"]]@data
#labels <- Seurat::Idents(seurat_obj)
#meta <- data.frame(labels = labels, row.names = names(labels))

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")

if (subset_db == "except_nonprotein") {
    CellChatDB.use <- subsetDB(CellChatDB)
} else if (subset_db == "all") {
    CellChatDB.use <- CellChatDB
} else {
    CellChatDB.use <- subsetDB(CellChatDB, search = subset_db)
}

cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat)

future::plan("multisession", workers = threads)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

if (smooth == "true") {
    cellchat <- smoothData(cellchat, adj = PPI.human)
    cellchat <- computeCommunProb(cellchat, type = "triMean", trim = trim, raw.use = FALSE)
} else {
    cellchat <- computeCommunProb(cellchat, type = "triMean", trim = trim, raw.use = TRUE)
}

cellchat <- filterCommunication(cellchat, min.cells = min_cells)

# Infer the cell-cell communication at a signalling pathway level
cellchat <- computeCommunProbPathway(cellchat)

if (cell_groups == "no"){
    cellchat <- aggregateNet(cellchat)
} else {
    sources_vec <- strsplit(cell_groups_sources, ",", fixed = TRUE)[[1]]
    targets_vec <- strsplit(cell_groups_targets, ",", fixed = TRUE)[[1]]
    cellchat <- aggregateNet(cellchat, sources.use = sources_vec, targets.use = targets_vec)
}

saveRDS(cellchat, file = "cellchat.rds")