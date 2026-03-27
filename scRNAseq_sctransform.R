#Load libraries
library(Seurat)
library(tidyverse)
library(ggplot2)
library(sctransform)
library(glmGamPoi)
library(vroom)

options(future.globals.maxSize = 16 * 1024^3)  # Set the limit to 16 GB (or any value you deem necessary)

#Dataset obtained from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112393

##sc-RNAseq
#sc_attr <- read.table("GSE112393_MergedAdultMouseST25_PerCellAttributes.txt", header = F, stringsAsFactors = F)
#colnames(sc_attr) <- c('#CellBarcode','Dataset','CellType','nGene','nUMI','%MT','%ChrX','%ChrY','%Autosome','GiniAll',
#                       'GiniNon0','GiniHVG','nReads','nUMIVsnGene','nReadsVsnUMI','%AllCells_sumL/all',
#                       '%AllCells_G1S/all','%AllCells_S/all','%AllCells_G2M/all','%AllCells_M/all','%AllCells_MG1/all',
#                       '%ActiveCyclingCells_sumL/all','%ActiveCyclingCells_G1S/sumL','%ActiveCyclingCells_S/sumL',
#                       '%ActiveCyclingCells_G2M/sumL','%ActiveCyclingCells_M/sumL','%ActiveCyclingCells_MG1/sum')

#scRNA <- vroom("GSE112393_MergedAdultMouseST25_DGE2.txt")
#scRNA.mat <- data.matrix(scRNA)
#rownames(scRNA.mat) <- scRNA$gene_symbol # Assuming the gene names are in the "Gene" column


#scRNA <- vroom("GSE112393_MergedAdultMouseST25_DGE2.txt")

#scRNA_transposed <- scRNA %>% 
#  column_to_rownames(var = "gene_symbol")
#scRNA.mat <- data.matrix(scRNA_transposed)

#normalized_data <- sctransform::vst(scRNA.mat)$y
#normalized_df <- as.data.frame(normalized_data)
#normalized_df$gene_symbol <- rownames(normalized_data)
#rownames(normalized_df) <- NULL
#normalized_df <- normalized_df %>%
#  select(gene_symbol, everything())

#write.table(normalized_df, "GSE112393_MergedAdultMouseST25_normalized.txt", sep="\t", quote=F, col.names=T, row.names = F)

#pbmc <- CreateSeuratObject(counts = scRNA.mat, project = "Mmus_testis")
# Read the per-cell attributes file into R
#counts <- read.delim("GSE112393_MergedAdultMouseST25_DGE.txt", header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
# Ensure row names are genes and column names are cell barcodes
#head(rownames(counts))  # Should show gene names
#head(colnames(counts))  # Should show cell barcodes

# Create Seurat object
#pbmc <- CreateSeuratObject(counts = counts)

#SaveSeuratRds(pbmc, file = "GSE112393_MergedAdultMouseST25_DGE.Rds")

pbmc <- readRDS(file = "GSE112393_MergedAdultMouseST25_DGE.Rds")

# Read the per-cell attributes file into R
cell_attributes <- read.delim("GSE112393_MergedAdultMouseST25_PerCellAttributes.txt", skip = 3, header = TRUE, sep = "\t")


# Set cell barcodes as row names in metadata
rownames(cell_attributes) <- cell_attributes$CellBarcode
# Subset metadata to include only cells present in the Seurat object
cell_attributes <- cell_attributes[colnames(pbmc), ]
# Add metadata
pbmc <- AddMetaData(pbmc, metadata = cell_attributes)

# Run SCTransform (replaces NormalizeData and ScaleData)
pbmc <- SCTransform(pbmc, vars.to.regress = "CellType", verbose = FALSE)

# Perform PCA
pbmc <- RunPCA(pbmc)

# Perform UMAP for visualization
pbmc <- RunUMAP(pbmc, dims = 1:20)

SaveSeuratRds(pbmc, file = "GSE112393_MergedAdultMouseST25_DGE_normalized.Rds")