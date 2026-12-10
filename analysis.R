library(Seurat)
library(stringr)
library(Rphenograph)
library(dplyr)
library(scCustomize)

FindPhenograph = function(object, k=30, cluster.name='pheno_clusters', reduction='pca'){
  mtx = object@reductions[[reduction]]@cell.embeddings
  pheno_out = Rphenograph(mtx, k=k)
  pheno_clusters = factor(membership(pheno_out[[2]]))
  names(pheno_clusters) = rownames(mtx)
  object@meta.data[cluster.name] = pheno_clusters
  return(object)
}

# GSE301075 ====
## first look ====
seu = readRDS("GSE301075_pnet_treated_toshare.rds")
str_subset(rownames(seu), "CD207")
FeaturePlot(seu, reduction = "umap", features = "CD207")

## process the samples ====
process_sample = function(path_prefix){
  mtx_file = paste0(path_prefix, 'matrix.mtx.gz')
  barcode_file = paste0(path_prefix, 'barcodes.tsv.gz')
  feature_file = paste0(path_prefix, 'features.tsv.gz')
  print(mtx_file)
  # GSM_id = str_extract(path_prefix, "GSM[0-9]{5,9}")
  GSM_id = basename(path_prefix)
  seurat_obj = Seurat::ReadMtx(mtx = mtx_file, cells = barcode_file, features = feature_file)|>
    CreateSeuratObject(project = GSM_id)

  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
  seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200& percent.mt <= 20)
  # seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
  # seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
  # all.genes <- rownames(seurat_obj)
  # seurat_obj <- ScaleData(seurat_obj, features = all.genes)
  return(seurat_obj)
}
matrix_files = list.files("data", pattern = "matrix.mtx.gz", full.names = T)
list_prefix_path = str_extract(matrix_files, ".*(?=matrix.mtx.gz)")
list_seu = lapply(list_prefix_path, process_sample)
saveRDS(list_seu, "data/list_seurat_obj.rds")

## integrate the samples ====
seurat_integration <- function(list_seurat){
  list_seurat = lapply(list_seurat, JoinLayers)
  # list_seurat = lapply(list_seurat, SCTransform)
  seu <- merge(list_seurat[[1]], list_seurat[2:length(list_seurat)], 
               project = "integrated_total")
  DefaultAssay(seu) <- 'RNA'
  seu[['RNA']] <- JoinLayers(seu[['RNA']])
  seu[['RNA']] <- split(seu[['RNA']], f = seu$orig.ident)
  
  seu <- NormalizeData(seu)
  seu <- FindVariableFeatures(seu)
  seu <- ScaleData(seu)
  seu <- RunPCA(seu)
  seu <- FindNeighbors(seu, dims = 1:30, reduction = "pca")
  # seu <- FindClusters(seu, resolution = 2, cluster.name = "unintegrated_clusters")
  seu <- IntegrateLayers(object = seu, method = CCAIntegration, 
                         orig.reduction = "pca", new.reduction = "cca",
                         k.weight=30, verbose = FALSE)
  seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
  seu <- FindNeighbors(seu, reduction = "cca",
                       dims = 1:50)
  seu <- FindClusters(seu, resolution = 1)
  seu <- RunUMAP(seu, dims = 1:50, 
                 reduction = "cca",
                 min.dist = 0.05)
  return(seu)
}
list_seu = readRDS("data/list_seurat_obj.rds")
seu = seurat_integration(list_seu)
seu = FindPhenograph(seu, reduction = "cca")

saveRDS(seu, "data/GSE301075.rds")
seu = readRDS("data/GSE301075.rds")

## check again for CD207 ====
DimPlot(seu, group.by = "pheno_clusters")
ggsave("img/GSE301075_umap_pheno_clusters.png", height = 5, width = 5)
DimPlot(seu, group.by = "orig.ident")
FeaturePlot(seu, reduction = "umap", features = "CD207", order = T)
ggsave("img/GSE301075_umap_CD207.png", height = 5, width = 5)
str_subset(rownames(seu), "CD11")

Plot_Density_Custom(seu, features = "CD207")
ggsave("img/GSE301075_umap_density_CD207.png", width = 5, height = 5)

# pl1 <- UMAPPlot(seu, combine = FALSE)
# pl1[[1]] & 
#   stat_density_2d(aes_string(x = "umap_1", y = "umap_2", fill = "after_stat(level)"), 
#                   linewidth = 0.2, geom = "density_2d_filled", 
#                   colour = "ivory", alpha = 0.4, n = 150, h = c(1.2, 1.2)) & 
#   # scale_fill_gradientn(colours = scale.col) & 
#   DarkTheme()



## save as seqgeq ====
signature_df = read.csv("data/20260317_Human_Signature_Genes_for_scRNAseq_data_Extraction(1).csv")
genes_to_export = signature_df$Vizgen_Gene
SG_Header <- read.table("Header_SeqGeq.txt",sep="\t",header=F,row.names=1,check.names = F)
SG_Header <- unname(SG_Header)
seu = readRDS("data/GSE301075.rds")
counts_matrix <- as.data.frame(seu[["RNA"]]$data[rownames(seu) %in% genes_to_export,])
umap = t(seu[["umap"]]@cell.embeddings)
pc=t(seu@reductions$cca@cell.embeddings)
clusters = seu$seurat_clusters
pheno = seu$pheno_clusters
total = rbind(counts_matrix,umap,pc, 
              "clusters" = clusters,
              "phenograph" = pheno)
write.table(SG_Header, file = "GSE301075.txt",sep="\t")
suppressWarnings(write.table(total, file = "GSE301075.txt",sep="\t",append=T))

# GSE304587 https://pubmed.ncbi.nlm.nih.gov/41673764/ ====
T255 = readRDS("GSE304587_T255_RNA.rds")
T255[["percent.mt"]] <- PercentageFeatureSet(T255, pattern = "^mt-")
T255 <- subset(T255, subset = nFeature_RNA > 200& percent.mt <= 20)
T255 <- NormalizeData(T255, normalization.method = "LogNormalize", scale.factor = 10000)
T255 <- FindVariableFeatures(T255, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(T255)
T255 <- ScaleData(T255, features = all.genes)
T255 <- RunPCA(T255)
T255 <- FindNeighbors(T255, reduction = "pca",
                     dims = 1:50)
T255 <- FindClusters(T255, resolution = 1)
T255 <- RunUMAP(T255, dims = 1:50, 
               reduction = "pca",
               min.dist = 0.05)
DimPlot(T255, reduction = "umap")
FeaturePlot(T255, features = "CD207", order = T)
ggsave("img/GSE304587_umap_CD207.png", height = 5, width = 5)
str_subset(rownames(T255), "CD207")
df = data.frame(CD207 = T255[['RNA']]$data["CD207",])
ggplot(df, aes(x=CD207))+
  geom_histogram(binwidth = 0.01)
T255$interest_cells = T255[['RNA']]$data["CD207",]>0.25
DimPlot(T255, cells.highlight = colnames(T255)[which(T255$interest_cells)], )+
  labs(title = "CD207 expressing cells hilighted")
ggsave("img/GSE304587_umap_hilight_CD207.png", height = 5, width = 5)

# GSE322943 en fait non ====
# seu = readxl::read_xlsx("GSE322943_UKHD-NCH-Breast-Cancer-Brain-Metastases-discovery-cohort_counts.xlsx")
# seu

# GSE278689 that looks cool with scRNA-seq and spatial and TCR-seq (neural invasion in PDAC) ====
seu = process_sample("GSE278689_sn_")
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(seu)
seu <- ScaleData(seu, features = all.genes)
seu <- RunPCA(seu)
seu <- FindNeighbors(seu, reduction = "pca",
                      dims = 1:50)
seu <- FindClusters(seu, resolution = 1)
seu <- RunUMAP(seu, dims = 1:50, 
                reduction = "pca",
                min.dist = 0.05)
metadata = read.csv("GSE278689_sn_metadata.csv")
all.equal(rownames(metadata), colnames(seu))
metadata = read.csv("GSE278689_sn_metadata.csv")%>%
  arrange(match(X, colnames(seu)))%>%
  tibble::column_to_rownames("X")
all.equal(rownames(metadata), colnames(seu))

seu$patients = metadata$patients
seu$tissue = metadata$tissue
seu$all_celltype = metadata$all_celltype
saveRDS(seu, "GSE278689.rds")
seu[['RNA']] <- split(seu[['RNA']], f = seu$orig.ident)
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)
seu <- FindNeighbors(seu, dims = 1:30, reduction = "pca")
seu <- IntegrateLayers(object = seu, method = CCAIntegration, 
                       orig.reduction = "pca", new.reduction = "cca",
                       k.weight=30, verbose = FALSE)
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
seu <- FindNeighbors(seu, reduction = "cca",
                     dims = 1:50)
seu <- FindClusters(seu, resolution = 1)
seu <- RunUMAP(seu, dims = 1:50, 
               reduction = "cca",
               min.dist = 0.05, reduction.name = "umap_cca")
seu = FindPhenograph(seu, reduction = "cca")
saveRDS(seu, "GSE278689.rds")

seu = readRDS("GSE278689.rds")

DimPlot(seu, group.by = "all_celltype", label = T, reduction = "umap_cca")
ggsave("img/GSE278689_umap_all_celltypes.png", height = 5, width = 7)
FeaturePlot(seu, features = "CD207", reduction = "umap_cca", order = T)
ggsave("img/GSE278689_umap_CD207.png", height = 5, width = 5)
Plot_Density_Custom(seu, features = "CD207", reduction = "umap_cca")
ggsave("img/GSE278689_umap_density_CD207.png", height = 5, width = 5)

## save as seqgeq ====
signature_df = read.csv("data/20260317_Human_Signature_Genes_for_scRNAseq_data_Extraction(1).csv")
genes_to_export = signature_df$Vizgen_Gene
SG_Header <- read.table("Header_SeqGeq.txt",sep="\t",header=F,row.names=1,check.names = F)
SG_Header <- unname(SG_Header)
seu = readRDS("GSE278689.rds")
counts_matrix <- as.data.frame(seu[["RNA"]]$data[rownames(seu) %in% genes_to_export,]) # 
umap = t(seu[["umap_cca"]]@cell.embeddings)
pc=t(seu@reductions$cca@cell.embeddings)
clusters = seu$pheno_clusters
pheno = seu$seurat_clusters
patients = seu$patients
patients = case_when(patients == "PA21" ~ 1,
                     patients == "PA24" ~ 2,
                     patients == "PA29" ~ 3,
                     patients == "PA40" ~ 4,
                     patients == "PA72" ~ 5,
                     patients == "PA85" ~ 6,
                     patients == "PA91" ~ 7,
                     patients == "PA98" ~ 8)
all_celltype = seu$all_celltype 
all_celltype = case_when(all_celltype == "Acinar" ~ 1,
                         all_celltype == "B" ~ 2,
                         all_celltype == "CAF" ~ 3,
                         all_celltype == "CD4T" ~ 4,
                         all_celltype == "CD8T" ~ 5,
                         all_celltype == "Ductal" ~ 6,
                         all_celltype == "Endocrine" ~ 7,
                         all_celltype == "Endothelial" ~ 8,
                         all_celltype == "Myeloid" ~ 9,
                         all_celltype == "NK" ~ 10,
                         all_celltype == "Plasma" ~ 11,
                         all_celltype == "Platelet" ~ 12,
                         all_celltype == "Schwann" ~ 13,
                         all_celltype == "Stellate" ~ 14)
total = rbind(counts_matrix,umap,pc, 
              "clusters" = clusters, "patients" = patients,
              "phenograph" = pheno, "tissue" = tissue, "all_celltype" = all_celltype)
write.table(SG_Header, file = "GSE278689.txt",sep="\t")
suppressWarnings(write.table(total, file = "GSE278689.txt",sep="\t",append=T))

## extract myeloids with csv ====
seu = readRDS("data/GSE278689.rds")
extract_cellids_from_SG = function(SG_file){
  SG_df = read.csv(SG_file, skip = 5, header = T)
  cellids = colnames(SG_df)[2:length(colnames(SG_df))]
  # SG replaces - with . we have to change it back
  cellids = str_replace_all(cellids, '\\.', '-')
  return(cellids)
}
cellids = extract_cellids_from_SG("data/GSE278689_MNP.csv")
# all cellids from csv file start by X for some reason
cellids = str_extract(cellids, "(?<=X).*")
sum(cellids %in% colnames(seu))
length(cellids) ; length(colnames(seu))
seu = subset(seu, cells = cellids)

## integrate to create new umap ====
seu[['RNA']] <- split(seu[['RNA']], f = seu$orig.ident)
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)
seu <- FindNeighbors(seu, dims = 1:30, reduction = "pca")
seu <- IntegrateLayers(object = seu, method = CCAIntegration, 
                       orig.reduction = "pca", new.reduction = "cca_mnp",
                       k.weight=100, verbose = FALSE)
seu[["RNA"]] <- JoinLayers(seu[["RNA"]])
seu <- FindNeighbors(seu, reduction = "cca_mnp",
                     dims = 1:50)
seu <- FindClusters(seu, resolution = 1, cluster.name = "seurat_clusters_mnp")
seu <- RunUMAP(seu, dims = 1:50, 
               reduction = "cca_mnp",
               min.dist = 0.1, reduction.name = "umap_cca_mnp")

seu = FindPhenograph(seu, cluster.name = "pheno_clusters_mnp", reduction = "cca_mnp")
DimPlot(seu, group.by = "seurat_clusters_mnp", reduction = "umap_cca_mnp")
DimPlot(seu, group.by = "pheno_clusters_mnp", reduction = "umap_cca_mnp")

saveRDS(seu, "data/GSE278689_MNP.rds")

## save as seqgeq mnp ====
# signature_df = read.csv("data/20260317_Human_Signature_Genes_for_scRNAseq_data_Extraction(1).csv")
# genes_to_export = signature_df$Vizgen_Gene
SG_Header <- read.table("data/Header_SeqGeq.txt",sep="\t",header=F,row.names=1,check.names = F)
SG_Header <- unname(SG_Header)
seu = readRDS("GSE278689_MNP.rds")
counts_matrix <- as.data.frame(seu[["RNA"]]$data) # [rownames(seu) %in% genes_to_export,]
umap = t(seu[["umap_cca_mnp"]]@cell.embeddings)
pc=t(seu@reductions$cca_mnp@cell.embeddings)
clusters = seu$pheno_clusters_mnp
pheno = seu$pheno_clusters_mnp
patients = seu$patients
patients = case_when(patients == "PA21" ~ 1,
                     patients == "PA24" ~ 2,
                     patients == "PA29" ~ 3,
                     patients == "PA40" ~ 4,
                     patients == "PA72" ~ 5,
                     patients == "PA85" ~ 6,
                     patients == "PA91" ~ 7,
                     patients == "PA98" ~ 8)
total = rbind(counts_matrix,umap,pc, 
              "clusters" = clusters, "patients" = patients,
              "phenograph" = pheno)
write.table(SG_Header, file = "data/GSE278689_mnp.txt",sep="\t")
suppressWarnings(write.table(total, file = "data/GSE278689_mnp.txt",sep="\t",append=T))
