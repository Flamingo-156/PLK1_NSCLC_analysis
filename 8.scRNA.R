####merge the scRNA-data####
rm(list=ls())
gc()
library(Seurat)
library(dplyr)
library(future)
library(future.apply)
library(dplyr)
library(msigdbr)
library(clusterProfiler)

#plan("multicore", workers = 5) ###set the compute core

#plan("multicore", workers = 6) ###set the compute core
#options(future.globals.maxSize = 60000 * 1024^2)
getwd()
setwd("H:/免疫分型加单细胞测序/1.all")

sce.mergeTEN<-readRDS(file="./epithsure.rds")
setwd("H:/免疫分型加单细胞测序/2.resolution0.6")


####integration with harmony####
library(devtools)
#install_github("immunogenomics/harmony")
library(harmony)
#gc()

sce.mergeTEN@meta.data[1:5,]

#相比于单个样本增加的步骤，细胞增殖状态影响分组
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
sce.mergeTEN <- CellCycleScoring(sce.mergeTEN, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
sce.mergeTEN@meta.data[1:5,]

sce.mergeTEN<-NormalizeData(sce.mergeTEN,verbose = T) 
sce.mergeTEN<-FindVariableFeatures(sce.mergeTEN,selection.method = "vst", nfeatures = 2000)
sce.mergeTEN<-ScaleData(sce.mergeTEN,vars.to.regress = c("percent.mt","S.Score","G2M.Score"),verbose = FALSE)
sce.mergeTEN<-RunPCA(sce.mergeTEN,verbose = T,npcs = 50)
ElbowPlot(sce.mergeTEN,ndims = 50)
p1 <- DimPlot(object = sce.mergeTEN, reduction = "pca", pt.size = .1, group.by = "orig.ident",raster=FALSE)
p2 <- VlnPlot(object = sce.mergeTEN, features = "PC_1", group.by = "orig.ident", pt.size = .1,raster=FALSE)
CombinePlots(plots=list(p1,p2))
#应用Harmony包进行批次矫正
sce.mergeTEN<-RunHarmony(sce.mergeTEN,group.by.vars = c("orig.ident"), plot_convergence = TRUE)

harmony_embeddings <- Embeddings(sce.mergeTEN, 'harmony')
dim(harmony_embeddings)
p3 <- DimPlot(object = sce.mergeTEN, reduction = "harmony", pt.size = .1, group.by = "orig.ident",raster=FALSE)
p4 <- VlnPlot(object = sce.mergeTEN, features = "harmony_1", group.by = "orig.ident", pt.size = .1,raster=FALSE)
CombinePlots(plots=list(p3,p4))

p1+p3
save.image(file="./SCE_TEN1.RData")###保存镜像
#load(file="./SCE_TEN1.RData")

sce.mergeTEN <- sce.mergeTEN %>% 
  RunUMAP(reduction = "harmony", dims = 1:50) %>% 
  RunTSNE(reduction = "harmony", dims = 1:50) 
 

sce.mergeTEN<- FindNeighbors(sce.mergeTEN,reduction = "harmony", dims = 1:50)

save.image(file="./SCE_TEN2.RData")###保存镜像
#load(file="./SCE_TEN2.RData")

#resolution = 0.6尽量分群多一些
sce.mergeTEN<-FindClusters(sce.mergeTEN,resolution = 0.6)

table(Idents(sce.mergeTEN))
#Idents(sce_inter)<-sce_inter$seurat_clusters
sce.mergeTEN@meta.data[1:5,]
p1<-DimPlot(sce.mergeTEN,reduction = "tsne",label = T,raster=FALSE)
p1
DimPlot(sce.mergeTEN,reduction = "umap",label = T,raster=FALSE)
DimPlot(sce.mergeTEN,reduction = "tsne",label = T,split.by = "tissue_type",raster=FALSE)
DimPlot(sce.mergeTEN,reduction = "umap",label = T,split.by = "tissue_type",raster=FALSE)

#table(sce.mergeTEN@meta.data$cell_cluster)

#sce.mergeTEN@meta.data[1:5,]
#p2<-DimPlot(sce.mergeTEN,reduction = "tsne",group.by = "cell_cluster",label = T)
#p2
#DimPlot(sce.mergeTEN,reduction = "tsne",group.by = "cell_cluster",label = T)


#DimPlot(sce.mergeTEN,group.by = "cell_cluster",reduction = "tsne",label = T)


#table(Idents(sce.mergeTEN),sce.mergeTEN$cell_cluster)
#DimPlot(sce.mergeTEN,reduction = "tsne",label = T)

sce.mergeTEN.markers <- FindAllMarkers(sce.mergeTEN, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(sce.mergeTEN.markers,"H:/免疫分型加单细胞测序/2.resolution0.6/sce.mergeTEN.markers.csv")

