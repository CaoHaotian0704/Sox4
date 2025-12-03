library(Seurat)
library(DoubletFinder)
library(dplyr)


## Pre-process Seurat object (standard) --------------------------------------------------------------------------------------
B16_TIL3_1 <- CreateSeuratObject(B16_TIL3_1_exp)
B16_TIL3_1 <- NormalizeData(B16_TIL3_1)
B16_TIL3_1 <- FindVariableFeatures(B16_TIL3_1, selection.method = "vst", nfeatures = 2000)
B16_TIL3_1 <- ScaleData(B16_TIL3_1)
B16_TIL3_1 <- RunPCA(B16_TIL3_1)
options(repr.plot.width=6, repr.plot.height=6)
ElbowPlot(B16_TIL3_1, reduction = 'pca',ndims = 50)
B16_TIL3_1 <- RunUMAP(B16_TIL3_1, dims = 1:10)

## Pre-process Seurat object (sctransform) -----------------------------------------------------------------------------------
B16_TIL3_1 <- CreateSeuratObject(kidney.data)
B16_TIL3_1 <- SCTransform(B16_TIL3_1)
B16_TIL3_1 <- RunPCA(B16_TIL3_1)
options(repr.plot.width=6, repr.plot.height=6)
ElbowPlot(B16_TIL3_1, reduction = 'pca',ndims = 50)
B16_TIL3_1 <- RunUMAP(B16_TIL3_1, dims = 1:10)

## pK Identification (no ground-truth) ---------------------------------------------------------------------------------------
sweep.res.list <- paramSweep_v3(B16_TIL3_1, PCs = 1:10, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric() #提取最佳pk值

## pK Identification (ground-truth) ------------------------------------------------------------------------------------------
sweep.res.list <- paramSweep_v3(B16_TIL3_1, PCs = 1:10, sct = FALSE)
gt.calls <- B16_TIL3_1@meta.data[rownames(sweep.res.list[[1]]), "GT"].   ## GT is a vector containing "Singlet" and "Doublet" calls recorded using sample multiplexing classification and/or in silico geneotyping results 
sweep.stats <- summarizeSweep(sweep.res.list, GT = TRUE, GT.calls = gt.calls)
bcmvn <- find.pK(sweep.stats)
pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric() #提取最佳pk值

DoubletRate = 0.075    # 直接查表，10000细胞对应的doublets rate是～7.6%
DoubletRate = ncol(B16_TIL3_1)*8*1e-6 #更通用，每1000个细胞双细胞率提高0.8%， 10X自己的说法
#估计同源双细胞比例，根据modelHomotypic()中的参数人为混合双细胞。这里是从seurat_clusters中来混双细胞 
homotypic.prop <- modelHomotypic(B16_TIL3_1$seurat_clusters) #最好提供celltype，而不是seurat_clusters。
# 计算双细胞比例
nExp_poi <- round(DoubletRate*ncol(B16_TIL3_1)) 
# 使用同源双细胞比例对计算的双细胞比例进行校正 
nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

B16_TIL3_1 <- doubletFinder_v3(B16_TIL3_1, PCs = 1:pcSelect, pN = 0.25, pK = pK_bcmvn, 
                          nExp = nExp_poi, reuse.pANN = F, sct = F)

## 使用确定好的参数鉴定doublets
B16_TIL3_1 <- doubletFinder_v3(B16_TIL3_1, PCs = 1:pcSelect, pN = 0.25, pK = pK_bcmvn, 
                          nExp = nExp_poi.adj, reuse.pANN = F, sct = F)

## 结果展示，分类结果在B16_TIL3_1@meta.data中
DimPlot(B16_TIL3_12, reduction = "umap", group.by = "DF.classifications_0.25_0.3_171")





#########思路：：去掉低质量细胞，且由于同源双细胞无法完全界定同源的定义，因此考虑流程如下：
seu_obj <- CreateSeuratObject(seu_obj_exp, min.cells = 3, min.features = 200)####双细胞的质量应该是好的
seu_obj <- NormalizeData(seu_obj)
seu_obj <- FindVariableFeatures(seu_obj, selection.method = "vst", nfeatures = 2000)
seu_obj <- ScaleData(seu_obj)
seu_obj <- RunPCA(seu_obj)

options(repr.plot.width=6, repr.plot.height=6)
ElbowPlot(seu_obj, reduction = 'pca',ndims = 50)

seu_obj <- RunUMAP(seu_obj, dims = 1:PC_selected)

sweep.res.list <- paramSweep_v3(seu_obj, PCs = 1:PC_selected, sct = FALSE)
sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
bcmvn <- find.pK(sweep.stats)
pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric() #提取最佳pk值

DoubletRate = ncol(seu_obj)*8*1e-6 #更通用，每1000个细胞双细胞率提高0.8%
nExp_poi <- round(DoubletRate*ncol(seu_obj)) 

seu_obj <- doubletFinder_v3(seu_obj, PCs = 1:PC_selected, pN = 0.25, pK = pK_bcmvn, 
                          nExp = nExp_poi, reuse.pANN = F, sct = F)

DF.classifications_col <- grep('^DF.classifications', colnames(seu_obj@meta.data))
seu_obj_Singlet <-  seu_obj[ ,seu_obj@meta.data[, DF.classifications_col] == 'Singlet']                      

saveRDS(seu_obj_Singlet, file = 'seu_obj_Singlet.rds')