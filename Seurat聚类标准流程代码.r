library(SCopeLoomR)
library(Seurat)
library(ggplot2)
library(Matrix)
library(harmony)
library(plyr)
library(future)
library(pheatmap)
library(patchwork)


color_used <- c('#E5D2DD', '#53A85F', '#F1BB72',  '#D6E7A3', '#57C3F3', '#476D87',
'#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
'#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
'#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
'#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963','#F3B1A0',
'#968175',"#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4"
)

Idents_proj <- function(
    obj1, 
    obj2
){
    new_identity <- rbind(data.frame(b = as.character(Idents(obj1)), row.names = names(Idents(obj1))),
                    data.frame(b = as.character(Idents(obj2)), 
                    row.names = names(Idents(obj2)))[setdiff(colnames(obj2), colnames(obj1)),,drop=F])
    obj2 <- AddMetaData(obj2, metadata = new_identity, col.name ='new_identity')            
    Idents(obj2) <- obj2$new_identity
    return(obj2)
}

source('/data1/02.private/dengyj/analysis/mycode/plot_helper.r')


####标准流程示例代码，不含双细胞去除


###基本质控
Bcell[["percent.mt"]] <- PercentageFeatureSet(Bcell, pattern = "MT-")

options(repr.plot.width=6, repr.plot.height=6)
ggplot(Bcell[[]], aes(nCount_RNA, nFeature_RNA))+
geom_point()

options(repr.plot.width=6, repr.plot.height=6)
ggplot(Bcell[[]], aes(nCount_RNA, percent.mt))+
geom_point()+
geom_hline(yintercept = 10, color = 'red', linetype = 'dashed')

###质控
#Bcell <- Bcell[, Bcell$percent.mt < 10 & Bcell$nFeature_RNA < 5000 & Bcell$nCount_RNA < 50000]

Bcell <- NormalizeData(Bcell, verbose = F)
Bcell <- FindVariableFeatures(Bcell, selection.method = "vst", nfeatures = 2000, verbose = F)
Bcell <- ScaleData(Bcell, verbose = F)
Bcell <- RunPCA(Bcell, npcs = 50, verbose = FALSE)
###矫正批次效应
Bcell <- RunHarmony(Bcell, 'batch')

options(repr.plot.width=6, repr.plot.height=6)
ElbowPlot(Bcell, ndims = 50, reduction = 'harmony')

Bcell <- RunUMAP(Bcell, reduction = "harmony", dims = 1:10, verbose  = F)

###先看批次和细胞周期
options(repr.plot.width=16, repr.plot.height=8)
DimPlot(Bcell, group.by = 'batch', raster=FALSE)
options(repr.plot.width=8, repr.plot.height=8)
DimPlot(Bcell, group.by = 'Phase', raster=FALSE)

###看基本质控如何,有低质量群则需要去除
options(repr.plot.width=16, repr.plot.height=16)
FeaturePlot(Bcell, features =c ('nCount_RNA', 'nFeature_RNA', 'percent.mt'), 
            cols = c('lightgrey', 'red'), raster=FALSE)

####点亮多个谱系寻找双细胞,有则需要去除
options(repr.plot.width=16, repr.plot.height=16)
FeaturePlot(Bcell, features =c ('CD3E', 'CD3D', 'CD3G', 'MS4A1', 'NCR1', 'HBB', 'PPBP'), 
            cols = c('lightgrey', 'red'), raster=FALSE)
options(repr.plot.width=12, repr.plot.height=12)
FeaturePlot(Bcell, features =c ('S100A9','SPI1','VCAN','CD14'), 
            cols = c('lightgrey', 'red'), raster=FALSE)&
theme(plot.title = element_text(size = 20))


Bcell <- FindNeighbors(Bcell, reduction = 'harmony', dims = 1:10, verbose = F)

###寻找不同分辨率的聚类结果
options(future.globals.maxSize = 10 * 1024^3)
plan('multicore', workers = 10)
Bcell <- FindClusters(Bcell, resolution = seq(0.2, 1, 0.05), verbose = F)
plan('sequential')
###输出不同分辨率的聚类结果
options(repr.plot.width=6, repr.plot.height=6)
for(i in seq(0.2, 1, 0.05)){
    res <- paste0('RNA_snn_res.', i)
    p <- DimPlot(Bcell, reduction = 'umap',label = T, label.size = 20/.pt, raster = F,
                 group.by = res)+
    scale_color_manual(values = color_used)

    print(p)
    print(res)
}

#对亚群画热图
Idents(Bcell) <- Bcell$`RNA_snn_res.0.25`
options(future.globals.maxSize = 10 * 1024^3)
plan('multicore', workers = 10)
Bcell_markers <- FindAllMarkers(Bcell, pseudocount.use = 0, logfc.threshold = log2(1.5))
plan('sequential')
saveRDS(Bcell_markers, file = 'Bcell_markers.rds')
openxlsx::write.xlsx(Bcell_markers, file = 'Bcell_markers.xlsx')

DefaultAssay(Bcell) <- 'RNA'

features <- unique(Bcell_markers[Bcell_markers$avg_log2FC > log2(1.5) & 
                                                    Bcell_markers$p_val_adj < 0.05 &
                                                    Bcell_markers$pct.1 > 0.2, 'gene'])
Bcell <- ScaleData(Bcell, features = features)
plot_matrix <- as.matrix(Bcell$RNA@scale.data[features, ])
plot_matrix <- plot_matrix[, colnames(Bcell)[order(match(Idents(Bcell),levels(Bcell)))]]
plot_matrix[plot_matrix >= 1] <- 1
plot_matrix[plot_matrix <= -1] <- -1
annotation_col <- data.frame(Identity = Idents(Bcell))[colnames(plot_matrix), ,drop = F]
tmp_color_used <- color_used[1:nlevels(Bcell)]
names(tmp_color_used) <- levels(Bcell)
ann_colors <- list(Identity = tmp_color_used)
options(repr.plot.width=10, repr.plot.height=10)
p <- pheatmap(plot_matrix, cluster_rows = F, cluster_cols = F, show_rownames = F, 
              color = color_heatmap <- colorRampPalette(c("#FF00FF","#000000","#FFFF00"))(50),
              show_colnames= F, annotation_col = annotation_col,annotation_colors = ann_colors)

##对亚群画点亮图
options(repr.plot.width=16, repr.plot.height=16)
for(i in unique(Bcell_markers$cluster)){
    genes <- Bcell_markers[Bcell_markers$cluster == i & 
                                   Bcell_markers$avg_log2FC > log2(1.5) &
                          Bcell_markers$p_val_adj < 0.05, 'gene'][1:16]
    genes <- genes[!is.na(genes)]
    if(length(genes) > 0){
        p <- FeaturePlot(Bcell, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,
                features = genes)
        print(p)
        print(paste0('cluster: ', i)) 
    }
}   


##seurat亚群重命名
Bcell$Identity <- as.character(Bcell$`RNA_snn_res.0.25`)
Bcell$Identity[Bcell$Identity %in% c('0','1', '3','7')]<- 'Bcell_PAVRB'
Bcell$Identity[Bcell$Identity %in% c('4')]<- 'Bcell_MEG3'
Bcell$Identity[Bcell$Identity %in% c('2')]<- 'Bcell_CDKN1A'
Bcell$Identity[Bcell$Identity %in% c('5')]<- 'Bcell_PRDX4'
Bcell$Identity[Bcell$Identity %in% c('6')]<- 'Bcell_S100A9'
Idents(Bcell) <- Bcell$Identity
##亚群投射
##Bcell <- Idents_proj(Bcell_sub, Bcell)
options(repr.plot.width=8, repr.plot.height=6)
DimPlot(Bcell, reduction = 'umap',label = T, label.size = 20/.pt, raster = F)+
scale_color_manual(values = color_used)+
theme(legend.text = element_text(size = 20))+
guides(color = guide_legend(override.aes = list(size = 7)))


####对最终定义的亚群画热图
levels(Bcell) <- c('Bcell_MEG3', 'Bcell_CDKN1A', 'Bcell_PAVRB', 'Bcell_PRDX4', 'Bcell_S100A9')
options(future.globals.maxSize = 10 * 1024^3)
plan('multicore', workers = 10)
Bcell_markers_2 <- FindAllMarkers(Bcell, pseudocount.use = 0, logfc.threshold = log2(1.5))
plan('sequential')
saveRDS(Bcell_markers_2, file = 'Bcell_markers_2.rds')
openxlsx::write.xlsx(Bcell_markers_2, file = 'Bcell_markers_2.xlsx')

DefaultAssay(Bcell) <- 'RNA'
Bcell <- ScaleData(Bcell, features = rownames(Bcell))
features <- unique(Bcell_markers_2[Bcell_markers_2$avg_log2FC > log2(1.5) & 
                                                    Bcell_markers_2$p_val_adj < 0.05 &
                                                    Bcell_markers_2$pct.1 > 0.2, 'gene'])

plot_matrix <- as.matrix(Bcell$RNA@scale.data[features, ])
plot_matrix <- plot_matrix[, colnames(Bcell)[order(match(Idents(Bcell),levels(Bcell)))]]
plot_matrix[plot_matrix >= 1] <- 1
plot_matrix[plot_matrix <= -1] <- -1
annotation_col <- data.frame(Identity = Idents(Bcell))[colnames(plot_matrix), ,drop = F]
tmp_color_used <- color_used[1:nlevels(Bcell)]
names(tmp_color_used) <- levels(Bcell)
ann_colors <- list(Identity = tmp_color_used)
options(repr.plot.width=10, repr.plot.height=10)
p <- pheatmap(plot_matrix, cluster_rows = F, cluster_cols = F, show_rownames = F, 
              color = color_heatmap <- colorRampPalette(c("#FF00FF","#000000","#FFFF00"))(50),
              show_colnames= F, annotation_col = annotation_col,annotation_colors = ann_colors)


####对最终定义的亚群画点亮图
options(repr.plot.width=16, repr.plot.height=16)
for(i in unique(Bcell_markers_2$cluster)){
    genes <- Bcell_markers_2[Bcell_markers_2$cluster == i & 
                                   Bcell_markers_2$avg_log2FC > log2(1.5) &
                          Bcell_markers_2$p_val_adj < 0.05, 'gene'][1:16]
    genes <- genes[!is.na(genes)]
    if(length(genes) > 0){
        p <- FeaturePlot(Bcell, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,
                features = genes)
        print(p)
        print(paste0('cluster: ', i)) 
    }
}    
