{
 "cells": [
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###加载的包：##########\n",
    "library(SCopeLoomR)\n",
    "library(Seurat)\n",
    "library(ggplot2)\n",
    "library(Matrix)\n",
    "library(harmony)\n",
    "library(plyr)\n",
    "library(future)\n",
    "library(pheatmap)\n",
    "library(patchwork)\n",
    "library(DoubletFinder)\n",
    "library(dplyr)\n",
    "library(stringr)\n",
    "# 加载包\n",
    "library(readxl)\n",
    "library(clusterProfiler)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#####拿到数据需要先看对象的表达矩阵（Count）是否为01值（整数值），还是有负值，如果不是,需要做出变化"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####读取并创建seurat对象\n",
    "\n",
    "iter_matrix<- Read10X(paste0(data_dir,\"/\",files[i],\"/filtered_feature_bc_matrix\"))\n",
    "    iter_object<- CreateSeuratObject(iter_matrix, project = files[i], min.cells = 3, min.features = 200)\n",
    "    iter_object<- RenameCells(iter_object, new.names = paste(colnames(iter_object),files[i], sep = '_'))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "##去掉双细胞后合并对象在进行质控标准化"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#########思路：：去掉低质量细胞，且由于同源双细胞无法完全界定同源的定义，因此考虑流程如下：\n",
    "seu_obj <- iter_list[[i]]  #CreateSeuratObject(seu_obj_exp, min.cells = 3, min.features = 200)####双细胞的质量应该是好的\n",
    "seu_obj <- NormalizeData(seu_obj)\n",
    "seu_obj <- FindVariableFeatures(seu_obj, selection.method = \"vst\", nfeatures = 2000) #使用\"dispersion\"方法（适用于原始计数，但注意该方法已不再推荐，但可以试试）\n",
    "seu_obj <- ScaleData(seu_obj)\n",
    "seu_obj <- RunPCA(seu_obj)\n",
    "\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "ElbowPlot(seu_obj, reduction = 'pca',ndims = 50)\n",
    "\n",
    "seu_obj <- RunUMAP(seu_obj, dims = 1:20)\n",
    "\n",
    "sweep.res.list <- paramSweep_v3(seu_obj, PCs = 1:20, sct = FALSE)\n",
    "sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)\n",
    "bcmvn <- find.pK(sweep.stats)\n",
    "pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric() #提取最佳pk值\n",
    "\n",
    "DoubletRate = ncol(seu_obj)*8*1e-6 #更通用，每1000个细胞双细胞率提高0.8%\n",
    "nExp_poi <- round(DoubletRate*ncol(seu_obj)) \n",
    "\n",
    "seu_obj <- doubletFinder_v3(seu_obj, PCs = 1:20, pN = 0.25, pK = pK_bcmvn, \n",
    "                          nExp = nExp_poi, reuse.pANN = F, sct = F)\n",
    "\n",
    "DF.classifications_col <- grep('^DF.classifications', colnames(seu_obj@meta.data))\n",
    "seu_obj_Singlet <-  seu_obj[ ,seu_obj@meta.data[, DF.classifications_col] == 'Singlet']"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####标准流程示例代码，不含双细胞去除\n",
    "\n",
    "###基本质控\n",
    "Tcell[[\"percent.mt\"]] <- PercentageFeatureSet(Tcell, pattern = \"mt-\") ####小鼠的红细胞改为mt，人类为MT\n",
    "\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "ggplot(Tcell[[]], aes(nCount_RNA, nFeature_RNA))+\n",
    "geom_point()\n",
    "\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "ggplot(Tcell[[]], aes(nCount_RNA, percent.mt))+\n",
    "geom_point()+\n",
    "geom_hline(yintercept = 10, color = 'red', linetype = 'dashed')\n",
    "\n",
    "###质控\n",
    "\n",
    "Tcell <- Tcell[, Tcell$percent.mt < 10 & Tcell$nFeature_RNA < 7000 & Tcell$nCount_RNA < 40000]\n",
    "\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####重新跑"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "##标准化1\n",
    "Tcell <- NormalizeData(Tcell, verbose = F)\n",
    "Tcell <- FindVariableFeatures(Tcell, selection.method = \"vst\", nfeatures = 2000, verbose = F)   ##寻找高变基因\n",
    "Tcell <- ScaleData(Tcell, verbose = F)\n",
    "Tcell <- RunPCA(Tcell, npcs = 50, verbose = FALSE)\n",
    "\n",
    "###矫正批次效应\n",
    "Tcell <- RunHarmony(Tcell, 'batch')"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###CCA矫正批次效应\n",
    "\n",
    "  seurat_list <- SplitObject(data, split.by = \"batch\")\n",
    "  \n",
    "  # 1. CCA方法\n",
    "  anchors_cca <- FindIntegrationAnchors(seurat_list, reduction = \"cca\")\n",
    "  integrated_cca <- IntegrateData(anchors_cca)\n",
    "  integrated_cca <- ScaleData(integrated_cca) %>% RunPCA() %>% RunUMAP(dims = 1:15)\n",
    "    # 2. RPCA方法\n",
    "  seurat_list_rpca <- lapply(seurat_list, function(x) {\n",
    "    x <- ScaleData(x) %>% RunPCA()\n",
    "  })\n",
    "  anchors_rpca <- FindIntegrationAnchors(seurat_list_rpca, reduction = \"rpca\")\n",
    "  integrated_rpca <- IntegrateData(anchors_rpca)\n",
    "  integrated_rpca <- ScaleData(integrated_rpca) %>% RunPCA() %>% RunUMAP(dims = 1:15)\n",
    "\n",
    "\n",
    "  p1 <- DimPlot(integrated_cca, group.by = \"batch\") + ggtitle(\"CCA\")\n",
    "  p2 <- DimPlot(integrated_rpca, group.by = \"batch\") + ggtitle(\"RPCA\") \n",
    "\n",
    "  options(repr.plot.height=8,repr.plot.width=8)\n",
    "p1\n",
    "\n",
    "  options(repr.plot.height=8,repr.plot.width=8)\n",
    "p2"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####CCA矫正批次效应后，得到的是矫正过后的矩阵，他把批次效应去掉了，但是有负值，因此在跑findmarkers函数（有负值的时候会影响）的时候需要改为RNA矩阵，来跑各个亚群的差异"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###标准化2\n",
    "Tcell <- NormalizeData(Tcell, verbose = F)  #消除细胞间测序深度（文库大小）的差异，使细胞之间的表达量具有可比性。\n",
    "Tcell <- FindVariableFeatures(Tcell, selection.method = \"vst\", nfeatures = 2000, verbose = F)   ##寻找高变基因\n",
    "Tcell <- ScaleData(Tcell, verbose = F,vars.to.regress = c(\"batch\")) #使得所有基因在分析中具有相同的权重，高表达基因可能有较高权重\n",
    "Tcell <- RunPCA(Tcell, npcs = 50, verbose = FALSE)\n",
    "\n",
    "\n",
    "##不需要跑harmony降维，但是方式不推荐，可能会使两种批次的不同细胞无法区别，"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###\n",
    "seurat包的批次矫正方法\n",
    "高纬度表达调整（CCA）——Seurat经典方法，数据集间差异较小\n",
    "RPCA (Seurat v4)——适合数据集大差异，比CCA强\n",
    "替换邻接图的 knn 构建方式（跨批平衡）——Scanpy 用户首选\n",
    "\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "cluster14 <- FindNeighbors(cluster14, reduction = 'pca', dims = 1:10, verbose = F)\n",
    "##UMAP降维成像\n",
    "Tcell <- RunUMAP(Tcell, reduction = \"harmony\", dims = 1:10, verbose  = F)\n",
    "\n",
    "##UMAP降维成像\n",
    "Tcell <- RunUMAP(Tcell, reduction = \"pca\", dims = 1:10, verbose  = F)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###看基本质控如何,有低质量群则需要去除\n",
    "options(repr.plot.width=16, repr.plot.height=16)\n",
    "FeaturePlot(Tcell, features =c ('nCount_RNA', 'nFeature_RNA','percent.mt'), \n",
    "            cols = c('lightgrey', 'red'), raster=FALSE)\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###颜色#####\n",
    "color_used <- c('#E5D2DD', '#53A85F', '#F1BB72',  '#D6E7A3', '#57C3F3', '#476D87',\n",
    "'#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',\n",
    "'#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',\n",
    "'#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',\n",
    "'#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963','#F3B1A0',\n",
    "'#968175',\"#FFE4B5\",\"#8A2BE2\",\"#228B22\",\"#E9967A\",\"#4682B4\"\n",
    ")"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#####双细胞判断######\n",
    "options(repr.plot.width=14, repr.plot.height=6)\n",
    "FeaturePlot(Tcell2, features =c(\"Gzmb\",\"Nkg7\"), split.by = \"position\",\n",
    "           cols = c('lightgrey', 'red'), raster=FALSE)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "血红细胞：Hba-a2,Rsad2,Oals2\n",
    "B cell : Iglc3,Iglc2,\n",
    "髓系细胞(myeloid)：Spi1，Mpeg1,Il7r,Ly6c1,Selenop\n",
    "GD  T cell(γδT cell):Tcrg-c2,Tcrg-c4,Cpa3,Gm16602\n",
    "DN(双阴细胞):Mpzl2,1500009L16Rik\n",
    "Dp cell:DP(P):Mki67,Hist1h2af,Hist1h3b,\n",
    "        DP(sig):Cd69,Ccr4,Rapsn\n",
    "        Dp(Q1):Insl5,Slc7a11\n",
    "        Dp(Q2):P2x1\n",
    "\n",
    "Immature Cd4 T cell: Itm2a,Cd40lg,Zbtb7b     Gm26771,Tesc\n",
    "Immature Cd8 T cell:                         Gm26771,Tesc\n",
    "\n",
    "Mature Cd4 T cell: S1pr1,Slfn1\n",
    "Mature Cd8 T cell:Dapl1,Gm43698,Fam1O1b\n",
    "Mature Cycling T cell : BC030867,Tesc\n",
    "\n",
    "Treg : Gpr83,Foxp3,Lad1,Slc22a2\n",
    "Nk T cell:Ncr1,Zbtb16,Klrb1a,Klra1,Nkg7,Cd7，不表达Cd3复合物相关基因\n",
    "\n",
    "\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####重要基因相关\n",
    "c('Klf2','S1pr1')) ##胸腺细胞迁出标志\n",
    "c('Ccr7','Ccr9','Tcf7','Sell')) ##Naive T Cell 标志\n",
    "Cd74:APC(抗原呈递细胞)\n",
    "Igfbp4：增值信号\n",
    "Cd8a,Cd8b1,Gzmb,Cd3e:细胞毒性T细胞\n",
    "\n",
    "Tscm(Tcf7,Sell)->Tcm(Tcf7,Ccr7)->\n",
    "               ->Tem(Cx3cr1,Gzmb)->Teff(Gzmb,Prf1)      #klrg1,Gzmk\n",
    "               ->Tex(Pdcd1,Havcr2,Tox,Entpd1):耗竭程序"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#####转录因子谱系\n",
    "Runx3,IL-7,Stat5 ->Cd8+ T cell\n",
    "Zbtb7b,Gata3 -> Cd4+ T cell"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "(\"Cd3e\",\"Cd3g\",\"Cd3d\"))\n",
    "Ccr7,Cd44"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#加载Cycling gene\n",
    "load('/home/caohaotian/Tcell/RDS_read/mouse_cc_genes_for_cellranger_3.rds')\n",
    "Tcell_ln <- CellCycleScoring(Tcell_ln, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)\n",
    "\n",
    "#####记得调回原来的Idents\n",
    "Idents(Tcell_ln)<-Tcell_ln$RNA_snn_res.0.7\n",
    "table(Idents(Tcell_ln))\n",
    "\n",
    "options(repr.plot.width=8, repr.plot.height=8)\n",
    "DimPlot(Tcell_ln, reduction = 'umap',label = T, label.size = 20/.pt, raster = F,\n",
    "                 group.by = 'Phase')"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#######整合Seurat数据\n",
    "# 1. 同样，先对列表中的每个对象独立进行标准化和高变基因选择\n",
    "obj.list <- list(seurat_obj1, seurat_obj2, seurat_obj3)\n",
    "for (i in 1:length(obj.list)) {\n",
    "  obj.list[[i]] <- NormalizeData(obj.list[[i]])\n",
    "  obj.list[[i]] <- FindVariableFeatures(obj.list[[i]], selection.method = \"vst\", nfeatures = 2000)\n",
    "}\n",
    "\n",
    "# 2. 选择用于整合的特征（基因）\n",
    "features <- SelectIntegrationFeatures(object.list = obj.list)\n",
    "\n",
    "# 3. 寻找整合锚点\n",
    "anchors <- FindIntegrationAnchors(object.list = obj.list, anchor.features = features)\n",
    "\n",
    "# 4. 整合数据\n",
    "integrated_seurat <- IntegrateData(anchorset = anchors)\n",
    "\n",
    "# 5. 在“integrated”这个新的Assay上运行下游分析\n",
    "DefaultAssay(integrated_seurat) <- \"integrated\"\n",
    "integrated_seurat <- ScaleData(integrated_seurat)\n",
    "integrated_seurat <- RunPCA(integrated_seurat, npcs = 50)\n",
    "integrated_seurat <- RunUMAP(integrated_seurat, reduction = \"pca\", dims = 1:30)\n",
    "integrated_seurat <- FindNeighbors(integrated_seurat, reduction = \"pca\", dims = 1:30)\n",
    "integrated_seurat <- FindClusters(integrated_seurat, resolution = 0.5)\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###加载的包：##########\n",
    "library(SCopeLoomR)\n",
    "library(Seurat)\n",
    "library(ggplot2)\n",
    "library(Matrix)\n",
    "library(harmony)\n",
    "library(plyr)\n",
    "library(future)\n",
    "library(pheatmap)\n",
    "library(patchwork)\n",
    "library(DoubletFinder)\n",
    "library(dplyr)\n",
    "library(stringr)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "\n",
    "###颜色\n",
    "color_used <- c('#E5D2DD', '#53A85F', '#F1BB72',  '#D6E7A3', '#57C3F3', '#476D87',\n",
    "'#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',\n",
    "'#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',\n",
    "'#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',\n",
    "'#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963','#F3B1A0',\n",
    "'#968175',\"#FFE4B5\",\"#8A2BE2\",\"#228B22\",\"#E9967A\",\"#4682B4\"\n",
    ")\n",
    "\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###点亮图：\n",
    "options(repr.plot.width=16, repr.plot.height=16)\n",
    "FeaturePlot(Tcell, features =c ('Cd3e', 'Cd3d', 'Cd3g', 'Ms4a1', 'Ncr1', 'Ppbp','Hba-a1','Hba-a2','Igkc','Jchain'), \n",
    "            cols = c('lightgrey', 'red'), raster=FALSE)\n",
    "           "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###点亮细胞：\n",
    "DimPlot(Tcell, \n",
    "        split.by = \"position\",  # 指定分组列\n",
    "        ncol = 2,\n",
    "        reduction = \"umap\",     # 使用umap或tsne等降维图\n",
    "        pt.size = 0.25) +        # 调整点大小\n",
    "  ggtitle(\"Cells by Location\") +\n",
    "  theme(legend.position = \"right\")"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#标签图像的控制函数\n",
    "options(repr.plot.width=18,repr.plot.height=16) \n",
    "\n",
    "\n",
    "DimPlot(Tcell_thy,\n",
    "             reduction = \"umap\",\n",
    "             label = TRUE,            # 显示聚类标签\n",
    "             label.size = 20/.pt,          # 聚类标签大小\n",
    "             repel = TRUE, raster = F) +          # 避免标签重叠\n",
    "  guides(color = guide_legend(override.aes = list(size = 8, \n",
    "                                                 shape = 16))) +  # 图例点大小和形状\n",
    "  theme(legend.text = element_text(size = 12),        # 图例文字大小\n",
    "        legend.title = element_text(size = 14, face = \"bold\"), # 图例标题\n",
    "        legend.key.size = unit(1.5, \"lines\"),         # 图例键大小\n",
    "        legend.key = element_rect(fill = \"white\"))+    # 图例键背景\n",
    "  scale_color_manual(values = color_used)+ \n",
    "  theme(legend.key.size = unit(1.6, \"cm\")) + # 图例键之间的大小\n",
    "  theme(legend.text = element_text(size = 30))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###寻找不同分辨率的聚类结果\n",
    "options(future.globals.maxSize = 10 * 1024^3)\n",
    "plan('multicore', workers = 10)\n",
    "Tcell <- FindClusters(Tcell, resolution = seq(0.2, 1, 0.05), verbose = F)\n",
    "plan('sequential')"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "##质控后的未合并的数据\n",
    "iter_list_Singlet <- readRDS( file = 'iter_list_Singlet.rds')\n",
    "\n",
    "#####合并Seurat对象\n",
    "# 合并所有对象\n",
    "combined_obj <- merge(iter_list_Singlet[[1]], y = iter_list_Singlet[2:length(iter_list_Singlet)])"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###寻找不同分辨率的聚类结果\n",
    "options(future.globals.maxSize = 10 * 1024^3)\n",
    "plan('multicore', workers = 10)\n",
    "Tcell <- FindClusters(Tcell, resolution = seq(0.2, 1, 0.05), verbose = F)\n",
    "plan('sequential')\n",
    "\n",
    "###输出不同分辨率的聚类结果\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "for(i in seq(0.2, 1, 0.05)){\n",
    "    res <- paste0('RNA_snn_res.', i)\n",
    "    p <- DimPlot(Tcell, reduction = 'umap',label = T, label.size = 20/.pt, raster = F,\n",
    "                 group.by = res)+\n",
    "    scale_color_manual(values = color_used)\n",
    "\n",
    "    print(p)\n",
    "    print(res)\n",
    "}"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "# 假设你已经通过测试确定最佳分辨率是 0.7\n",
    "optimal_resolution <- 0.7\n",
    "\n",
    "table(Idents(cluster10_12))\n",
    "\n",
    "Idents(cluster10_12)<-cluster10_12$RNA_snn_res.0.7\n",
    "\n",
    "table(Idents(cluster10_12))\n",
    "\n",
    "# 查看聚类结果\n",
    " options(repr.plot.width=6, repr.plot.height=6) \n",
    "DimPlot(cluster10_12, \n",
    "        reduction = \"umap\",\n",
    "        label = TRUE,           # 在cluster中心显示标签\n",
    "        label.size = 20/.pt,\n",
    "        raster = F) +\n",
    "  ggtitle(paste(\"Clustering at Resolution\", optimal_resolution))\n",
    "# 查找所有cluster相对于其他所有cluster的标记基因\n",
    "markers10_12 <- FindAllMarkers(cluster10_12,\n",
    "                             only.pos = TRUE,      # 只保留上调基因\n",
    "                             min.pct = 0.25,       # 在至少25%的细胞中表达\n",
    "                             logfc.threshold = 0.25, # 对数倍变化阈值\n",
    "                             test.use = \"wilcox\",  # 使用Wilcoxon秩和检验\n",
    "                             random.seed = 42)\n",
    "###写出文件\n",
    "allMarkers <- as.data.frame(markers)\n",
    "options(digits=5)\n",
    "write.csv(allMarkers, \n",
    "          file = \"result/allMarkers_PB__data.csv\",\n",
    "          row.names = FALSE,    # 不保存行名\n",
    "          na = \"\",              # 空值表示为空字符串\n",
    "          fileEncoding = \"UTF-8\")  #输出类型\n",
    "\n",
    "####TOP16DEG\n",
    "for(i in unique(markers10_12$cluster)){\n",
    "    genes <- markers10_12[markers10_12$cluster == i & \n",
    "                                   markers10_12$avg_log2FC > log2(1.5) &\n",
    "                          markers10_12$p_val_adj < 0.05, 'gene'][1:16]\n",
    "    genes <- genes[!is.na(genes)]\n",
    "    if(length(genes) > 0){\n",
    "        p <- FeaturePlot(cluster10_12, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = genes)\n",
    "        options(repr.plot.width=16, repr.plot.height=16) \n",
    "        print(p)\n",
    "        print(paste0('cluster: ', i)) \n",
    "    }\n",
    "}   "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####重新跑高边基因，不需要跑harmony，利用ScaleData去批次后寻找分辨率\n",
    "#####提取cluster14亚群\n",
    "cluster14 <- subset(Tcell_pb, idents= 14)\n",
    "###标准化2\n",
    "cluster14 <- NormalizeData(cluster14, verbose = F)  #消除细胞间测序深度（文库大小）的差异，使细胞之间的表达量具有可比性。\n",
    "cluster14 <- FindVariableFeatures(cluster14, selection.method = \"vst\", nfeatures = 2000, verbose = F)   ##寻找高变基因\n",
    "cluster14 <- ScaleData(cluster14, verbose = F,vars.to.regress = c(\"batch\")) #使得所有基因在分析中具有相同的权重，高表达基因可能有较高权重\n",
    "cluster14 <- RunPCA(cluster14, npcs = 50, verbose = FALSE)\n",
    "\n",
    "\n",
    "##不需要跑harmony降维，但是方式不推荐，可能会使两种批次的不同细胞无法区别，\n",
    "##分小亚群，cluster14需要重新Umap降维\n",
    "##UMAP降维成像\n",
    "cluster14 <- RunUMAP(cluster14, reduction = \"pca\", dims = 1:10, verbose  = F)\n",
    "###寻找不同分辨率的聚类结果\n",
    "cluster14 <- FindNeighbors(cluster14, reduction = 'pca', dims = 1:10, verbose = F)\n",
    "options(future.globals.maxSize = 10 * 1024^3)\n",
    "plan('multicore', workers = 10)\n",
    "cluster14 <- FindClusters(cluster14, resolution = seq(0.2, 1, 0.05), verbose = F)\n",
    "plan('sequential')\n",
    "###输出不同分辨率的聚类结果\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "for(i in seq(0.2, 1, 0.05)){\n",
    "    res <- paste0('RNA_snn_res.', i)\n",
    "    p <- DimPlot(cluster14, reduction = 'umap',label = T, label.size = 20/.pt, raster = F,\n",
    "                 group.by = res)+\n",
    "    scale_color_manual(values = color_used)\n",
    "\n",
    "    print(p)\n",
    "    print(res)\n",
    "}"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###热图\n",
    "DefaultAssay(cluster10_12) <- 'RNA'\n",
    "cluster10_12 <- ScaleData(cluster10_12, features = rownames(cluster10_12))\n",
    "features <- unique(markers10_12[markers10_12$avg_log2FC > log2(1.5) & \n",
    "                                                    markers10_12$p_val_adj < 0.05 &\n",
    "                                                    markers10_12$pct.1 > 0.2, 'gene'])\n",
    "\n",
    "plot_matrix <- as.matrix(cluster10_12$RNA@scale.data[features, ])\n",
    "plot_matrix <- plot_matrix[, colnames(cluster10_12)[order(match(Idents(cluster10_12),levels(cluster10_12)))]]\n",
    "plot_matrix[plot_matrix >= 1] <- 1\n",
    "plot_matrix[plot_matrix <= -1] <- -1\n",
    "annotation_col <- data.frame(Identity = Idents(cluster10_12))[colnames(plot_matrix), ,drop = F]\n",
    "tmp_color_used <- color_used[1:nlevels(cluster10_12)]\n",
    "names(tmp_color_used) <- levels(cluster10_12)\n",
    "ann_colors <- list(Identity = tmp_color_used)\n",
    "options(repr.plot.width=10, repr.plot.height=10)\n",
    "pheatmap(plot_matrix, cluster_rows = F, cluster_cols = F, show_rownames = F, \n",
    "              color = color_heatmap <- colorRampPalette(c(\"#FF00FF\",\"#000000\",\"#FFFF00\"))(50),\n",
    "              show_colnames= F, annotation_col = annotation_col,annotation_colors = ann_colors)        "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####DEG分析           \n",
    "markers_cluster7 <- FindAllMarkers(cluster7,\n",
    "                             only.pos = TRUE,      # 只保留上调基因\n",
    "                             min.pct = 0.25,       # 在至少25%的细胞中表达\n",
    "                             logfc.threshold = 0.25, # 对数倍变化阈值\n",
    "                             test.use = \"wilcox\",  # 使用Wilcoxon秩和检验\n",
    "                             random.seed = 42)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####两个亚群的DEG分析           \n",
    "markers_cluster11to15 <- FindMarkers(Tcell_pb,ident.1=\"11\",ident.2=\"15\",\n",
    "                             only.pos = TRUE,      # 只保留上调基因\n",
    "                             min.pct = 0.25,       # 在至少25%的细胞中表达\n",
    "                             logfc.threshold = 0.25, # 对数倍变化阈值\n",
    "                             test.use = \"wilcox\",  # 使用Wilcoxon秩和检验\n",
    "                             random.seed = 42)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###写出文件\n",
    "allMarkers_cluster7 <- as.data.frame(markers_cluster7)\n",
    "options(digits=5)\n",
    "write.csv(allMarkers_cluster7, \n",
    "          file = \"result/allMarkers_cluster7_Thy__data.csv\",\n",
    "          row.names = FALSE,    # 不保存行名\n",
    "          na = \"\",              # 空值表示为空字符串\n",
    "          fileEncoding = \"UTF-8\")  #输出类型"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####TOP16DEG\n",
    "###Top16DEG\n",
    "\n",
    "for(i in unique(markers_cluster7$cluster)){\n",
    "    genes <- markers_cluster7[markers_cluster7$cluster == i & \n",
    "                                   markers_cluster7$avg_log2FC > log2(1.5) &\n",
    "                          markers_cluster7$p_val_adj < 0.05, 'gene'][1:16]\n",
    "    genes <- genes[!is.na(genes)]\n",
    "    if(length(genes) > 0){\n",
    "        p <- FeaturePlot(cluster7, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = genes)\n",
    "        print(p)\n",
    "        print(paste0('cluster: ', i)) \n",
    "    }\n",
    "}    "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###提取cluster12和10亚群\n",
    "cluster10_12 <- subset(Tcell_spleen, idents= c(\"12\",\"10\"))\n",
    "\n",
    "\n",
    "###分小亚群，cluster7不用重新Umap降维\n",
    "##cluster7 <- RunUMAP(cluster7, reduction = \"harmony\", dims = 1:10, verbose  = F)\n",
    "###寻找不同分辨率的聚类结果\n",
    "cluster7 <- FindNeighbors(cluster7, reduction = 'harmony', dims = 1:10, verbose = F)\n",
    "options(future.globals.maxSize = 10 * 1024^3)\n",
    "plan('multicore', workers = 10)\n",
    "cluster7 <- FindClusters(cluster7, resolution = seq(0.2, 1, 0.05), verbose = F)\n",
    "plan('sequential')\n",
    "###输出不同分辨率的聚类结果\n",
    "options(repr.plot.width=6, repr.plot.height=6)\n",
    "for(i in seq(0.2, 1, 0.05)){\n",
    "    res <- paste0('RNA_snn_res.', i)\n",
    "    p <- DimPlot(cluster7, reduction = 'umap',label = T, label.size = 20/.pt, raster = F,\n",
    "                 group.by = res)+\n",
    "    scale_color_manual(values = color_used)\n",
    "\n",
    "    print(p)\n",
    "    print(res)\n",
    "}\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###整合细胞亚群\n",
    "# 1. 在整体对象中创建新列存储细分信息\n",
    "Tcell_thy$refined_clusters <- as.character(Tcell_thy$old.ident)\n",
    "\n",
    "# 2. 获取细分亚群的细胞barcode和新的亚群标签\n",
    "sub_cells <- colnames(cluster7)  # 细分亚群的细胞\n",
    "sub_labels <- as.character(Idents(cluster7))  # 细分后的标签\n",
    "\n",
    "sub_cells_8 <- colnames(cluster8)  # 细分亚群的细胞\n",
    "sub_labels_8 <- as.character(Idents(cluster8))  # 细分后的标签\n",
    "# 3. 将细分信息映射回整体对象\n",
    "Tcell_thy$refined_clusters[sub_cells] <- paste0(\"7_\", sub_labels)\n",
    "Tcell_thy$refined_clusters[sub_cells_8] <- paste0(\"8_\", sub_labels_8)\n",
    "\n",
    "# 4. 查看结果\n",
    "table(Tcell_thy$refined_clusters)\n",
    "table(Tcell_thy$old.ident)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#将两个亚群细胞标签合并\n",
    "#使用seurat——cluster列，记得修改\n",
    "# 方法1: 直接修改聚类标签\n",
    "merge_clusters_directly <- function(seurat_obj, \n",
    "                                   clusters_to_merge, \n",
    "                                   new_cluster_name,\n",
    "                                   cluster_column = \"seurat_clusters\") {\n",
    "  \n",
    "  # 检查输入的簇是否存在\n",
    "  current_clusters <- as.character(unique(seurat_obj@meta.data[[cluster_column]]))\n",
    "  missing_clusters <- setdiff(clusters_to_merge, current_clusters)\n",
    "  \n",
    "  if (length(missing_clusters) > 0) {\n",
    "    stop(\"以下簇不存在于数据中: \", paste(missing_clusters, collapse = \", \"))\n",
    "  }\n",
    "  \n",
    "  # 创建新的簇标签列\n",
    "  new_column_name <- paste0(cluster_column, \"_merged\")\n",
    "  seurat_obj@meta.data[[new_column_name]] <- as.character(seurat_obj@meta.data[[cluster_column]])\n",
    "  \n",
    "  # 合并指定簇\n",
    "  seurat_obj@meta.data[[new_column_name]][seurat_obj@meta.data[[cluster_column]] %in% clusters_to_merge] <- new_cluster_name\n",
    "  \n",
    "  cat(\"合并完成:\\n\")\n",
    "  cat(\"合并前的簇:\", paste(sort(unique(seurat_obj@meta.data[[cluster_column]])), collapse = \", \"), \"\\n\")\n",
    "  cat(\"合并后的簇:\", paste(sort(unique(seurat_obj@meta.data[[new_column_name]])), collapse = \", \"), \"\\n\")\n",
    "  cat(\"新列名:\", new_column_name, \"\\n\")\n",
    "  \n",
    "  return(seurat_obj)\n",
    "}\n",
    "\n",
    "# 使用示例: 将簇0和簇1合并为\"cluster_0_1\"\n",
    "table(Idents(cluster6.7))\n",
    "cluster6.7 <- merge_clusters_directly(cluster6.7, c(\"7_0\", \"7_1\"), \"7\")\n",
    "table(cluster6.7$seurat_clusters_merged)\n",
    "Idents(cluster6.7) <- cluster6.7$seurat_clusters_merged"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#显示原来亚群的细胞标签\n",
    "# 获取原来亚群的细胞barcode和亚群标签\n",
    "cells <- colnames(cluster7_9_11_15)  # 细分亚群的细胞\n",
    "# 从原始对象提取对应的标签\n",
    "original_labels <- Tcell_pb$seurat_clusterseurat_clusters[colnames(Tcell_pb) %in% cells]\n",
    "cluster7_9_11_15$original_celltype <- original_labels"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "# 基于已知生物学知识进行注释\n",
    "new_cluster_ids <- c(\n",
    "  \"0\" = \"Cd8 SP\", \n",
    "  \"1\" = \"Cd8 SP\",\n",
    "  \"2\" = \"Mature Cd4 SP\",\n",
    "  \"3\" = \"Mature Cd4 SP\",\n",
    "  \"4\" = \"Immature Cd4 SP\",\n",
    "  \"5\" = \"Cd8 SP\",\n",
    "  \"6\" = \"IFN\",\n",
    "  \"7_0\" = \"Foxp3 Treg\",  \n",
    "  \"7_1\" = \"Treg\",\n",
    "  \"7_2\" = \"Treg\",\n",
    "  \"7_3\" = \"Treg\",\n",
    "  \"7_4\" = \"Treg\",\n",
    "  \"8_0\" = \"Cd8 Memory\", \n",
    "  \"8_1\" = \"γδ T\",\n",
    "  \"8_2\" = \"Cd4 Memory\",\n",
    "  \"8_3\" = \"γδ T\",\n",
    "  \"8_4\" = \"Cd4 Memory\",\n",
    "  \"9\" = \"Proliferation Cd8 SP\",\n",
    "  \"10\" = \"Low Quality\",\n",
    "  \"11\" = \"Proliferation DP\",  \n",
    "  \"12\" = \"Resting DP\",\n",
    "  \"13\" = \"CD25+ Treg\",\n",
    "  \"14\" = \"Proliferation Cd8 SP\",                   #\"Cd8 Proliferation\",\n",
    "  \"15\" = \"Mcrophage\",\n",
    "  \"16\" = \"Proliferation Cd8 SP\"                       #\"Cd8 Proliferation\"\n",
    ")\n",
    "\n",
    "# 将新的注释添加到metadata中\n",
    "Tcell_thy$Identity <- factor(new_cluster_ids[as.character(Tcell_thy$refined_clusters)])\n",
    "\n",
    "##seurat亚群重命名\n",
    "Idents(Tcell_thy) <- Tcell_thy$Identity\n",
    "\n",
    "table(Idents(Tcell_thy))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "####GSEA分析\n",
    "expression_matrix <- GetAssayData(object = Tcell_Thy, \n",
    "                                  assay = \"RNA\", \n",
    "                                  slot = \"data\")\n",
    "\n",
    "get_gsea_file2 <- function(###比起get_gsea_file，只需要接受表达矩阵（行为基因列为细胞）和一个标签向量即可\n",
    "    exp, \n",
    "    group_var = NULL, \n",
    "    cls_name = 'cls.cls', \n",
    "    exp_name = 'matrix.txt',\n",
    "    gseapy = F, \n",
    "    my_sep = '\\t', \n",
    "    add_prefix=T, \n",
    "    prefix = 'C_',\n",
    "    write_matrix = T\n",
    "){  \n",
    "    write_cls <- function(x, exp, cls_name){\n",
    "      sink(file = cls_name)\n",
    "      cat(ncol(exp), my_sep, length(unique(x)), my_sep, 1, '\\n', sep = '')\n",
    "      cat('#', my_sep, paste(unique(x), collapse = my_sep), '\\n', sep = '')\n",
    "      cat(paste(x, collapse = my_sep), '\\n', sep = '')\n",
    "      sink()\n",
    "    }\n",
    "    lbl <- group_var\n",
    "    exp_df <- as.data.frame(exp)\n",
    "    exp_df <- cbind(data.frame(Name = rownames(exp_df), Description = rep(\"\", nrow(exp_df))), exp_df)\n",
    "    if(gseapy){\n",
    "      cls <- matrix(lbl, nrow=1, ncol=length(lbl))\n",
    "      write.table(cls, file = cls_name, quote = F, col.names = F, row.names = F, sep = my_sep)\n",
    "    }else {\n",
    "       write_cls(x = lbl, exp = exp, cls_name = cls_name)\n",
    "    }    \n",
    "    if(write_matrix){\n",
    "        write.table(exp_df, quote = F, sep = my_sep, row.names = F, file = exp_name)\n",
    "    }\n",
    "}\n",
    "\n",
    "###开始运行\n",
    "tmp_obj <- Tcell_Thy\n",
    "\n",
    "DefaultAssay(tmp_obj) <- 'RNA'\n",
    "\n",
    "tmp_obj<-tmp_obj[rowSums((tmp_obj$RNA@counts >0) * 1) > 3,]\n",
    "\n",
    "get_gsea_file2(tmp_obj$RNA@data, tmp_obj$Identity2, \n",
    "               exp_name = 'matrix.txt', \n",
    "              cls_name = 'cls.cls',gseapy = F, add_prefix = F)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###转化cls样本数据\n",
    "# 读取cls文件\n",
    "cls_data <- readLines(\"cls.cls\")  # 替换为你的文件路径\n",
    "\n",
    "# 提取第二行（分类标签）和第三行（离散数据）\n",
    "# 去掉第二行开头的#号\n",
    "second_line <- gsub(\"^#\\\\s*\", \"\", cls_data[2])  # 移除开头的#和可能跟随的空格\n",
    "class_labels <- unlist(strsplit(second_line, \"\\t\"))  # 使用tab分割第二行\n",
    "discrete_data <- unlist(strsplit(cls_data[3], \"\\t\"))  # 使用tab分割第三行\n",
    "\n",
    "# 移除可能的空字符串\n",
    "class_labels <- class_labels[class_labels != \"\"]\n",
    "discrete_data <- discrete_data[discrete_data != \"\"]\n",
    "\n",
    "# 创建从类别到数字的映射（从0开始）\n",
    "label_mapping <- 0:(length(class_labels)-1)\n",
    "names(label_mapping) <- class_labels\n",
    "\n",
    "# 将第三行的类别转换为数字\n",
    "converted_data <- as.character(label_mapping[discrete_data])\n",
    "\n",
    "# 重建cls文件内容，使用tab分隔\n",
    "new_cls_data <- cls_data\n",
    "new_cls_data[3] <- paste(converted_data, collapse = \"\\t\")  # 使用tab连接\n",
    "\n",
    "writeLines(new_cls_data, \"converted_file.cls\")"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###GSEA分析代码——命令行\n",
    "\n",
    "gsea-cli.sh GSEA \\\n",
    "-res C:\\Users\\caohaotian\\Desktop\\matrix.txt \\\n",
    "-cls C:\\Users\\caohaotian\\Desktop\\cls.cls#Cd8_SP_versus_REST \\\n",
    "-gmx C:\\Users\\caohaotian\\Desktop\\m2_m5_GOPATHWAY.all.v2025.1.Mm.symbols.gmt \\\n",
    "-collapse Collapse \\\n",
    "-mode Max_probe \\\n",
    "-norm meandiv \\\n",
    "-nperm 1000 \\\n",
    "-permute phenotype \\\n",
    "-rnd_seed timestamp \\\n",
    "-rnd_type no_balance \\\n",
    "-scoring_scheme weighted \\\n",
    "-rpt_label my_analysis \\\n",
    "-metric Signal2Noise \\\n",
    "-sort real \\\n",
    "-order descending \\\n",
    "-chip C:\\Users\\caohaotian\\Desktop\\Mouse_Annotation\\Mouse_Gene_Symbol_Remapping_MSigDB.v2025.1.Mm.chip \\\n",
    "-create_gcts false \\\n",
    "-create_svgs false \\\n",
    "-include_only_symbols true \\\n",
    "-make_sets true \\\n",
    "-median false \\\n",
    "-num 100 \\\n",
    "-plot_top_x 20\\\n",
    "-save_rnd_lists false \\\n",
    "-set_max 500 \\\n",
    "-set_min 15 \\\n",
    "-zip_report false \\\n",
    "-out C:\\Users\\caohaotian\\gsea_home\\output\\oct15"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "##GSEA命令\n",
    "gsea-cli.sh GSEA -res C:\\Users\\caohaotian\\Desktop\\matrix.txt -cls C:\\Users\\caohaotian\\Desktop\\cls.cls#Cd8_SP_versus_REST -gmx C:\\Users\\caohaotian\\Desktop\\m2_m5_GOPATHWAY.all.v2025.1.Mm.symbols.gmt -collapse Collapse -mode Max_probe -norm meandiv -nperm 1000 -permute phenotype -rnd_seed timestamp -rnd_type no_balance -scoring_scheme weighted -rpt_label my_analysis -metric Signal2Noise -sort real -order descending -chip C:\\Users\\caohaotian\\Desktop\\Mouse_Annotation\\Mouse_Gene_Symbol_Remapping_MSigDB.v2025.1.Mm.chip -create_gcts false -create_svgs false -include_only_symbols true -make_sets true -median false -num 100 -plot_top_x 20 -save_rnd_lists false -set_max 500 -set_min 15 -zip_report false -out C:\\Users\\caohaotian\\gsea_home\\output\\oct15"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "gsea-cli.sh GSEA -res /home/caohaotian/Tcell/GSEA/data/CD8_SP2_matrix.txt -cls /home/caohaotian/Tcell/GSEA/data/CD8_SP2_cls.cls#Thymus-Sox4KOSP-10X5_versus_Thymus-Sox4WTSP-10X5 -gmx /data5/02.private/caohaotian/GSEA/c2_c5.GO_PATHWAY.all.v2025.1.Hs.symbols.gmt -collapse Collapse -mode Max_probe -norm meandiv -nperm 1000 -permute phenotype -rnd_seed timestamp -rnd_type no_balance -scoring_scheme weighted -rpt_label my_analysis -metric Signal2Noise -sort real -order descending -chip /data5/02.private/caohaotian/GSEA/Mouse_Gene_Symbol_Remapping_Human_Orthologs_MSigDB.v2023.2.Hs.chip -create_gcts false -create_svgs false -include_only_symbols true -make_sets true -median false -num 100 -plot_top_x 20-save_rnd_lists false -set_max 500 -set_min 15 -zip_report false -out /home/caohaotian/Tcell/GSEA/result/CD8_SP2 "
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#####ORA分析\n",
    "# 读取 CHIP 文件\n",
    "##读取小鼠探针文件\n",
    "Mouse_probe <- read_excel(\"/data5/02.private/caohaotian/GSEA/Mouse_Gene_Symbol_Remapping_MSigDB.v2025.1.Mm.xlsx\")\n",
    "Mouse_probe <- as.data.frame(Mouse_probe)\n",
    "colnames(Mouse_probe)<-c(\"Probe\",\"GeneSymbol\",\"Title\")\n",
    "###读取人类对应小鼠探针文件\n",
    "Mouse_probe_Hm <- read_excel(\"/data5/02.private/caohaotian/GSEA/Mouse_Gene_Symbol_Remapping_Human_Orthologs_MSigDB.v2023.2.Hs.xlsx\")\n",
    "Mouse_probe_Hm <- as.data.frame(Mouse_probe_Hm)\n",
    "colnames(Mouse_probe_Hm)<-c(\"Probe\",\"GeneSymbol\",\"Title\")\n",
    "####选择ORA分析的基因集合\n",
    "# 筛选显著上调基因\n",
    "significant_genes <- markers[markers$cluster == 15 & \n",
    "                                   markers$avg_log2FC > log2(1.5) &\n",
    "                          markers$p_val_adj < 0.05, 'gene']\n",
    "# 获取小鼠基因符号\n",
    "mouse_genes <- significant_genes\n",
    "# 使用 CHIP 文件进行映射\n",
    "mapped_genes_probe <- Mouse_probe[Mouse_probe$GeneSymbol %in% mouse_genes,1]\n",
    "\n",
    "mapped_genes <- Mouse_probe_Hm[Mouse_probe_Hm$Probe %in% mapped_genes_probe, ]\n",
    "# 提取人类基因列表\n",
    "human_genes <- unique(mapped_genes$GeneSymbol)\n",
    "# 去除可能的空值\n",
    "human_genes <- human_genes[!is.na(human_genes) & human_genes != \"\"]\n",
    "\n",
    "# 读取您的 GMT 文件\n",
    "gmt_data <- read.gmt(\"/data5/02.private/caohaotian/GSEA/c2_c5.GO_PATHWAY.all.v2025.1.Hs.symbols.gmt\")\n",
    "\n",
    "# 使用映射后的人类基因进行 ORA 分析\n",
    "ora_results <- enricher(\n",
    "  gene = human_genes,           # 使用映射后的人类基因\n",
    "  pAdjustMethod = \"BH\",\n",
    "  pvalueCutoff = 0.05,\n",
    "  qvalueCutoff = 0.1,           # 可稍微放宽阈值\n",
    "  TERM2GENE = gmt_data\n",
    ")\n",
    "\n",
    "# 查看结果\n",
    "head(ora_results)\n",
    "\n",
    "##读取翻译文件\n",
    "translate_df_v2023.2 <- readRDS(\"/data5/02.private/caohaotian/GSEA/msigdb_v2023.2.Hs_GMTs/translated_df_v2023.2.rds\")\n",
    "##中英文转换\n",
    "ora_results_translate <- translate_df_v2023.2[translate_df_v2023.2$db_name %in% ora_results$ID,]\n",
    "#导出文件\n",
    "write.csv(ora_results_translate, \n",
    "          file = \"result/ORA_result_Tcell_PB_cluster15DEG.csv\",\n",
    "          row.names = FALSE,    # 不保存行名\n",
    "          na = \"\",              # 空值表示为空字符串\n",
    "          fileEncoding = \"UTF-8\")  #输出类型\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "##读取翻译文件\n",
    "translate_df_v2023.2 <- readRDS(\"/data5/02.private/caohaotian/GSEA/msigdb_v2023.2.Hs_GMTs/translated_df_v2023.2.rds\")\n",
    "CD8_SP2_KO <- read.table(\"/home/caohaotian/Tcell/GSEA/result/CD8_SP2/my_analysis.Gsea.1763774690902/gsea_report_for_Thymus-Sox4KOSP-10X5_1763774690902.tsv\",sep=\"\\t\",header = T,stringsAsFactors = F)\n",
    "head(CD8_SP2_KO)\n",
    "##中英文转换\n",
    "GSEA_results_translate <- merge(translate_df_v2023.2, CD8_SP2_KO, by.x = \"db_name\", by.y = \"NAME\", all = FALSE)\n",
    "#导出文件\n",
    "write.csv(GSEA_results_translate, \n",
    "          file = \"GSEAresult/CD8_SP2_SOX4KO_GSEA_results_translate.csv\",\n",
    "          row.names = FALSE,    # 不保存行名\n",
    "          na = \"\",              # 空值表示为空字符串\n",
    "          fileEncoding = \"UTF-8\")  #输出类型"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "############基本需要点亮的基因"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 1,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd4\",\"Cd8a\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 2,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd38\",\"Fcerlg\",\"Cd40lg\",\"Ccr4\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 3,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ccr7\",\"Cd44\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 4,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ly6c2\",\"Gata3\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 5,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Gzmk\",\"Gzmb\",\"Ccl5\",\"Nkg7\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 6,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd24a\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 7,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Bach1\",\"Ly6d\",\"Tube1\",\"Bcl2l1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 8,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Il7r\", \"Cd52\",\"Cd2\",\"Junb\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 9,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Il7r\", \"Ccr7\",\"Lef1\",\"Tcf7\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 10,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Satb1\",\"Bach2\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 11,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ccr7\",\"Cd44\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 12,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=8, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Spi1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 13,
   "metadata": {
    "scrolled": false
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Gzmk\",\"Gzmb\",\"Ccl5\",\"Nkg7\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 14,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd74\",\"H2-Aa\",\"Fcer1g\",\"Irf8\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 15,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Pf4\",\"Ppbp\",\"Plek\",\"Itga2b\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 16,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Rag1\",\"Rag2\",\"Dntt\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 17,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Satb1\",\"Bach2\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 18,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ccr9\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 19,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Itm2a\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 20,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Sox4\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 21,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=12, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd28\",\"Cd5\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 22,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Nr4a1\",\"Nr4a2\",\"Fos\",\"Egr1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 23,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Pdcd1\",\"Foxp3\",\"Ctla4\",\"Tox\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 24,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Trac\",\"Trbc1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 25,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Il2ra\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 26,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=12, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Runx3\",\"Zbtb7b\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 27,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ahnak\",\"Itgb1\",\"Anxa1\",\"Crtam\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 28,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=8, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Prdm1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 29,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Fas\",\"Anxa2\",\"Gpr183\",\"Pask\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 30,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd24a\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 31,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Bach1\",\"Ly6d\",\"Tube1\",\"Bcl2l1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 32,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ifit1\", \"Usp18\",\"Mx1\",\"Isg15\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 33,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Il7r\", \"Ccr7\",\"Lef1\",\"Tcf7\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 34,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Il7r\", \"Cd52\",\"Cd2\",\"Junb\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 35,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=6, repr.plot.height=6) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Actn1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 36,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Klrb1\",\"Xbp1\",\"Klrg1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 37,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Tcf7\", \"Ifng\",\"Cxcr3\",\"Cxcr5\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 38,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Sell\", \"Tbx21\",\"Ccr6\",\"Pdcd1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 39,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=16, repr.plot.height=16) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Cd3e\", \"Cd3g\",\"Cd3d\",\"Runx3\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 40,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=8, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Ccr5\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 41,
   "metadata": {
    "scrolled": true
   },
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=8, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Klrd1\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": 42,
   "metadata": {},
   "outputs": [
    {
     "ename": "ERROR",
     "evalue": "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\n",
     "output_type": "error",
     "traceback": [
      "Error in FeaturePlot(Tcell_pb, reduction = \"umap\", cols = c(\"lightgrey\", : could not find function \"FeaturePlot\"\nTraceback:\n"
     ]
    }
   ],
   "source": [
    "options(repr.plot.width=8, repr.plot.height=8) \n",
    "FeaturePlot(Tcell_pb, reduction = 'umap', cols = c('lightgrey', 'red'),raster = F,\n",
    "                features = c(\"Tyrobp\"))"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "# 保存当前环境中的所有对象\n",
    "save.image(file = \"RDS_read/Tcell_Spleen_20251017.RData\")\n",
    "\n",
    "# 方法3：使用xz压缩（最高压缩率，推荐用于大文件）\n",
    "save.image(\"/data5/02.private/caohaotian/RDS_read/Tcell_pb_20251029.RData\", compress = \"xz\")"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###检查\n",
    "features <- c(\"nFeature_RNA\", \"nCount_RNA\", \"percent.mt\")\n",
    "options(repr.plot.width=16, repr.plot.height=16)\n",
    "VlnPlot(data, features = features, group.by = \"orig.ident\")\n",
    "\n",
    "for(i in 1:3){\n",
    "    sample <- iter_list_Singlet[[i]]\n",
    "    sample$percent.mt <- PercentageFeatureSet(sample, pattern = \"^mt-\")\n",
    "    p <- VlnPlot(sample, features = \"percent.mt\")\n",
    "    print(p)\n",
    "}"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "#####亚群按照批次检验基因表达的显著性\n",
    "# 步骤1: 提取感兴趣的5个亚群\n",
    "clusters_to_keep <- c(\"Cd4_SP1\", \"Immature_Cd4_SP2\", \"Mature_Cd4_SP3\", \"Cd8_SP1\", \"Cd8_SP2\",\"Cd8_SP3\",\"Proliferation_Cd8_SP\")  # 请替换为您实际要提取的亚群编号\n",
    "seurat_subset <- subset(Tcell_thy, subset = seurat_clusters %in% clusters_to_keep)\n",
    "\n",
    "# 步骤2: 提取基因表达数据和元数据\n",
    "genes_of_interest <- c(\"Sox4\", \"Klf2\",\"S1pr1\")  # 注意基因名的大小写\n",
    "\n",
    "# 获取表达矩阵\n",
    "expression_data <- FetchData(seurat_subset, vars = c(genes_of_interest, \"seurat_clusters\", \"batch\"))\n",
    "\n",
    "# 步骤3: 数据整理\n",
    "expression_long <- expression_data %>%\n",
    "  pivot_longer(\n",
    "    cols = all_of(genes_of_interest),\n",
    "    names_to = \"Gene\",\n",
    "    values_to = \"Expression\"\n",
    "  )\n",
    "\n",
    "# 步骤4: 计算统计量\n",
    "summary_stats <- expression_long %>%\n",
    "  group_by(seurat_clusters, batch, Gene) %>%\n",
    "  summarise(\n",
    "    Mean = mean(Expression),\n",
    "    SD = sd(Expression),\n",
    "    SEM = SD / sqrt(n()),\n",
    "    Upper = Mean + SEM,\n",
    "    Lower = Mean - SEM,\n",
    "    n = n(),\n",
    "    .groups = \"drop\"\n",
    "  )\n",
    "\n",
    "# 步骤6: 进行Wilcoxon检验并转换为星号\n",
    "wilcox_results <- expression_long %>%\n",
    "  group_by(seurat_clusters, Gene) %>%\n",
    "  group_modify(~ {\n",
    "    if (n_distinct(.x$batch) == 2) {\n",
    "      test_result <- wilcox.test(Expression ~ batch, data = .x)\n",
    "      p_value <- test_result$p.value\n",
    "      \n",
    "      # 将p值转换为星号\n",
    "      sig_stars <- case_when(\n",
    "        p_value < 0.001 ~ \"***\",\n",
    "        p_value < 0.01 ~ \"**\",\n",
    "        p_value < 0.05 ~ \"*\",\n",
    "        TRUE ~ \"NS\"\n",
    "      )\n",
    "      \n",
    "      data.frame(p_value = p_value, significance = sig_stars)\n",
    "    } else {\n",
    "      data.frame(p_value = NA, significance = \"NS\")\n",
    "    }\n",
    "  })\n",
    "\n",
    "# 步骤6: 创建箱线图\n",
    "p <- ggplot(expression_long, aes(x = batch, y = Expression, fill = batch)) +\n",
    "  geom_boxplot(outlier.shape = NA, alpha = 0.7) +\n",
    "  geom_point(\n",
    "    data = summary_stats,\n",
    "    aes(y = Mean, group = batch),\n",
    "    position = position_dodge(width = 0.75),\n",
    "    color = \"red\",\n",
    "    size = 2,\n",
    "    shape = 18\n",
    "  ) +\n",
    "  geom_errorbar(\n",
    "    data = summary_stats,\n",
    "    aes(y = Mean, ymin = Lower, ymax = Upper, group = batch),\n",
    "    position = position_dodge(width = 0.75),\n",
    "    width = 0.2,\n",
    "    color = \"red\"\n",
    "  ) +\n",
    "  facet_grid(Gene ~ seurat_clusters, scales = \"free_y\") +                           ###设置成每一行拥有一个坐标轴\n",
    "  #facet_wrap(~ Gene + seurat_clusters, scales = \"free_y\", ncol = length(clusters_to_keep))+     ####设置成每一列的坐标轴单独显示\n",
    "  labs(\n",
    "    title = \"SOX4 and KLF2 Expression by Cluster and Batch\",\n",
    "    x = \"Batch\",\n",
    "    y = \"Expression Level\"\n",
    "  ) +\n",
    "  theme_bw() +\n",
    "  theme(\n",
    "    axis.text.x = element_text(angle = 45, hjust = 1),\n",
    "    panel.grid.minor = element_blank()\n",
    "  )\n",
    "\n",
    "# 步骤7: 添加显著性标记\n",
    "# 为每个分面添加p值\n",
    "p <- p + geom_text(\n",
    "  data = wilcox_results,\n",
    "  aes(x = 1.5, y = Inf, label = paste(\"p =\", format.pval(p_value, digits = 2),\"(\",significance,\")\")),\n",
    "  vjust = 1.5,\n",
    "  size = 3,\n",
    "  inherit.aes = FALSE\n",
    ") \n",
    "\n",
    "##输出图像\n",
    "print(p)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": [
    "###看整体的KO和WT的感兴趣基因的表达差异\n",
    "# 设置要分析的基因\n",
    "gene_name <- \"H2-Q7\"  # 例如 \"CD3E\", \"GAPDH\" 等\n",
    "\n",
    "# 从Seurat对象中提取表达数据和元数据\n",
    "expression_data <- FetchData(Tcell_pb, vars = c(gene_name, \"batch2\"))\n",
    "colnames(expression_data) <- c(\"expression\", \"batch\")\n",
    "\n",
    "# 计算每个批次的统计量（均值、SD、SEM、n）\n",
    "stats_data <- expression_data %>%\n",
    "  group_by(batch) %>%\n",
    "  summarise(\n",
    "    mean_exp = mean(expression),\n",
    "    sd_exp = sd(expression),\n",
    "    n = n(),\n",
    "    sem_exp = sd_exp / sqrt(n)\n",
    "  )\n",
    "\n",
    "# 绘制箱线图\n",
    "p <- ggplot(expression_data, aes(x = batch, y = expression, fill = batch)) +\n",
    "  geom_boxplot(alpha = 0.7, outlier.shape = NA) +\n",
    "  geom_jitter(width = 0.2, alpha = 0.5, size = 0.8) +\n",
    "  \n",
    "  # 添加SEM误差条\n",
    "  geom_errorbar(\n",
    "    data = stats_data,\n",
    "    aes(x = batch, y = mean_exp, ymin = mean_exp - sem_exp, ymax = mean_exp + sem_exp),\n",
    "    width = 0.2, size = 0.8, color = \"black\"\n",
    "  ) +\n",
    "  \n",
    "  # 添加均值点\n",
    "  geom_point(\n",
    "    data = stats_data,\n",
    "    aes(x = batch, y = mean_exp),\n",
    "    shape = 23, size = 3, fill = \"red\", color = \"black\"\n",
    "  ) +\n",
    "  \n",
    "  # 添加显著性检验\n",
    "  stat_compare_means(\n",
    "    method = \"wilcox.test\",  # 使用t检验，也可以使用 \"wilcox.test\"\n",
    "    label = \"p.format\", # 显示p值格式\n",
    "    label.x.npc = \"center\",\n",
    "    size = 5\n",
    "  ) +\n",
    "  \n",
    "  labs(\n",
    "    title = paste(\"Expression of\", gene_name, \"across batches\"),\n",
    "    x = \"Batch\",\n",
    "    y = \"Expression Level\"\n",
    "  ) +\n",
    "  theme_classic() +\n",
    "  theme(\n",
    "    plot.title = element_text(hjust = 0.5, size = 14, face = \"bold\"),\n",
    "    axis.title = element_text(size = 12),\n",
    "    axis.text = element_text(size = 10)\n",
    "  )\n",
    "\n",
    "print(p)"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "metadata": {},
   "outputs": [],
   "source": []
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "R",
   "language": "R",
   "name": "ir"
  },
  "language_info": {
   "codemirror_mode": "r",
   "file_extension": ".r",
   "mimetype": "text/x-r-source",
   "name": "R",
   "pygments_lexer": "r",
   "version": "4.1.3"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 4
}
