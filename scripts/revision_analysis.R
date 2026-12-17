##########################################################################
##########################################################################
# Project: RA competence for Hannah's project
# Script purpose: analysis for the first revision
# Usage example: 
# Author: Jingkui Wang (jingkui.wang@imp.ac.at)
# Date of creation: Tue Nov 17 13:31:48 2026
##########################################################################
##########################################################################
rm(list = ls())

version.analysis = '_R13547_10x_mNT_20261118'
species = 'mNT_scRNAseq'

resDir = paste0("../results/revision_figures", version.analysis)

figureDir = '/groups/tanaka/Collaborations/Jingkui-Hannah/RA_competence/plots_manuscript_1/'
RdataDir = '../results/Rdata/'
if(!dir.exists(resDir)) dir.create(resDir)
if(!dir.exists(RdataDir)) dir.create(RdataDir)

functionDir = '/groups/tanaka/People/current/jiwang/projects/heart_regeneration/scripts'
source('/groups/tanaka/People/current/jiwang/projects/heart_regeneration/scripts/functions_scRNAseq.R')
source('/groups/tanaka/People/current/jiwang/projects/heart_regeneration/scripts/functions_Visium.R')
source(paste0(functionDir, '/functions_dataIntegration.R'))


library(pryr) # monitor the memory usage
require(ggplot2)

require(dplyr)
require(stringr)
require(tidyr)
library(Seurat)
library(viridis)

#library(DropletUtils)
library(future)
options(future.globals.maxSize = 160000 * 1024^2)
mem_used()

levels = c("day0_beforeRA", "day1_beforeRA", 
           "day2_beforeRA",
           "day2.5_RA", "day3_RA.rep1", "day3_RA.rep2", 'day3.5_RA',
           "day4_RA", "day5_RA", "day6_RA",
           "day2.5_noRA", "day3_noRA", 'day3.5_noRA', "day4_noRA", "day5_noRA", "day6_noRA")

cols = readRDS(file = '../results/Rdata/color_scheme_4scRNAseq.rds')
load(file = '../results/Rdata/tfs_sps_geneExamples_4scRNAseq.Rdata')

feat_cols = c("#F0F0F0", "#EFFAB6", "#69C6BE", "#007BB7", "#121D60")

cols_cluster = c( "#7F7F7F", "#FFC000", "#70AD47", "#337f01", "#CD00CF", "#265401","#800080")


########################################################
########################################################
# Section I : compare the scRNA-seq embryo data with the mNTO
# 
########################################################
########################################################
aa = readRDS(file = paste0(RdataDir, 
                           'seuratObj_clustersFiltered_umap_RAsamples_selectUMAPparam_clusters_4save.rds'))

levels_sels = c("day2.5_RA", "day3_RA.rep1", "day3.5_RA", "day4_RA", "day5_RA", "day6_RA")
cols_sel = cols[match(levels_sels, names(cols))]


DimPlot(aa, label = FALSE, repel = TRUE, group.by = 'condition', cols = cols_sel, raster=FALSE) +
  NoLegend()


DimPlot(aa, label = TRUE, group.by =  'clusters', repel = TRUE, raster=FALSE, 
        cols = cols_cluster) + NoLegend()

aa$celltypes[which(aa$clusters == 2)] = 'Head'
aa$celltypes[which(aa$clusters == 3)] = 'pFP'
aa$celltypes[which(aa$clusters == 5)] = 'eNP'

DimPlot(aa, label = TRUE, group.by =  'celltypes', repel = TRUE, raster=FALSE) + NoLegend()

knownGenes =  c('Zfp42', 'Utf1', 'Pou5f1',  
                'Cyp26a1', 'Stra8','Hoxa1', 'Hoxa3', 'Hoxb4', 'Sox2',
                'Pax6', 'Sox1', 'Pax3',   'Irx3', 'Irx5',
                'Foxa2', 'Shh', 'Arx', "Spon1", 'Slit2', "Ntn1",
                'Nkx6-1', 'Nkx2-2',  'Olig2',  
                'Tubb3',  'Neurod4', 'Elavl4', 'Pou3f2')
genes.to.plot <- knownGenes

library(RColorBrewer)
feat_cols = c("#F0F0F0", "#EFFAB6", "#69C6BE", "#007BB7", "#121D60")
#to set the gradient of the colour scale from min to max
feat_values = c(-1, -0.5, 0.5, 1.5)
#colGEX = c("grey85", brewer.pal(7, "Reds"))
aa$clusters = factor(aa$clusters, levels = c(7, 5, 6, 4, 3, 2, 1))

DotPlot(aa, group.by = "clusters", features = genes.to.plot) + 
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  #scale_colour_viridis(option="magma") +
  #guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  scale_color_gradientn(colors = feat_cols) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0)) +
  theme(axis.text.x = element_text(angle = 90, size = 12, vjust = 0.),
        axis.text.y = element_text(angle = 0, size = 14)) +
  labs( x = '', y = 'Clusters' )


##########################################
# prepare the mouse gastrulation data  
##########################################
## Marioni et al. 2019
bb = readRDS(file = paste0('/groups/tanaka/Collaborations/Jingkui-Hannah/RA_competence/scRNAseq_mNT/saved_seuratObj/',
                           'seuratObject_EmbryoAtlasData_all36sample.rds'))

## Chan et al., 2019
bb = readRDS(file = paste0(RdataDir, "seuratObject_mm10_mouse_gastrulation_Chan.et.al_", 
                           "lognormamlized_var.to.regress.nCount.RNA_",
                           "pca_clusterIDs_celltype.subsets.rds"))

celltype_colours = c("Epiblast" = "#635547",
                     "Primitive Streak" = "#DABE99",
                     "Caudal epiblast" = "#9e6762",
                     
                     "PGC" = "#FACB12",
                     
                     "Anterior Primitive Streak" = "#c19f70",
                     "Notochord" = "#0F4A9C",
                     "Def. endoderm" = "#F397C0",
                     "Gut" = "#EF5A9D",
                     
                     "Nascent mesoderm" = "#C594BF",
                     "Mixed mesoderm" = "#DFCDE4",
                     "Intermediate mesoderm" = "#139992",
                     "Caudal Mesoderm" = "#3F84AA",
                     "Paraxial mesoderm" = "#8DB5CE",
                     "Somitic mesoderm" = "#005579",
                     "Pharyngeal mesoderm" = "#C9EBFB",
                     "Cardiomyocytes" = "#B51D8D",
                     "Allantois" = "#532C8A",
                     "ExE mesoderm" = "#8870ad",
                     "Mesenchyme" = "#cc7818",
                     
                     "Haematoendothelial progenitors" = "#FBBE92",
                     "Endothelium" = "#ff891c",
                     "Blood progenitors 1" = "#f9decf",
                     "Blood progenitors 2" = "#c9a997",
                     "Erythroid1" = "#C72228",
                     "Erythroid2" = "#f79083",
                     "Erythroid3" = "#EF4E22",
                     
                     "NMP" = "#8EC792",
                     
                     "Rostral neurectoderm" = "#65A83E",
                     "Caudal neurectoderm" = "#354E23",
                     "Neural crest" = "#C3C388",
                     "Forebrain/Midbrain/Hindbrain" = "#647a4f",
                     "Spinal cord" = "#CDE088",
                     
                     "Surface ectoderm" = "#f7f79e",
                     
                     "Visceral endoderm" = "#F6BFCB",
                     "ExE endoderm" = "#7F6874",
                     "ExE ectoderm" = "#989898",
                     "Parietal endoderm" = "#1A1A1A"
                     
)

stage_colours = c("E6.5" = "#D53E4F",
                  "E6.75" = "#F46D43",
                  "E7.0" = "#FDAE61",
                  "E7.25" = "#FEE08B",
                  "E7.5" = "#FFFFBF",
                  "E7.75" = "#E6F598",
                  "E8.0" = "#ABDDA4",
                  "E8.25" = "#66C2A5",
                  "E8.5" = "#3288BD"
)

coexpcol = c("Not" = "grey", "CoExp" = "purple")

## subset cell types
Idents(bb) = as.factor(bb$celltype)

VlnPlot(bb, features = c('Foxa2', 'Pax6'), group.by = 'celltype', ncol = 1)

ggsave(filename = paste0(resDir, '/mouse_gastrulation_VlnPlot_Foxa2_Pax6.pdf'), 
       width = 12, height = 8)

## select the follow cell types specified by Hannah
'Spinal cord'
'Forebrain/Midbrain/Hindbrain'
'Rostral neurectoderm'
'Caudal neurectoderm'
"Forebrain/Midbrain/Hindbrain"

## select the cell types expressed either Pax6 or FoxA2
celltypes_sels = c('Anterior Primitive Streak',
                   
                   'Def. endoderm', 
                   'Epiblast', 
                   'Forebrain/Midbrain/Hindbrain',
                   'Gut', 
                   'NMP', 
                   'Notochord',
                   'Primitive Streak',
                   'Rostral neurectoderm',
                   'Spinal cord', 
                   'Surface ectoderm',
                   'Visceral endoderm',
                   
                   'Forebrain/Midbrain/Hindbrain',
                   'Rostral neurectoderm',
                   'Caudal neurectoderm')

celltypes_sels = unique(celltypes_sels)

sub.obj = subset(bb, idents = celltypes_sels)

VlnPlot(sub.obj, features = c('Foxa2', 'Pax6'), group.by = 'celltype', ncol = 1)

ggsave(filename = paste0(resDir, '/mouse_gastrulation_selectedCellTypes_VlnPlot_Foxa2_Pax6.pdf'), 
       width = 12, height = 8)

FeatureScatter(sub.obj, feature1 = 'Foxa2', feature2 = 'Pax6', 
               group.by = 'stage', cols = stage_colours, raster = FALSE, pt.size = 1.5) +
  theme(plot.title = element_blank()) + 
  labs( x = 'FoxA2', y = 'Pax6' ) +
  theme(axis.text.x = element_text(angle = 0, size = 12),
        axis.text.y = element_text(angle = 0, size = 12))

## or subset the FoxA2+ & Pax6+ cells
xx = subset(x = sub.obj, subset = Foxa2 > 0 & Pax6 > 0)

counts = table(xx$celltype)

pcts = counts
for(n in 1:length(pcts))
{
  pcts[n] = pcts[n]/length(which(sub.obj$celltype == names(pcts)[n]))
}

pcts = pcts[order(-pcts)]

# sub.obj <- FindVariableFeatures(sub.obj, selection.method = "vst", nfeatures = 5000) # find subset-specific HVGs
# sub.obj = ScaleData(sub.obj)
# sub.obj <- RunPCA(sub.obj, verbose = FALSE, weight.by.var = TRUE)
# ElbowPlot(sub.obj, ndims = 50)

#Idents(sub.obj) = sub.obj$condition

sub.obj <- RunUMAP(sub.obj, reduction = 'pca.corrected', dims = 1:30, n.neighbors = 50, min.dist = 0.1)

p1 = DimPlot(sub.obj, group.by = 'celltype', label = TRUE, repel = TRUE, raster = FALSE)

p2 = FeaturePlot(sub.obj, features = c('Foxa2', 'Pax6'))

p1 / p2

ggsave(filename = paste0(resDir, '/mouse_gastrulation_selectedCellTypes_umap_Foxa2_Pax6.pdf'), 
       width = 12, height = 12)

saveRDS(sub.obj, file = paste0(RdataDir, 'seuratObject_EmbryoAtlasData_subset_celltypes_FoxA2.Pax6.rds'))

#sub.obj = bb
##########################################
# test the umap with  only TFs and signaling molecules
##########################################
tfs_sps = unique(c(tfs, sps))

mm = intersect(which(!is.na(match(tfs_sps, rownames(aa)))), which(!is.na(match(tfs_sps, rownames(sub.obj)))))

xx = ScaleData(sub.obj, features = tfs_sps[mm])
xx[['umap.correctd']] = xx[['umap']]

xx <- RunPCA(xx, verbose = FALSE,  features = rownames(xx), weight.by.var = TRUE)
ElbowPlot(xx, ndims = 50)
xx <- RunUMAP(xx, reduction = 'pca', dims = 1:30, n.neighbors = 50, min.dist = 0.1)

p1 = DimPlot(xx, group.by = 'celltype', label = TRUE, repel = TRUE, raster = FALSE)

p2 = FeaturePlot(xx, features = c('Foxa2', 'Pax6'))

p1 / p2


ggsave(filename = paste0(resDir, '/mouse_gastrulation_selectedCellTypes_tfs_umap_Foxa2_Pax6.pdf'), 
       width = 12, height = 12)


saveRDS(xx, file = paste0(RdataDir, 
                          'seuratObject_EmbryoAtlasData_subset_celltypes_FoxA2.Pax6_umap_tfs_Chan2019.rds'))

##########################################
# processe the mNTO and embryo data  using only TFs and SPs
##########################################
ref = readRDS(file = paste0(RdataDir, 
                           'seuratObject_EmbryoAtlasData_subset_celltypes_FoxA2.Pax6_umap_tfs_Chan2019.rds'))

aa = readRDS(file = paste0(RdataDir, 
                           'seuratObj_clustersFiltered_umap_RAsamples_selectUMAPparam_clusters_4save.rds'))

aa$celltypes[which(aa$clusters == 2)] = 'Head'
aa$celltypes[which(aa$clusters == 3)] = 'pFP'
aa$celltypes[which(aa$clusters == 5)] = 'eNP'
aa$celltypes[which(aa$clusters == 1)] = 'c1'
aa$celltypes[which(aa$clusters == 7)] = 'NP'
aa$celltypes[which(aa$clusters == 6)] = 'FP'
aa$celltypes[which(aa$clusters == 4)] = 'c5'

aa$dataset = 'mNT'
aa$stage = aa$condition
aa$celltype = aa$celltypes
aa$celltype = paste0('mNT_', aa$celltype)

ref$dataset = 'ref'

tfs_sps = unique(c(tfs, sps))
mm = intersect(which(!is.na(match(tfs_sps, rownames(aa)))), 
               which(!is.na(match(tfs_sps, rownames(ref)))))
xx = subset(ref, features = tfs_sps[mm])
yy = subset(aa, features = tfs_sps[mm])

#DimPlot(yy, group.by = 'clusters', label = TRUE)
DimPlot(yy, group.by = 'celltype', label = TRUE)
DimPlot(xx, group.by = 'celltype', label = TRUE)

newxx = CreateSeuratObject(counts = xx@assays$originalexp@counts, assay = 'RNA', 
                           meta.data = xx@meta.data)

refs.merged = merge(yy, y = xx, add.cell.ids = c("mNT", "mouseGastrulation"), 
                    project = "RA_competence", merge.data = TRUE)

saveRDS(refs.merged, file = paste0(RdataDir, 
                                   'mergedSeuratObject_EmbryoAtlasData_subsetCelltypes_mNTO_tfs_Chan2019.rds'))


##########################################
# calculate the similarity between the mNTO cell types and those mouse embryo 
##########################################
refs.merged = readRDS(file =  paste0(RdataDir, 
                                   'mergedSeuratObject_EmbryoAtlasData_subsetCelltypes_mNTO_tfs.rds'))

ref.list <- SplitObject(refs.merged, split.by = "dataset")

ref.list <- lapply(X = ref.list, FUN = function(x) {
  x <- NormalizeData(x, normalization.method = "LogNormalize")
  x = FindVariableFeatures(x, nfeatures = 300)
  #x <- ScaleData(x, features = features.common, verbose = TRUE)
  #x <- RunPCA(x, features = features.common, verbose = FALSE)
})

#tfs_sel <- intersect(VariableFeatures(ref.list[[1]]), VariableFeatures(ref.list[[2]]))

tfs_sel = VariableFeatures(ref.list[[2]])
cat(length(tfs_sel), ' tfs and sps selected for correlation calculation \n')


#an_orthologs$tfs = FALSE
#an_orthologs$tfs[which(!is.na(match(toupper(an_orthologs$query), c(tfs, sps))))] = TRUE
avg.ax = AggregateExpression(refs.merged, features = tfs_sel, slot = 'data', group.by = "celltype")
avg.ax = data.frame(avg.ax$RNA)

cat(nrow(avg.ax), 'TFs used for correlation analysis\n')

avg.nt = avg.ax[, grep('mNT', colnames(avg.ax))]  
avg.me = avg.ax[, grep('mNT', colnames(avg.ax), invert = TRUE)]  

cort = psych::corr.test(avg.nt, avg.me, method = "spearman", 
                        adjust = "fdr", alpha = 0.05, ci = F)

range(cort$r)

cort$maxrow = apply(cort$r, 1, which.max)
cort$maxcol = apply(cort$r, 2, which.max)

# cluster and order labels
hcr = hclust(dist(cort$r), method = "ward.D2")
hcc = hclust(dist(t(cort$r)), method = "ward.D2")
hcr = hcr$labels[hcr$order]
hcc = hcc$labels[hcc$order]

# reshaping the correlations
plot_df = reshape2::melt(cort$r)
plot_df$Var1 = factor(plot_df$Var1, levels = rev(hcr))
plot_df$Var2 = factor(plot_df$Var2, levels = hcc)

# add pvalue and max cor infor
plot_df$padj = -log10(reshape2::melt(cort$p.adj+min(cort$p.adj[cort$p.adj>0])/10)$value)
plot_df$rowmax = apply(Reduce(cbind, lapply(names(cort$maxrow), 
                                            function(n) plot_df$Var1==n &
                                              plot_df$Var2==colnames(cort$r)[cort$maxrow[n]])), 
                       1, any)
plot_df$colmax = apply(Reduce(cbind, lapply(names(cort$maxcol), 
                                            function(n) plot_df$Var2==n &
                                              plot_df$Var1==rownames(cort$r)[cort$maxcol[n]])), 
                       1, any)
plot_df$markcol = plot_df$value>quantile(plot_df$value, 0.98)


# getting a colourscale where 0 is white in the middle, and intensity leveled by max(abs(value))
cols = colorRampPalette(c(rev(RColorBrewer::brewer.pal(9, "Blues")),
                          RColorBrewer::brewer.pal(9, "Reds")))(101)
#cols = colorRampPalette(c(RColorBrewer::brewer.pal(9, "Reds")))(101)
br = seq((min(cort$r)), max(abs(cort$r)), length.out = 101)
cols = cols[!(br>max(cort$r) | br<min(cort$r))]

levels_y = c('mNT.c1', 'mNT.Head', 'mNT.pFP', 
             'mNT.eNP', 'mNT.c5', 'mNT.FP', 'mNT.NP')


levels_y = levels_y[c(length(levels_y):1)]

ggplot() +
  geom_point(data = plot_df, mapping = aes(x = Var2, 
                                           y = factor(Var1, levels = levels_y), 
                                           fill = value), 
             shape = 21, size = 10) +
  #geom_point(data = plot_df[plot_df$rowmax,], mapping = aes(x = Var2, y = Var1, size = 30), 
  #           shape = "—", show.legend = F, colour = "grey10")+
  #geom_point(data = plot_df[plot_df$colmax,], mapping = aes(x = Var2, y = Var1, size = 30), 
  #           shape = "|", show.legend = F, colour = "grey10")+
  scale_x_discrete(expand = c(0,0.7)) +
  scale_y_discrete(expand = c(0,0.7)) +
  scale_fill_gradientn(breaks = signif(c(min(cort$r)+0.005, 0, max(cort$r)-0.005),2), 
                       #values = scales::rescale(c(min(br), 0, max(br))),
                       colours = cols) +
  labs(x = 'mouse', y = 'axolotl', fill = "Spearman's\nrho", size = "-log10\nadj. p-value")+
  theme_classic()+
  theme(axis.title = element_text(colour = "black", face = "bold", size = 14),
        axis.text = element_text(colour = "black", size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1.0, vjust = 1.0),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 10))

ggsave(paste0(resDir, "mNTO_mEmbryo_correlationAnalysis.pdf"), width=8, height=6, dpi=300)


##########################################
# try reference mapping
# similar code https://satijalab.org/seurat/articles/integration_mapping
##########################################
Test_Seurat_query_ref_mapping = FALSE 
if(Test_Seurat_query_ref_mapping){
  mapping_method = "seurat_query_ref_mapping"
  
  ref = readRDS(file = paste0(RdataDir, 
                              'seuratObject_EmbryoAtlasData_subset_celltypes_FoxA2.Pax6_umap_tfs.rds'))
  
  aa = readRDS(file = paste0(RdataDir, 
                             'seuratObj_clustersFiltered_umap_RAsamples_selectUMAPparam_clusters_4save.rds'))
  
  aa$celltypes[which(aa$clusters == 2)] = 'Head'
  aa$celltypes[which(aa$clusters == 3)] = 'pFP'
  aa$celltypes[which(aa$clusters == 5)] = 'eNP'
  aa$celltypes[which(aa$clusters == 1)] = 'c1'
  aa$celltypes[which(aa$clusters == 7)] = 'NP'
  aa$celltypes[which(aa$clusters == 6)] = 'FP'
  aa$celltypes[which(aa$clusters == 4)] = 'c5'
  
  aa$dataset = 'mNT'
  aa$stage = aa$condition
  aa$celltype = aa$celltypes
  aa$celltype = paste0('mNT_', aa$celltype)
  
  ref$dataset = 'ref'
  
  tfs_sps = unique(c(tfs, sps))
  mm = intersect(which(!is.na(match(tfs_sps, rownames(aa)))), 
                 which(!is.na(match(tfs_sps, rownames(ref)))))
  
  ref = subset(ref, features = tfs_sps[mm])
  aa = subset(aa, features = tfs_sps[mm])
  
  
  # pre-process dataset (without integration)
  ref <- NormalizeData(ref)
  ref <- FindVariableFeatures(ref, nfeatures = 1000)
  ref <- ScaleData(ref)
  ref <- RunPCA(ref)
  #ref <- FindNeighbors(ref, dims=1:30)
  #ref <- FindClusters(ref)
  ref = RunUMAP(ref, reduction = "pca", dims = 1:30, n.neighbors = 30, 
                min.dist = 0.1, return.model = TRUE) 
  
  DimPlot(ref, reduction = "umap", 
          group.by = c("celltype", "sample"), label = TRUE,
          repel = TRUE, raster=FALSE) 
  
  #ref <- RunUMAP(ref, dims = 1:30)
  #DimPlot(ref, group.by = c("celltype","tech"))
  
  #ElbowPlot(ref, ndims = 50, reduction = 'pca')
  
  #ref$labels = factor(paste0(ref$celltype, '_', ref$stage))
  ref$labels = ref$celltype
  
  query = subset(aa, downsample = 2000)
  
  DimPlot(query, group.by = c('condition', 'celltype'), label = TRUE)
  
  # In data transfer, Seurat has an option (set by default) to project the PCA structure of a reference 
  # onto the query, instead of learning a joint structure with CCA. 
  # We generally suggest using this option when projecting data between scRNA-seq datasets.
  anchors <- FindTransferAnchors(reference = ref, 
                                 query = query, 
                                 dims = 1:30,
                                 normalization.method = "LogNormalize",
                                 reference.assay = 'originalexp',
                                 query.assay = 'RNA', 
                                 #features = rownames(aa),
                                 reference.reduction = "pca",
                                 #max.features = 200,
                                 #k.anchor = 10,
                                 #reduction = "cca", 
                                 reduction = "pcaproject"
  )
  
  #saveRDS(anchors, file = paste0(RdataDir, '/cca_anchors.rds'))
  
  #pancreas.anchors <- FindTransferAnchors(reference = pancreas.ref, query = pancreas.query, dims = 1:30,
  #                                        reference.reduction = "pca")
  #anchors = readRDS( file = paste0(RdataDir, '/cca_anchors.rds'))
  
  #predictions <- TransferData(anchorset = pancreas.anchors, refdata = pancreas.ref$celltype, 
  # dims = 1:30)
  
  #pancreas.query <- AddMetaData(pancreas.query, metadata = predictions)
  # query = aa
  predictions <- TransferData(anchorset = anchors, refdata = ref$celltype, 
                              reference = ref,
                              query = query,
                              #weight.reduction = 'cca',
                              dims = 1:30)
  
  query$predicted.id = predictions$predicted.id 
  query$predicted.score = predictions$predicted.id.score
  
  
  p1 = DimPlot(query, reduction = "umap", 
               group.by = c("predicted.id", 'celltype'), label = TRUE,
               repel = TRUE, raster=FALSE) 
  p2 = FeaturePlot(query, features = 'predicted.score')
  
  p1
  
  ggsave(paste0(resDir, '/transfer_learning_seurat_pcaproject.ref_v3.pdf'), 
         width = 18, height = 8)
  
  
  
  ## visualize the query cells alongside our reference and didn't work well
  ## (MapQuery in Seurat didn't work well)
  query <- Seurat::MapQuery(anchorset = anchors,
                    reference = ref,
                    query = query,
                    #refdata = list(labels = "labels"),
                    refdata = list(celltype = "celltype"),
                    #transferdata.args = list(weight.reduction = 'rpca.ref'),
                    reference.reduction = "pca",
                    reduction.model = "umap")

  p1 <- DimPlot(ref, reduction = "umap", group.by = "celltype",
                label = TRUE, label.size = 3,
                repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
  p2 <- DimPlot(query, reduction = "ref.umap", 
                group.by = "predicted.celltype", label = TRUE, 
                label.size = 3 ,repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
  p1 + p2
  
  
}

##########################################
# try the data integration 
# running Seurat v5 https://satijalab.org/seurat/articles/integration_introduction
##########################################
Test_Seurat_dataIntegration = FALSE
if(Test_Seurat_dataIntegration){
  
  xx = CreateSeuratObject(counts = ref@assays$originalexp@counts, assay = 'RNA', 
                             meta.data = ref@meta.data)
  
  refs.merged = merge(aa, y = xx, add.cell.ids = c("mNT", "mouseGastrulation"), 
                      project = "RA_competence", merge.data = TRUE)
    
  #refs.merged[["RNA"]] <- split(refs.merged[["RNA"]], f = refs.merged$dataset)
  #ref.list
  #ref.list <- refs.merged
  
  refs.merged <- NormalizeData(refs.merged)
  refs.merged <- FindVariableFeatures(refs.merged, nfeatures = 1000)
  refs.merged <- ScaleData(refs.merged)
  refs.merged <- RunPCA(refs.merged)
  
  
  #rm(refs.merged)
  rm(xx)
  
  refs.merged <- RunUMAP(refs.merged, dims = 1:30, reduction = 'pca', n.neighbors = 50, 
                      min.dist = 0.2,
                      reduction.name = 'umap.unintegrated')
  
  DimPlot(refs.merged, reduction = 'umap.unintegrated', group.by=c('dataset','celltype'), 
          label = TRUE)
  
  saveRDS(refs.merged, file = paste0(RdataDir, 
                                     'mergedSeuratObject_EmbryoAtlasData_subsetCelltypes_mNTO_tfs_',
                                     'dataIntegration_test.rds'))
  
  
  #### test cca integration
  ref.list <- refs.merged
  ref.list <- IntegrateLayers(
    object = ref.list, method = CCAIntegration,
    orig.reduction = "pca", new.reduction = 'integrated.cca',
    verbose = FALSE)
  
  # re-join layers after integration
  ref.list[["RNA"]] <- JoinLayers(ref.list[["RNA"]])
  
  #ref.list <- FindNeighbors(ref.list, reduction = "integrated.cca", dims = 1:30)
  #ref.list <- FindClusters(ref.list, resolution = 1)
  
  ref.list <- RunUMAP(ref.list,dims = 1:30,reduction = 'integrated.cca', 
                      n.neighbors = 50, 
                      min.dist = 0.1)
  
  # Visualization
  DimPlot(ref.list, reduction = 'umap', group.by=c('dataset','celltype'), label = TRUE)
  
  ggsave(paste0(resDir, '/mouseEmbryo_mNTOs_dataIntegration_integrated.cca.pdf'), 
         width = 18, height = 8)
  
  ## test rpca
  ref.list <- refs.merged
  
  ref.list <- IntegrateLayers(
    object = ref.list, method = RPCAIntegration,
    orig.reduction = "pca", new.reduction = 'integrated.rpca',
    verbose = FALSE)
  
  # re-join layers after integration
  ref.list[["RNA"]] <- JoinLayers(ref.list[["RNA"]])
  ref.list <- RunUMAP(ref.list,dims = 1:30,reduction = 'integrated.rpca', 
                      n.neighbors = 50, 
                      min.dist = 0.1)
  # Visualization
  DimPlot(ref.list, reduction = 'umap', group.by=c('dataset','celltype'), label = TRUE)
  
  ggsave(paste0(resDir, '/mouseEmbryo_mNTOs_dataIntegration_integrated.rpca.pdf'), 
         width = 18, height = 8)
  
  
  ## test JointPCAIntegration
  ref.list <- refs.merged
  
  ref.list <- IntegrateLayers(
    object = ref.list, method = RPCAIntegration,
    orig.reduction = "pca", new.reduction = 'JointPCAIntegration',
    verbose = FALSE)
  
  # re-join layers after integration
  ref.list[["RNA"]] <- JoinLayers(ref.list[["RNA"]])
  ref.list <- RunUMAP(ref.list,dims = 1:30,reduction = 'JointPCAIntegration', 
                      n.neighbors = 50, 
                      min.dist = 0.1)
  # Visualization
  DimPlot(ref.list, reduction = 'umap', group.by=c('dataset', 'celltype'), label = TRUE)
  
  ggsave(paste0(resDir, '/mouseEmbryo_mNTOs_dataIntegration_integrated.JointPCAIntegration.pdf'), 
         width = 18, height = 8)
  
  
  ## test Harmony
  ref.list <- refs.merged
  
  ref.list <- IntegrateLayers(
    object = ref.list, method = RPCAIntegration,
    orig.reduction = "pca", new.reduction = 'HarmonyIntegration',
    verbose = FALSE)
  
  # re-join layers after integration
  ref.list[["RNA"]] <- JoinLayers(ref.list[["RNA"]])
  ref.list <- RunUMAP(ref.list,dims = 1:30, reduction = 'HarmonyIntegration', 
                      n.neighbors = 50, 
                      min.dist = 0.1)
  # Visualization
  DimPlot(ref.list, reduction = 'umap', group.by=c('dataset','celltype'), label = TRUE)
  
  ggsave(paste0(resDir, '/mouseEmbryo_mNTOs_dataIntegration_integrated.HarmonyIntegration.pdf'), 
         width = 18, height = 8)
  
  
  Idents(ref.list) <- "celltype"
  
  nk.markers <- FindConservedMarkers(ref.list, ident.1 = "NK", grouping.var = "stim", verbose = FALSE)
  head(nk.markers)
  
  Idents(ref.list) <- factor(
    Idents(ref.list),
    levels = c("pDC", "Eryth","Mk", "DC", "CD14 Mono", "CD16 Mono", "B Activated", "B", "CD8 T", "NK", "T activated", "CD4 Naive T", "CD4 Memory T"))
  
  markers.to.plot <- c("CD3D","CREM","HSPH1","SELL","GIMAP5","CACYBP","GNLY","NKG7","CCL5","CD8A","MS4A1","CD79A","MIR155HG","NME1","FCGR3A","VMO1","CCL2","S100A9","HLA-DQA1","GPR183","PPBP","GNG11","HBA2","HBB","TSPAN13","IL3RA","IGJ","PRSS57")
  DotPlot(ref.list, features = markers.to.plot, cols = c('blue', 'red'), dot.scale = 8, split.by = "stim") + RotatedAxis()
  
  
}


########################################################
########################################################
# Section II: check the BMP ligand expression and signal activity in scRNA-seq data
# and Pax6 vs FoxA2 transcript count ratio for 2xTetOn justification
########################################################
########################################################
aa = readRDS(file = paste0(RdataDir, 
                           'seuratObj_clustersFiltered_umap_RAsamples_selectUMAPparam_clusters_4save.rds'))

aa$celltypes[which(aa$clusters == 2)] = 'Head'
aa$celltypes[which(aa$clusters == 3)] = 'pFP'
aa$celltypes[which(aa$clusters == 5)] = 'eNP'
aa$celltypes[which(aa$clusters == 1)] = 'c1'
aa$celltypes[which(aa$clusters == 7)] = 'NP'
aa$celltypes[which(aa$clusters == 6)] = 'FP'
aa$celltypes[which(aa$clusters == 4)] = 'c5'

DimPlot(aa, group.by = c('clusters', 'celltypes'), label = TRUE, repel = TRUE)

FeaturePlot(aa, features = c('Bmp4', 'Bmp7', 'Bmp1', 'Bmp2', 'Bmp3', 'Bmp5'), ncol = 3)

ggsave(paste0(resDir, '/mNTOs_FeaturePlots_BMPs_ligandExpressions.pdf'), 
       width = 18, height = 10)

bmp_signature <- list(BMP_response = 
                        c("Id1", "Id2", "Id3", "Smad6", 'Tlx2', 'Prdm1', 'Prdm4')
                      )

aa <- UCell::AddModuleScore_UCell(
  aa, features = bmp_signature,
  ncores = 4
)

FeaturePlot(aa, features = "BMP_response_UCell", min.cutoff = 0.2) +
  scale_color_viridis_c(direction = -1)

ggsave(paste0(resDir, '/mNTOs_BMPs_responseUcell.pdf'), 
       width = 10, height = 6)



##########################################
# check the BMP activity in embryo 
##########################################
ref = readRDS(file = paste0(RdataDir, 'seuratObject_EmbryoAtlasData_subset_celltypes_FoxA2.Pax6.rds'))

p1 = DimPlot(ref, group.by = c( 'celltype'), label = TRUE, repel = TRUE)

p2 = FeaturePlot(ref, features = c('Foxa2', 'Pax6'))

p1 / p2

ggsave(paste0(resDir, '/mouseEmbryo_subsetCellTypes_FoxA2.Pax6.pdf'), 
       width = 14, height = 12)


celltype_sels = c('Epiblast', 'Caudal neurectoderm', 'Rostral neurectoderm', 
                  'Forebrain/Midbrain/Hindbrain')
mm = match(ref$celltype, celltype_sels)
ref = subset(ref, cells = colnames(ref)[which(!is.na(mm))])

ref = RunUMAP(ref, reduction = "pca.corrected", dims = 1:30, n.neighbors = 30, 
              min.dist = 0.1, return.model = TRUE) 

DimPlot(ref, reduction = "umap", 
        group.by = c("celltype"), label = TRUE,
        repel = TRUE, raster=FALSE) 

FeaturePlot(ref, features = c('Foxa2', 'Pax6'))

FeaturePlot(ref, features = c('Bmp4', 'Bmp7', 'Bmp1', 'Bmp2', 'Bmp3', 'Bmp5'), ncol = 3)

ggsave(paste0(resDir, '/mouse_Embryo_FeaturePlots_BMPs_ligandExpressions.pdf'), 
       width = 18, height = 10)

bmp_signature <- list(BMP_response = 
                        c("Id1", "Id2", "Id3", "Smad6", 'Tlx2', 'Prdm1', 'Prdm4')
)

ref <- UCell::AddModuleScore_UCell(
  ref, features = bmp_signature,
  ncores = 4
)

FeaturePlot(ref, features = "BMP_response_UCell", min.cutoff = 0.2) +
  scale_color_viridis_c(direction = -1)

ggsave(paste0(resDir, '/mouse_Embryo_BMPs_responseUcell.pdf'), 
       width = 10, height = 6)



##########################################
# calculate the 1:5 ratio of FoxA2 to Pax6 transgene concentration for 2xTetOn  
##########################################
p1 = FeatureScatter(aa, feature1 = "Pax6", feature2 = "Foxa2", group.by = "condition", 
                    smooth = FALSE, shuffle = TRUE)

p2 = FeatureScatter(aa, feature1 = "Pax6", feature2 = "Foxa2", group.by = "celltypes", 
                    smooth = FALSE)

## see help from https://github.com/satijalab/seurat/issues/3544
data <- FetchData(aa, vars = c('Pax6', 'Foxa2'), cells = colnames(aa)[which(aa$celltypes == 'Head')])

ratios = data[, 1]/data[, 2]
ratios = ratios[which(!is.na(ratios) & ratios != Inf)]


avgs = AggregateExpression(aa, features = c('Pax6', 'Foxa2'),  group.by = "celltypes", 
                           normalization.method = "LogNormalize",
                           scale.factor = 10000,
                           margin = 1)
avgs = data.frame(avgs$RNA)

ratios = (avgs[1, ]/(3600))/(avgs[2, ]/2100)

ratios = (avgs[1, ])/(avgs[2, ])

ratios = data.frame(celltype = names(ratios), ratio = t(ratios)[, 1])

ratios$celltype = factor(ratios$celltype, levels = c('c1', 'Head', 'eNP', 'pFP', 'c5', 'NP', 'FP'))

ggplot(data=ratios, aes(x=celltype, y=ratio, fill=celltype)) +
  geom_bar(stat="identity") +
  #geom_text(aes(label=condition), vjust=1.6, color="white", size=3.5)+
  #scale_fill_manual(values=cols_sel) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, size = 10, vjust = 0.4),
        axis.text.y = element_text(angle = 45, size = 10)) +
  labs( x = '', y = 'ratio of Pax6 to FoxA2' )

ggsave(filename = paste0(resDir, '/scRNAseq_RAsamples_Pax6_FoxA2_ratios.pdf'), 
       width = 8, height = 5)



### check the bulk data 
## transcript length
annots = read.delim('/groups/tanaka/People/current/jiwang/Genomes/mouse/mm10_ens/ens_BioMart_GRCm38.p6.txt', sep = '\t', 
                    header = TRUE)
annots = annots[which(annots$Gene.type == 'protein_coding' & 
                        annots$GENCODE.basic.annotation == 'GENCODE basic'), ]


ll_foxa2 = median(annots$Transcript.length..including.UTRs.and.CDS.[which(annots$Gene.name == 'Foxa2')])
ll_pax6 = median(annots$Transcript.length..including.UTRs.and.CDS.[which(annots$Gene.name == 'Pax6')])


load(file = paste0(resDir, '/RNAseq_timeSeries_sortedDay5_count_design_geneSymbol_dds.Rdata'))
fpm = fpm(dds, robust = TRUE)
fpm_sel = fpm[match(c('Pax6', 'Foxa2'), rownames(fpm)), ]

df = data.frame(sample = colnames(fpm_sel), pax6 = fpm_sel[1, ],
                foxa2 = fpm_sel[2, ], ratio = fpm_sel[1, ]/fpm_sel[2, ]/(ll_pax6/ll_foxa2))
#df$sample = rownames(df)

df = df[grep('_RA', df$sample), ]
df = df[grep('AF_|GFP', df$sample, invert = TRUE), ]

df$condition = sapply(df$sample, 
                      function(x){x = unlist(strsplit(as.character(x), '_')); paste0(x[-length(x)], collapse = '_')})

ggplot(data=df, aes(x=sample, y=ratio, fill=condition)) +
  geom_bar(stat="identity") +
  #geom_text(aes(label=condition), vjust=1.6, color="white", size=3.5)+
  #scale_fill_manual(values=cols_sel) +
  theme_classic() +
  geom_hline(yintercept = 5 , 
             color = "red", size=1.) + 
  theme(axis.text.x = element_text(angle = 90, size = 10, vjust = 0.4),
        axis.text.y = element_text(angle = 0, size = 10)) +
  labs( x = '', y = 'ratio of Pax6 to FoxA2' )

ggsave(filename = paste0(resDir, '/ElenaG_bulkRNAseq_Pax6_FoxA2_ratios.pdf'), 
       width = 16, height = 6)





