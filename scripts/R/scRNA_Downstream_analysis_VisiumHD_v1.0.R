#Tutorial
#https://satijalab.org/seurat/articles/visiumhd_analysis_vignette
library(Seurat)
library(dplyr)
library(Matrix)
library(tidyverse)
library(ggplot2)
library("readxl")
library(hdf5r)
library(arrow)
options(future.globals.maxSize = 8000 * 1024^2)#o set it to 8GB
################# SETTING VARIABLES ##############################################
orig <- getwd()
srcRaw <- paste(orig,"04_integrated","25.07.2025",sep = "/")
today <- Sys.Date() %>% format(., format="%d.%m.%Y")
#Create output folders to save all the files
output.path <- paste(orig,"05_DownstreamAnalysis",today,sep = "/")
dir.create(output.path,recursive = TRUE)
proj.name <- "st_Covid_multiomics"
specie<- "hsa" # homo sapiens "hsa" or mus musculus "mmu"
seu_integrated <- "st_Covid_multiomics.preEAT.integratedbySamples_25.07.2025.rds"
#seu_integrated <- "st_Covid_multiomics.preEAT.integratedbySlide_25.07.2025.rds"
clu <- c(0.5)
################# SETTING VARIABLES ##############################################

#added the last row to the color vector
custom_colors <- c(
  '#FFC312','#C4E538','#12CBC4','#FDA7DF','#ED4C67',
  '#F79F1F','#A3CB38','#1289A7','#D980FA','#B53471',
  '#EE5A24','#009432','#0652DD','#9980FA','#833471',
  '#EA2027','#006266','#1B1464','#5758BB','#6F1E51',
  '#40407a','#706fd3','#f7f1e3','#34ace0','#33d9b2',
  '#2c2c54','#474787','#aaa69d','#227093','#218c74',
  '#ff5252','#ff793f','#d1ccc0','#ffb142','#ffda79',
  '#b33939','#cd6133','#84817a','#cc8e35','#ccae62',
  '#e8e0d8','#fcf8f2','#eae4b7','#79958a','#345146'
)

#######################    FUNCTIONS      ######################################
PlotBarplots <- function(data, x, group, plottype = c("fill","stack","dodge"), colvec){
  
  dat <- aggregate(list("Frequency" = data[[group]]), data[c(group,x)], FUN = length)
  
  p2.data <- ggplot(dat, aes(fill=Sample, y=Frequency, x=integrated_snn_res.0.3)) +
    geom_bar(position=plottype, stat="identity") +
    scale_fill_manual("legend", values = colvec)
  p2.data
}
save_plot <- function(path=output.path, plot=NULL, plot_name=NULL){
  plot_name <- paste0(paste(plot_name,today,sep = "_"), ".pdf")
  ggsave(filename= plot_name , plot=plot, path=path, width = 14, height = 8, dpi = 300) 
}
#######################    FUNCTIONS      ######################################



#################    READ SEURAT OBJECT     ####################################
#Read seurat object list all samples
integrated <- readRDS(paste(srcRaw,"IntegratedBy_Samples", seu_integrated,sep = "/"))
#UNCOMMENT IF YOU WANT TO ADD OBJECT LIST OF PREVIOUS SEURAT VERSIONS
#Read Previous object list as well to be added to the new samples
#obj.list.previous <- readRDS("/Users/yamilmac/Documents/Projects/UKSH scRNAseq/Server Files/scRNAseq Analysis/Köhl/sc_Köhl_mouse/Samyr_normlist_noDub_09.06.2023.rds")
format(object.size(integrated), units = "Mb")
#################    READ SEURAT OBJECT     ####################################



# Setting default assay changes between 8um and 16um binning
Assays(integrated)
DefaultAssay(integrated) <- "SCT"


vln.plot <- VlnPlot(integrated, features = "nCount_Spatial", pt.size = 0) + theme(axis.text = element_text(size = 18)) + NoLegend()
count.plot <- SpatialFeaturePlot(integrated, features = "nCount_Spatial",image.scale = "hires") + theme(legend.position = "top")
vln.plot | count.plot


###################            VIZUALIZE DATA           ########################
output.path.plots.general <- paste(output.path, "01_General",sep = "/")
dir.create(output.path.plots.general,recursive = TRUE)
#Extract the umap reduction name used
redu <- names(integrated@reductions) %>% grep(., pattern= "umap.integrated" , value = T)
p <- DimPlot(integrated,
             reduction = redu,
             group.by = "Samples",
             cols=custom_colors,raster = FALSE, label = T,repel = T) + 
  ggtitle(label = "UMAP group by Samples") 
save_plot(path = output.path.plots.general, plot_name = "UmapClusteringSamples",plot = p)
p <- DimPlot(integrated,
             reduction = redu,
             split.by = "Samples",
             cols=custom_colors,raster = FALSE, label = T) + 
  ggtitle(label = "UMAP split by Samples") 
save_plot(path = output.path.plots.general, plot_name = "UmapClusteringSamples_split",plot = p)
p = DimPlot(integrated,
            reduction = redu,
            split.by = "Age",
            label=TRUE,
            cols=custom_colors,
            repel = TRUE,
            raster = FALSE) + 
  ggtitle(label = "UMAP split by Age") 
save_plot(path = output.path.plots.general, plot_name = "UmapClusteringAgeSplit",plot = p)

p = DimPlot(integrated,
            reduction = redu,
            split.by = "Sex",
            label=TRUE,
            cols=custom_colors,
            repel = TRUE,
            raster = FALSE) + 
  ggtitle(label = "UMAP split by Sex") 
save_plot(path = output.path.plots.general, plot_name = "UmapClusteringSexSplit",plot = p)


p  <- DimPlot(integrated,
            reduction = redu,
            group.by = "integrated.clusters.res.0.5.harmony.Samples",
            label=TRUE,
            cols=custom_colors,
            repel = TRUE,
            raster = FALSE) + 
  ggtitle(label = "UMAP group by Clusters") 
p2 <- SpatialDimPlot(integrated, group.by = "integrated.clusters.res.0.5.harmony.Samples",label = T, repel = T, label.size = 8, image.scale = "hires") &NoLegend()
p3 <- p | p2
plot_name <- paste0(paste("Umap_HE_Clusters",today,sep = "_"), ".pdf")
ggsave(filename= plot_name , plot=p3, path=output.path.plots.general, width = 30, height = 10, dpi = 300) 





#Extract the umap reduction name used
name.ident <- names(integrated@meta.data) %>% grep(., pattern= "^integrated.clusters*" , value = T)
#Plot number of cells per cluster
dat <- aggregate(list("Frequency" = integrated@meta.data[[name.ident]]), 
                 integrated@meta.data[c(name.ident)],
                 FUN = length)
colnames(dat) <- c("X","Frequency")
rownames(dat) <- dat$X
dat <- dat[order(as.numeric(rownames(dat))), , drop = FALSE]


g<- ggplot(dat, aes( x=reorder(X,-Frequency), y=Frequency))
g  <- g + geom_col()+
  geom_text(aes(label = Frequency, vjust= -0.5),size=3)+
  labs(title="Distribution of cells per cell cluster", 
       subtitle=paste0("Resolution: ",clu),
       x="Cluster",
       y="Cells",
       caption= paste0("Date of render: ",today))
save_plot(path = output.path.plots.general, plot_name = paste0("CellDistributionPerCluster_res",clu), plot = g)


#Plot distribution of sample within each cell cluster
p2.data <- list()
library(stringr)
for (res in clu){ 
  #name.ident <- "integrated.clusters.harmony.Sample"
  dat <- aggregate(list("Frequency" = integrated@meta.data[["Samples"]]), integrated@meta.data[c("Samples",name.ident)], FUN = length)
  
  #split the sample name to further order it
  dat$Sample <- paste("Samples",dat$Samples,sep = "_")
  colnames(dat) <- c("Samples","X","Frequency")
  p2.data[[paste0("res_",res)]] <- ggplot(dat,aes(fill=Samples, y=Frequency, x=X)) +
    geom_bar(position="fill", stat="identity") +
    scale_fill_manual("legend", values = custom_colors) +
    labs(title="Distribution of Samples within each cell cluster", 
         subtitle=paste0("Resolution: ",res),
         x="Cluster",
         y="Samples",
         caption= paste0("Date of render: ",today)
    )
  save_plot(path = output.path.plots.general, plot_name = paste0("SampleDistributionPerCluster_res",res), plot = p2.data[[paste0("res_",res)]])
  
}


p2.data <- list()
library(stringr)
for (res in clu){ 
  #name.ident <- "integrated.clusters.harmony.Samples"
  dat <- aggregate(list("Frequency" = integrated@meta.data[["Sex"]]), integrated@meta.data[c("Sex",name.ident)], FUN = length)
  
  #split the sample name to further order it
  dat$Samples <- paste("Sample",dat$Samples,sep = "_")
  colnames(dat) <- c("Sample","X","Frequency")
  p2.data[[paste0("res_",res)]] <- ggplot(dat,aes(fill=Sample, y=Frequency, x=X)) +
    geom_bar(position="fill", stat="identity") +
    scale_fill_manual("legend", values = custom_colors) +
    labs(title="Distribution of sample within each cell cluster", 
         subtitle=paste0("Resolution: ",res),
         x="Cluster",
         y="Sample",
         caption= paste0("Date of render: ",today)
    )
  save_plot(path = output.path.plots.general, plot_name = paste0("SexDistributionPerCluster_res",res), plot = p2.data[[paste0("res_",res)]])
  
}
###################            VIZUALIZE DATA           ########################






#############   Identifying spatially-defined tissue domains     ###############
#spatial data enables cells to be defined not just by their neighborhood, 
#but also by their broader spatial context.
#If not installed run this lines
if (!requireNamespace("Banksy", quietly = TRUE)) {
  remotes::install_github("prabhakarlab/Banksy@devel")
}
library(SeuratWrappers)
library(Banksy)


#k_geom : Local neighborhood size. Larger values will yield larger domains
#lambda : Influence of the neighborhood. Larger values yield more spatially coherent domains

integrated <- RunBanksy(integrated,
                    lambda = 0.8, verbose = TRUE,
                    assay = "SCT", slot = "data", features = "variable",
                    k_geom = 100
)

DefaultAssay(integrated) <- "BANKSY"
integrated <- RunPCA(integrated, assay = "BANKSY", reduction.name = "pca.banksy", features = rownames(integrated), npcs = 30)
integrated <- FindNeighbors(integrated, reduction = "pca.banksy", dims = 1:30)
integrated <- FindClusters(integrated, cluster.name = "banksy_cluster", resolution = 0.3)
integrated <- RunUMAP(integrated, dims = 1:30, reduction = "pca.banksy", reduction.name = paste("umap","integrated","BANKSY",sep = "."))
integrated <- RunTSNE(integrated, dims = 1:30, reduction = "pca.banksy", reduction.name = paste("tsne","integrated","BANKSY",sep = "."))


Idents(integrated) <- "banksy_cluster"
p  <- DimPlot(integrated,
              reduction = paste("umap","integrated","BANKSY",sep = "."),
              group.by = "banksy_cluster",
              label=TRUE,
              cols=custom_colors,
              repel = TRUE,
              raster = FALSE) + 
  ggtitle(label = "UMAP group by Clusters [BANKSY]") 
p2 <- SpatialDimPlot(integrated, group.by = "banksy_cluster",label = T, repel = T, label.size = 8, image.scale = "hires") & NoLegend()
p3 <- p | p2
plot_name <- paste0(paste("Umap_HE_Clusters_BANKSY",today,sep = "_"), ".pdf")
ggsave(filename= plot_name , plot=p3, path=output.path.plots.general, width = 30, height = 10, dpi = 300) 


banksy_cells <- CellsByIdentities(integrated)
banksy_cells_sub <- banksy_cells[1]
p <- SpatialDimPlot(integrated, 
                    cells.highlight = banksy_cells_sub[setdiff(names(banksy_cells_sub), "NA")], 
                    cols.highlight = c("#FFFF00", "grey50"), 
                    facet.highlight = T,
                    combine = T,
                    image.scale = "hires") + NoLegend()
p


#############   Identifying spatially-defined tissue domains     ###############





grep(pattern = "IL6",x = rownames(integrated[["Spatial"]]$data))

rownames(integrated[["Spatial"]]$data)[6588]



DefaultAssay(integrated) <- "Spatial"
SpatialFeaturePlot(integrated, features = "IL6",image.scale = "hires", slot = "data",image.alpha = 0,min.cutoff = "q70") + ggtitle("IL6")

VlnPlot(integrated, features = "IL6", pt.size = 0) + theme(axis.text = element_text(size = 18)) + NoLegend()














# switch spatial resolution to 16um from 8um
DefaultAssay(object_s1) <- "Spatial"
p1 <- SpatialFeaturePlot(object_s1, features = "HCN1",pt.size.factor = 4, image.scale = "lowres") + ggtitle("KRT1 expression (8um)")
p1 






# switch to full dataset
DefaultAssay(object_s1) <- "Spatial"
Idents(object_s1) <- "seurat_cluster"
p2 <- DimPlot(object_s1, reduction = "umap", label = T) + ggtitle("UMAP") + theme(legend.position = "bottom")


p2






#visualize the unsupervised clusters based on their spatial location. 
SpatialDimPlot(object_s1, label = T, repel = T, label.size = 4, image.scale = "lowres")


levels(unique(object_s1$seurat_cluster))
#plot the spatial location of different clusters individually. 
Idents(object_s1) <- "seurat_cluster"
#cells <- CellsByIdentities(object_s1, idents = unique(object_s1$seurat_cluster) )
cells <- CellsByIdentities(object_s1, idents = levels(unique(object_s1$seurat_cluster)) )

p <- SpatialDimPlot(object_s1,
                    cells.highlight = cells[setdiff(names(cells), "NA")],
                    cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T, image.scale = "lowres") + NoLegend()
p










#Identifying spatially-defined tissue domains
library(SeuratWrappers)
library(Banksy)
#k_geom : Local neighborhood size. Larger values will yield larger domains
#lambda : Influence of the neighborhood. Larger values yield more spatially coherent domains
object_s1 <- RunBanksy(object_s1,
                       lambda = 0.8, verbose = TRUE,
                       assay = "Spatial", slot = "data", features = "variable",
                       k_geom = 50
)



DefaultAssay(object_s1) <- "BANKSY"
object_s1 <- RunPCA(object_s1, assay = "BANKSY", reduction.name = "pca.banksy", features = rownames(object_s1), npcs = 30)
object_s1 <- FindNeighbors(object_s1, reduction = "pca.banksy", dims = 1:30)
object_s1 <- FindClusters(object_s1, cluster.name = "banksy_cluster", resolution = 0.5)
Idents(object_s1) <- "banksy_cluster"
p <- SpatialDimPlot(object_s1, group.by = "banksy_cluster", label = T, repel = T, label.size = 4)
p


banksy_cells <- CellsByIdentities(object_s1)
p <- SpatialDimPlot(object_s1, cells.highlight = banksy_cells[setdiff(names(banksy_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T) + NoLegend()
p







#Integration with scRNA-seq data (deconvolution)
if (!requireNamespace("spacexr", quietly = TRUE)) {
  devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
}
library(spacexr)



#READ COVID scRNAseq data
ref_covid <- readRDS("/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/scRNAseq Analysis/COVID/cov.integrated_od_markers_23.08.2023_NEWMETA_anno.rds")




Idents(ref_covid) <- "Anno_35_awesome_short"
counts <- ref_covid[["RNA"]]$counts
cluster <- as.factor(ref_covid$Anno_35_awesome_short)
nUMI <- ref_covid$nCount_RNA
levels(cluster) <- gsub("/", "-", levels(cluster))
cluster <- droplevels(cluster)

# create the RCTD reference object
reference <- Reference(counts, cluster, nUMI)

counts_hd <- object_s1[["Spatial"]]$counts
cortex_cells_hd <- colnames(object_s1[["Spatial"]])
coords <- GetTissueCoordinates(object_s1)[cortex_cells_hd, 1:2]

# create the RCTD query object
query <- SpatialRNA(coords, counts_hd, colSums(counts_hd))


# run RCTD
RCTD <- create.RCTD(query, reference, max_cores = 28)
RCTD <- run.RCTD(RCTD, doublet_mode = "doublet")
# add results back to Seurat object
object_s1 <- AddMetaData(object_s1, metadata = RCTD@results$results_df)







Idents(object_s1) <- "first_type"

# now we can spatially map the location of any scRNA-seq cell type
# start with Layered (starts with L), excitatory neurons in the cortex
cells <- CellsByIdentities(object_s1)
excitatory_names <- names( table(ref_covid$Anno_35_awesome_short))
p <- SpatialDimPlot(object_s1, cells.highlight = cells[excitatory_names], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T, ncol = 4)
p

#We can now look for associations between the scRNA-seq labels of individual bins, and their tissue domain identity (as assigned by BANKSY). 
#By asking which domains the excitatory neuron cells fall in, we can rename the BANKSY clusters as neuronal layers:
plot_cell_types <- function(data, label) {
  p <- ggplot(data, aes(x = get(label), y = n, fill = first_type)) +
    geom_bar(stat = "identity", position = "stack") +
    geom_text(aes(label = ifelse(n >= min_count_to_show_label, first_type, "")), position = position_stack(vjust = 0.5), size = 2) +
    xlab(label) +
    ylab("# of Spots") +
    ggtitle(paste0("Distribution of Cell Types across ", label)) +
    theme_minimal()
}

cell_type_banksy_counts <- object_s1[[]] %>%
  dplyr::filter(first_type %in% excitatory_names) %>%
  dplyr::count(first_type, banksy_cluster)

min_count_to_show_label <- 20

p <- plot_cell_types(cell_type_banksy_counts, "banksy_cluster")
p

