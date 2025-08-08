#Tutorial
#https://satijalab.org/seurat/articles/visiumhd_analysis_vignette
#https://github.com/satijalab/seurat-wrappers/blob/master/docs/banksy.md#spatial-data-integration-with-harmony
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
#srcRaw <- paste(orig,"04_integrated","25.07.2025",sep = "/")
today <- Sys.Date() %>% format(., format="%d.%m.%Y")
#Create output folders to save all the files
output.path <- paste(orig,"05_DownstreamAnalysis",today,sep = "/")
dir.create(output.path,recursive = TRUE)
proj.name <- "st_Covid_multiomics"
specie<- "hsa" # homo sapiens "hsa" or mus musculus "mmu"
seu_integrated <- "st_Covid_multiomics.merged_od_norm.25.07.2025.rds"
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

read_spatial_object <- function(main_path=NULL, img_resolution="lowres"){
  
  #READ OBJECT
  if(img_resolution=="highres"){
    #READ spatial information in highresolution
    img <- Read10X_Image(image.dir = paste(main_path,"spatial",sep = "/") ,
                         image.name = "tissue_hires_image.png")
    
  }else if(img_resolution=="lowres"){
    #READ spatial information in highresolution
    img <- Read10X_Image(image.dir = paste(main_path,"spatial",sep = "/") ,
                         image.name = "tissue_lowres_image.png")
  }
  
  obj <- Load10X_Spatial(data.dir = main_path, image = img)
  
  return(obj)
}
#######################    FUNCTIONS      ######################################



######################      READING VISIUM DATA     ############################

orig <- getwd()
######      READING SLIDE 1     ###############
#data_path <- paste(orig, "outs/binned_outputs", sep = "/")
data_path <- "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/E-MTAB-14669/Slide1"
list.files(data_path)# Should show filtered_feature_bc_matrix.h5


object_s1 <- read_spatial_object(main_path = data_path,img_resolution = "highres" )
#Processing Slide1

######      READING SLIDE 2     ###############
#data_path <- paste(orig, "outs/binned_outputs", sep = "/")
data_path <- "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/E-MTAB-14669/Slide2"
list.files(data_path)# Should show filtered_feature_bc_matrix.h5


object_s2 <- read_spatial_object(main_path = data_path,img_resolution = "highres" )
#Processing Slide1
######################      READING VISIUM DATA     ############################



#################      ADDING METADATA TO THE OBJECT ###########################

#Adding metadata to de object
metadata <- object_s1@meta.data
metadata$Barcode <- rownames(metadata)

#Read tissue metadata to obtain the name of the samples
df_meta_samples <- read.csv(file = "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/metadata/Samples_slide1_metadata.csv")
meta_data <- dplyr::left_join(metadata, df_meta_samples, by="Barcode")

object_s1 <- AddMetaData(object_s1, metadata = meta_data$Samples,col.name = "Samples")


#Adding metadata to de object
metadata <- object_s2@meta.data
metadata$Barcode <- rownames(metadata)

#Read tissue metadata to obtain the name of the samples
df_meta_samples <- read.csv(file = "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/metadata/Samples_slide2_metadata.csv")
meta_data <- dplyr::left_join(metadata, df_meta_samples, by="Barcode")

object_s2 <- AddMetaData(object_s2, metadata = meta_data$Samples,col.name = "Samples")





p1 <- SpatialPlot(object_s1, group.by = "Samples") + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p2 <- SpatialPlot(object_s2, group.by = "Samples") + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p1 | p2


#adding the rest of the metadata
new.meta <- read.csv(file = "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/metadata/SampleInformation_mod.csv")
metadata <- object_s1@meta.data
meta_data <- dplyr::left_join(metadata, new.meta, by="Samples")

object_s1 <- AddMetaData(object_s1, metadata = meta_data)
#object_s1@meta.data <- meta_data

metadata <- object_s2@meta.data
meta_data <- dplyr::left_join(metadata, new.meta, by="Samples")

object_s2 <- AddMetaData(object_s2, metadata = meta_data)
#object_s2@meta.data <- meta_data


p1 <- SpatialPlot(object_s1, group.by = "Samples" ) + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p2 <- SpatialPlot(object_s2, group.by = "Disease.Staging") + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p1 | p2

#################      ADDING METADATA TO THE OBJECT ###########################


obj.list <- list("Slide1"= object_s1,
            "Slide2"= object_s2)



################# MERGING OBJECTS WITHOUT INTEGRATION  #########################
#Merging the Seurat list samples
aux <- obj.list[-1] #will remove the first seurat object 
cell_id <- names(obj.list) #NAmes of the samples for future index id
merged_obj <- merge(obj.list[[1]], y = aux , add.cell.ids = cell_id, project = proj.name,  merge.data = TRUE)
#If not proceeding with integration, rejoin the layers after merging.
merged_obj[["Spatial"]] <- JoinLayers(merged_obj[["Spatial"]])
Layers(merged_obj[["Spatial"]])
rm(aux)
#Save the merged object
merged_file_path <- paste(output.path,paste0(proj.name,".merged.highres.",today,".rds"),sep="/")
sprintf("Saving integrated object in: %s",merged_file_path)
saveRDS(merged_obj, file=merged_file_path)
################# MERGING OBJECTS WITHOUT INTEGRATION  #########################
rm(obj.list)
#Low res
merged_obj <- readRDS("/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/05_DownstreamAnalysis/28.07.2025/st_Covid_multiomics.merged_od_norm.lowres.28.07.2025.rds")
#High res
#merged_obj <- readRDS("/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/05_DownstreamAnalysis/28.07.2025/st_Covid_multiomics.merged_od_norm.highres.28.07.2025.rds")


################# PROCESS DATA BASED ON PAPER    ###############################

merged_obj <- NormalizeData(merged_obj)


SpatialFeaturePlot(merged_obj, features = "IL6", image.scale = "hires") + ggtitle("IL6 expression (8um)")
SpatialFeaturePlot(merged_obj, features = "TNF", image.scale = "hires") + ggtitle("TNF expression (8um)")


# note that data is already normalized
DefaultAssay(merged_obj) <- "Spatial"
merged_obj <- FindVariableFeatures(merged_obj)
merged_obj <- ScaleData(merged_obj)
# we select 50,0000 cells and create a new 'sketch' assay
merged_obj <- SketchData(
  object = merged_obj,
  ncells = 50000,
  method = "LeverageScore",
  sketched.assay = "sketch",
  features = VariableFeatures(merged_obj)
)



# switch analysis to sketched cells
DefaultAssay(merged_obj) <- "sketch"

# perform clustering workflow
merged_obj <- FindVariableFeatures(merged_obj)
merged_obj <- ScaleData(merged_obj)
merged_obj <- RunPCA(merged_obj, assay = "sketch", reduction.name = "pca.sketch")
merged_obj <- FindNeighbors(merged_obj, assay = "sketch", reduction = "pca.sketch", dims = 1:50)
merged_obj <- FindClusters(merged_obj, cluster.name = "seurat_cluster.sketched", resolution = 0.5,algorithm = 4)
merged_obj <- RunUMAP(merged_obj, reduction = "pca.sketch", reduction.name = "umap.sketch", return.model = T, dims = 1:50)




#Now we can project the cluster labels, and dimensional reductions (PCA and UMAP) 
#that we learned from the 50,000 sketched cells - to the entire dataset, using the ProjectData function.
merged_obj <- ProjectData(
  object = merged_obj,
  assay = "Spatial",
  full.reduction = "full.pca.sketch",
  sketched.assay = "sketch",
  sketched.reduction = "pca.sketch",
  umap.model = "umap.sketch",
  dims = 1:50,
  refdata = list(seurat_cluster.projected = "seurat_cluster.sketched")
)

#Save the merged object
merged_file_path <- paste(output.path,paste0(proj.name,".merged.norm.highres.",today,".rds"),sep="/")
sprintf("Saving integrated object in: %s",merged_file_path)
saveRDS(merged_obj, file=merged_file_path)
################# PROCESS DATA BASED ON PAPER    ###############################
merged_obj <- readRDS("/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/05_DownstreamAnalysis/28.07.2025/st_Covid_multiomics.merged.norm.highres.28.07.2025.rds")



#We can visualize the clustering results for the sketched cells, as well as the projected clustering results for the full dataset:
DefaultAssay(merged_obj) <- "sketch"
Idents(merged_obj) <- "seurat_cluster.sketched"
p1 <- DimPlot(merged_obj, reduction = "umap.sketch", label = T,) + ggtitle("Sketched clustering (50,000 cells)") + theme(legend.position = "bottom")

# switch to full dataset
DefaultAssay(merged_obj) <- "Spatial"
Idents(merged_obj) <- "seurat_cluster.projected"
p2 <- DimPlot(merged_obj, reduction = "full.umap.sketch", label = T) + ggtitle("Projected clustering (full dataset)") + theme(legend.position = "bottom")

p3 <- p1 | p2  

plot_name <- paste0("UMAP_projected_clusters_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)


DefaultAssay(merged_obj) <- "Spatial"
p4 <- SpatialDimPlot(merged_obj, group.by = "seurat_cluster.projected",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1") & NoLegend()
p5 <- SpatialDimPlot(merged_obj, group.by = "seurat_cluster.projected",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1.2") & NoLegend()

p3 <- p2 | p4  | p5
plot_name <- paste0("UMAP_Spatial_projected_clusters_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)







#################    SUBSETING pre-EAT SAMPLES     #############################
preEAT_obj <- subset(merged_obj, subset= Disease.Staging =="pre-EAT")


p1 <- DimPlot(preEAT_obj, reduction = "full.umap.sketch", label = T) + theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=10)))

DefaultAssay(preEAT_obj) <- "Spatial"
p4 <- SpatialDimPlot(preEAT_obj, group.by = "seurat_cluster.projected",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1") & NoLegend()
p5 <- SpatialDimPlot(preEAT_obj, group.by = "seurat_cluster.projected",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1.2") & NoLegend()

p3 <- p1 | p4  | p5
plot_name <- paste0("UMAP_Spatial_preEAT_obj_projected_clusters_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)


#Save the merged object
#merged_file_path <- paste(output.path,paste0(proj.name,".preEAT.merged_od_norm.",today,".rds"),sep="/")
#sprintf("Saving integrated object in: %s",merged_file_path)
#saveRDS(preEAT_obj.list, file=merged_file_path)
#################    SUBSETING pre-EAT SAMPLES     #############################



################# PROCESS DATA BASED ON PAPER    ###############################
preEAT_obj <- NormalizeData(preEAT_obj)

# note that data is already normalized
DefaultAssay(preEAT_obj) <- "Spatial"
# perform clustering workflow
preEAT_obj <- FindVariableFeatures(preEAT_obj)
preEAT_obj <- ScaleData(preEAT_obj)
preEAT_obj <- RunPCA(preEAT_obj, assay = "Spatial", reduction.name = "pca")
preEAT_obj <- FindNeighbors(preEAT_obj, assay = "Spatial", reduction = "pca", dims = 1:50)
preEAT_obj <- FindClusters(preEAT_obj, cluster.name = "seurat_cluster.preEAT_obj", resolution = 0.5,algorithm = 4)
preEAT_obj <- RunUMAP(preEAT_obj, reduction = "pca", reduction.name = "umap.preEAT_obj", return.model = T, dims = 1:50)
################# PROCESS DATA BASED ON PAPER    ###############################


p1 <- DimPlot(preEAT_obj, reduction = "umap.preEAT_obj",group.by = "seurat_cluster.preEAT_obj", label = T) + theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=10)))

DefaultAssay(preEAT_obj) <- "Spatial"
p4 <- SpatialDimPlot(preEAT_obj, group.by = "seurat_cluster.preEAT_obj",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1", pt.size.factor = 4) & NoLegend()
p5 <- SpatialDimPlot(preEAT_obj, group.by = "seurat_cluster.preEAT_obj",label = T, repel = T, label.size = 8,  image.scale = "hires", images="slice1.2", pt.size.factor = 4) & NoLegend()

p3 <- p1 | p4  | p5
plot_name <- paste0("UMAP_NORM_Spatial_preEAT_obj_projected_clusters_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)



Idents(preEAT_obj) <- "seurat_cluster.preEAT_obj"
cells <- CellsByIdentities(preEAT_obj)
p1 <- SpatialDimPlot(preEAT_obj, cells.highlight = cells[setdiff(names(cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T,image.scale = "hires", images = "slice1",image.alpha = 0.1,pt.size.factor = 4) + NoLegend()
p2 <- SpatialDimPlot(preEAT_obj, cells.highlight = cells[setdiff(names(cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T,image.scale = "hires", images = "slice1.2",image.alpha = 0.1,pt.size.factor = 4) + NoLegend()

p3 <- p1 |p2
#p
plot_name <- paste0("CellsByIdentities_preEAT_obj_Slice1_Slice2_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 600)






#We can also find and visualize the top gene expression markers for each cluster:

# Order clusters by similarity
DefaultAssay(preEAT_obj) <- "Spatial"
Idents(preEAT_obj) <- "seurat_cluster.preEAT_obj"
preEAT_obj <- BuildClusterTree(preEAT_obj, assay = "Spatial", reduction = "umap.preEAT_obj", reorder = T)

markers <- FindAllMarkers(preEAT_obj, assay = "Spatial", only.pos = TRUE)
#markers %>%
#  group_by(cluster) %>%
#  dplyr::filter(avg_log2FC > 1) %>%
#  slice_head(n = 5) %>%
#  ungroup() -> top5

top5 <-  markers %>% group_by(cluster) %>% arrange(p_val_adj, desc(avg_log2FC)) %>%  slice_head(n = 5)
df_name <- paste0("Top5_FindAllMarkers_preEAT_obj_",today,".xlsx")
writexl::write_xlsx(top5,
                    path = paste(output.path,df_name ,sep = "/"))

object_subset <- preEAT_obj
object_subset <- ScaleData(object_subset, assay = "Spatial", features = top5$gene)
top5 <- top5 %>% arrange(as.numeric(cluster)) 
p <- DoHeatmap(object_subset, assay = "Spatial", features = top5$gene, size = 2.5) + theme(axis.text = element_text(size = 5.5)) + NoLegend()
p  
rm(object_subset)
#Save the excel table
df_name <- paste0("FindAllMarkers_preEAT_obj_",today,".xlsx")
writexl::write_xlsx(markers,
                    path = paste(output.path,df_name ,sep = "/"))

plot_name <- paste0("FindAllMarkers_preEAT_obj_Heatmap_",today,".png")
ggsave(plot = p  , filename = plot_name, path = output.path, width = 10, height = 20, dpi = 300)









##########    Identifying spatially-defined tissue domains    ##################

library(SeuratWrappers)
library(Banksy)


#k_geom : Local neighborhood size. Larger values will yield larger domains
#lambda : Influence of the neighborhood. Larger values yield more spatially coherent domains.
#With low values of lambda, BANKSY operates in cell-typing mode, while high values of lambda find spatial domains.
preEAT_obj$Samples <- as.factor(preEAT_obj$Samples)
preEAT_obj <- RunBanksy(preEAT_obj,
                    lambda = 0.2, verbose = TRUE,
                    assay = "Spatial", slot = "data", features = "variable",
                    #group = 'Samples',
                    #dimx = 'y', dimy = 'x',
                    split.scale = TRUE,
                    k_geom = 15
)

DefaultAssay(preEAT_obj) <- "BANKSY"
preEAT_obj <- RunPCA(preEAT_obj, assay = "BANKSY", reduction.name = "pca.banksy", features = rownames(preEAT_obj), npcs = 30)
preEAT_obj <- RunUMAP(preEAT_obj, reduction = "pca.banksy", reduction.name = "umap.preEAT_obj.banksy", return.model = T, dims = 1:30)
preEAT_obj <- FindNeighbors(preEAT_obj, reduction = "pca.banksy", dims = 1:30)
preEAT_obj <- FindClusters(preEAT_obj, cluster.name = "banksy_cluster", resolution = 0.5)


Idents(preEAT_obj) <- "banksy_cluster"
colors <- custom_colors[1:length(levels(preEAT_obj$banksy_cluster))]
#replacing the dimplot colors
col <- head(custom_colors, length(unique(Idents(preEAT_obj))))
###important
names(col) <- unique(Idents(preEAT_obj))

#PLOTING SLICE 1
p1 <- SpatialDimPlot(preEAT_obj, group.by = "banksy_cluster", label = T, repel = T, label.size = 4, image.scale = "hires", images="slice1", image.alpha = 0,pt.size.factor = 4, cols = col)+ theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=6)))
p2 <- SpatialDimPlot(preEAT_obj, group.by = "banksy_cluster", label = T, repel = T, label.size = 4, image.scale = "hires", images="slice1", alpha = 0, cols = col)+ NoLegend()
p3 <- DimPlot(preEAT_obj, reduction = "umap.preEAT_obj.banksy", label = T, cols = col) + theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=10)))
p4 <- p3 | p1 | p2
plot_name <- paste0("BANKSY_preEAT_obj_Clusters_Slice1_",today,".png")
ggsave(plot = p4  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)



#PLOTING SLICE 2
p1 <- SpatialDimPlot(preEAT_obj, group.by = "banksy_cluster", label = T, repel = T, label.size = 4, image.scale = "hires", images="slice1.2", image.alpha = 0,pt.size.factor = 4, cols = col)+ theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=6)))
p2 <- SpatialDimPlot(preEAT_obj, group.by = "banksy_cluster", label = T, repel = T, label.size = 4, image.scale = "hires", images="slice1.2", alpha = 0, cols = col)+ NoLegend()
p3 <- DimPlot(preEAT_obj, reduction = "umap.preEAT_obj.banksy", label = T, cols = col) + theme(legend.position = "bottom")&
  guides(fill = guide_legend(override.aes = list(size=10)))
p4 <- p3 | p1 | p2
plot_name <- paste0("BANKSY_preEAT_obj_Clusters_Slice2_",today,".png")
ggsave(plot = p4  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 300)



banksy_cells <- CellsByIdentities(preEAT_obj)
p1 <- SpatialDimPlot(preEAT_obj, cells.highlight = banksy_cells[setdiff(names(banksy_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T,image.scale = "hires", images = "slice1",image.alpha = 0.1,pt.size.factor = 4) + NoLegend()
p2 <- SpatialDimPlot(preEAT_obj, cells.highlight = banksy_cells[setdiff(names(banksy_cells), "NA")], cols.highlight = c("#FFFF00", "grey50"), facet.highlight = T, combine = T,image.scale = "hires", images = "slice1.2",image.alpha = 0.1,pt.size.factor = 4) + NoLegend()

p3 <- p1 |p2
#p
plot_name <- paste0("CellsByIdentities_preEAT_obj_BANKSY_Slice1_Slice2_",today,".png")
ggsave(plot = p3  , filename = plot_name, path = output.path, width = 20, height = 10, dpi = 600)

##########    Identifying spatially-defined tissue domains    ##################

#Save the merged object
merged_file_path <- paste(output.path,paste0(proj.name,".preEAT_obj.merged.norm.highres.",today,".rds"),sep="/")
sprintf("Saving integrated object in: %s",merged_file_path)
saveRDS(preEAT_obj, file=merged_file_path)



















