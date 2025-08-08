
#Tutorial
#https://satijalab.org/seurat/articles/visiumhd_analysis_vignette
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(hdf5r)
library(arrow)

################# SETTING VARIABLES ##############################################
orig <- getwd()
#srcRaw <- paste(orig,"03_QC","15.04.2024_manual",sep = "/")
today <- Sys.Date() %>% format(., format="%d.%m.%Y")
#Create output folders to save all the files
output.path <- paste(orig,"03_QC",today,sep = "/")
dir.create(output.path,recursive = TRUE)
proj.name <- "scFFPE_Gebaur"
#specie<- "hsa" # homo sapiens "hsa" or mus musculus "mmu"
#seu_processed_seuList <- "noDub.pre-processed.scFFPE_Gebaur.list.15.04.2024.rds"
#metadata_file <- "metadata_Gebaur.xlsx"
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

################################      FUNCTIONS     ############################
process_object <- function(obj=NULL, umap_res=0.5){
  
  #Preprocess the object
  # Setting default assay changes between 8um and 16um binning
  Assays(obj)
  DefaultAssay(obj) <- "Spatial"
  obj <- NormalizeData(obj)
  
  # note that data is already normalized
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  # perform clustering workflow
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj, assay = "Spatial", reduction.name = "pca")
  obj <- FindNeighbors(obj, assay = "Spatial", reduction = "pca", dims = 1:10, n.trees = 10)
  obj <- FindClusters(obj, resolution = umap_res)
  obj <- RunUMAP(obj, reduction = "pca", reduction.name = "umap", return.model = T, dims = 1:50)
  
  
  return(obj)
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
################################      FUNCTIONS     ############################





######################      READING VISIUM DATA     ############################

orig <- getwd()
######      READING SLIDE 1     ###############
#data_path <- paste(orig, "outs/binned_outputs", sep = "/")
data_path <- "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/E-MTAB-14669/Slide1"
list.files(data_path)# Should show filtered_feature_bc_matrix.h5


object_s1 <- read_spatial_object(main_path = data_path,img_resolution = "highres" )
#Processing Slide1
object_s1 <- process_object(obj = object_s1, umap_res = 0.5)

######      READING SLIDE 2     ###############
#data_path <- paste(orig, "outs/binned_outputs", sep = "/")
data_path <- "/Volumes/MarkV/Projects/UKSH scRNAseq/Server Files/SpatialTranscriptomics/st_Covid_multiomics/E-MTAB-14669/Slide2"
list.files(data_path)# Should show filtered_feature_bc_matrix.h5


object_s2 <- read_spatial_object(main_path = data_path,img_resolution = "highres" )
#Processing Slide1
object_s2 <- process_object(obj = object_s2, umap_res = 0.5)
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


aux <- list("Slide1"= object_s1,
            "Slide2"= object_s2)
saveRDS(aux, file = paste(output.path, paste0("VisiumHD_list_COVID_",today,".rds"), sep = "/") )




p1 <- SpatialPlot(object_s1, group.by = "Samples" ,image.scale = "hires") + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p2 <- SpatialPlot(object_s2, group.by = "Samples",image.scale = "hires") + ggplot2::theme_minimal()+
  guides(fill = guide_legend(override.aes = list(size=10)))

p3 <- p1 | p2
#Save the plot
plot_name <- paste0("VisiumHD_Samples_",today,".pdf")
ggsave(plot = p3, filename = plot_name, path = output.path, width = 20, height = 20, dpi = 300)


