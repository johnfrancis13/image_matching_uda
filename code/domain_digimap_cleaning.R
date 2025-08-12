# Purpose: Testing the Digimap data as it should be identical to the BUCKs data
# Author: John Francis
# Date: 12/01/2024

setwd(dirname(rstudioapi::getActiveDocumentContext()$path)) 
# Load Dependencies
library("tidyverse")
library(sf)
library(raster)
library(lidR)
library(tmap)
library(terra)
library(tidyterra)

#CIR = NIR, RED, Green,

# Run once to create a lookup table of the images and lidar files
# lidarlist <- list.files("../Download_London_Lidar1618_2421672/national_lidar_programme_point_cloud-2020/") %>% Filter(function(x) {str_detect(x,"laz")}, .)
# lidar_path_new <- unlist(lapply(lidarlist, function(i){paste0("C:/Users/jfrancis/Documents/tree_domain_adaptation/Download_London_Lidar1618_2421672/national_lidar_programme_point_cloud-2020/",i)}))

# dsmlist <- list.files("../Download_London_Lidar1618_2421672/dsms/") %>% Filter(function(x) {str_detect(x,"tif$")}, .)
# dsm_path_2022 <- unlist(lapply(dsmlist, function(i){paste0("../Download_London_Lidar1618_2421672/dsms/",i)}))
# dsm_overlap<- dsm_path_2022[c(8,9,14,15)]
#las_2015 <- readLAS("../Download_London_Lidar1618_2421672/lidar_point_cloud-2015-NaN-TQ28sw/TQ2080_P_9983_20150206_20150206.laz")

#write.csv(dsm_df,"../dsm_rgb_match.csv",row.names = F)

#lookup_table <- read_csv("../lidar_rgb_match.csv")
#lookup_table <- read_csv("../dsm_rgb_match.csv")
lookup_table <- read_csv("../img_lidar_2016.csv")





NDVIfun <- function(NIR, Red) {
    NDVI <- (NIR - Red) / (NIR + Red)
    return(NDVI)
}

custom_focal_function <- function(i) {
    if (is.na(i[5])) return(NA)
    s <- sum(i[5] == i, na.rm=TRUE)
    if (s == 1) {
        b <- table(i)
        m <- max(b, na.rm=TRUE)
        if (m > 1) {
            b <- as.numeric( names(which.max(b)[1]) )
            return(b)
        } 
    } 
    i[5]
}
tree_clean_focal_function <- function(i) {
    if (is.na(i[5])) return(NA)
    s <- sum(i, na.rm=TRUE)
    if (s >=7) {
        return(1) 
        } else if (s<=3) {
        return(0)
    } else {
        return(i[5])
    }
} 

# Need a function to split the large rasters into  pieces
patchifyR <- function(img, patch_size){
    # load raster 
    if (!require("raster")) install.packages("raster")
    suppressPackageStartupMessages({library(raster)})
    # create image divisible by the patch_size
    message(paste0("Cropping original image. ", "Making it divisible by ", patch_size, "."))
    x_max <- patch_size*trunc(nrow(img)/patch_size)
    y_max <- patch_size*trunc(ncol(img)/patch_size)
    img <- crop(img, extent(img, 1, x_max, 1, y_max))
    # initializers
    lx = 1; ly = 1; p = 1
    ls.patches <- list()
    ls.coordinates <- list()
    # extract patches
    for(i in 1:(nrow(img)/patch_size)){
        for(j in 1:(ncol(img)/patch_size)){
            ls.patches[[p]] <- crop(img, extent(img, lx, (lx+patch_size)-1, ly, (ly+patch_size)-1))
            ls.coordinates[[p]] <- as.character(paste0("P_", p, "_X0_", lx, "_X1_", (lx+patch_size)-1, "_Y0_", ly, "_Y1_", (ly+patch_size)-1))
            message(paste0("Patch ", p, " created. Coordinates: ", "X0_", lx, "_X1_", (lx+patch_size)-1, "_Y0_", ly, "_Y1_", (ly+patch_size)-1))
            p = p + 1
            ly = ly + patch_size
        }
        ly = 1
        lx = lx + patch_size
    }
    # merge results: $patches and $names
    message("Matching results ... ")
    patchify <- list("patches"=ls.patches, "names"=ls.coordinates)
    # return
    message("Successfully completed.")
    return(patchify)
}

# function to process the lidar - outputting 1 raster
process_lidar <-  function(lasfile=las_file,vegfile=veg,ndvifile=ndvi){
    
    ### Dont need to mask out the non-vegetation pixels 
    
    ###  Dont need to Identify pixels containing trees, just need the average height at all pixels
    
    # lasfile <- temp_las_small
    # vegfile <- veg
    # ndvifile <- ndvi
    
    # lasfile <- clip_roi(lasfile, extent(c(517120, 517180, 163940, 164000 )))
    # vegfile <- crop(vegfile, extent(c(517120, 517180, 163940, 164000 )))
    # ndvifile <- crop(ndvifile, extent(c(517120, 517180, 163940, 164000 )))
    
    lasfile <- merge_spatial(lasfile, vegfile, "nvdi_values")
    
    dtm <- rasterize_terrain(lasfile, 1)
    lasfile <- lasfile - dtm

    chm <- rasterize_canopy(lasfile, 1)
    kernel <- matrix(1,3,3)
    height <- raster(terra::focal(chm, w = kernel, fun = median, na.rm = TRUE))
    
    chm_smoothed <- terra::focal(chm, w = kernel, fun = median, na.rm = TRUE)
    
    lasfile <- filter_poi(lasfile, nvdi_values == 1)
    
    # # how low am i allowing trees to be? don't want to get bushes and tall grass
    lasfile <- filter_poi(lasfile, Z >= 2 & Z<30)
    
    ttops <- locate_trees(lasfile, lmf(5))
    
    algo <- dalponte2016(chm_smoothed, ttops)
    treecrown_raster<-algo()
    
    treecrown_raster <- treecrown_raster %>% raster() %>%
        reclassify(., cbind( 1, 1000000, 1L))
    
    treecrown_raster[is.na(treecrown_raster[])] <- 0
    
    # add in a couple of forced rules to improve the final results
    ndvifile <- aggregate(ndvifile,2) 
    treecrown_raster[ndvifile<.15] <- 0
    treecrown_raster[ndvifile>.25 & height>3] <- 1
    treecrown_raster[height<2] <- 0
    
    # clean up cells a bit so no isolated pixels
    treecrown_raster <- focal(treecrown_raster, matrix(1,3,3), tree_clean_focal_function, pad=TRUE)
    treecrown_raster <- focal(treecrown_raster, matrix(1,3,3), tree_clean_focal_function, pad=TRUE)
    treecrown_raster <- focal(treecrown_raster, matrix(1,3,3), custom_focal_function, pad=TRUE)
    treecrown_raster[treecrown_raster==0] <- NA
    
    return(list(height,treecrown_raster))
}


# 12/01/2024 Create the ground truth labels for the images

# potential_dtm <- stack("../Download_London_Lidar1618_2421672/DTMs/national_lidar_programme_dsm-2021-1-TQ18ne/DSM_TQ1585_P_12150_20201204_20210221.tif")
# 
# plot(potential_dtm)
# potential_dtm[potential_dtm<=2] <- 0
# potential_dtm[potential_dtm>=50] <- 0
temp_img_paths <- lookup_table$img_path
temp_lidar_paths <- lookup_table$lidar_path_new
temp_cir_paths <- lookup_table$cir_path

start_time <- Sys.time()
# iterate over each image
error_list<- list()
for(i in 1:length(temp_img_paths)){
    print(i)
    rgb_img <- stack(temp_img_paths[i])
    temp_las <- readLAS(temp_lidar_paths[i])

    temp_las_small <- clip_roi(temp_las, extent(rgb_img))
    rgb_img <- crop(rgb_img,extent(temp_las_small))

    # Name the Bands based on where they sample the electromagentic spectrum
    cir_img <- stack(temp_cir_paths[i])
    names(cir_img) <- c("NIR", 'red', 'green')
    cir_img <- crop(cir_img,extent(rgb_img))
    
    #cir_img <- disaggregate(cir_img, fact=2)

    ndvi <- NDVIfun(cir_img$NIR, cir_img$red)

    veg <- ndvi %>%
        reclassify(., cbind(-Inf, .15, NA))

    # reclassify veg values to 1
    veg <- veg %>%
        reclassify(., cbind(.15, 10, 1L))
    veg[is.na(veg[])] <- 0
    # ensure no isolated pixels of a given class
    veg <- focal(veg, matrix(1,3,3), custom_focal_function, pad=TRUE)
    skip_to_next <- FALSE
    tryCatch(
        tdata <- process_lidar(lasfile=temp_las_small,vegfile=veg,ndvifile=ndvi), 
        error = function(e) { 
            message(paste("An error (cannot compare Rasters that have different BasicRaster attributes) occurred for item", i, ":\n"), e)
            skip_to_next <<- TRUE})
    if(skip_to_next) {
        error_list <- append(error_list,i) # append i to list if error thrown for further inspection
        next }  

    # get the canopy height model for the full area
    
    print("successful tree data creation")
    
    tree_height_raster <- tdata[[1]]
    tree_crown_raster <- tdata[[2]]
    tree_crown_raster[is.na(tree_crown_raster)] <- 0
    

    # Process the LiDAR, outputting the raster layer for tree crown
    #tree_crown_raster <- process_lidar(lasfile = temp_las_small, vegfile = veg)
    rgb_img <- aggregate(rgb_img, 4)


    ndvi <- aggregate(ndvi, fact=2)

    # stack all of the layers together (rgb,lidar)
    final_stack <- raster::stack(rgb_img,tree_crown_raster,tree_height_raster,ndvi)
    names(final_stack) <- c("red", 'green', 'blue',"tcover","theight","ndvi")

    # create patches from the larger raster layers
    my_patches <- patchifyR(img=final_stack, patch_size=240)

    # save patches to file
    output_directory <- "../processed_images/cleaned_rgb_patches_1m/"

    for(f in 1:length(my_patches$patches)){
        writeRaster(my_patches$patches[[f]], paste0(output_directory, my_patches$names[[f]],"_",i, ".tif"), drivername="Gtiff", overwrite=TRUE)
    }

    rm(temp_las_small, final_stack)
    gc()

}
end_time <- Sys.time()
loop_time <- end_time - start_time
print(loop_time) # Time difference of 9.089856 mins














































# start_time <- Sys.time()
# for(df in 1:length(dsm_dfs)){
#     # load in the big lidar file
#     print(df)
#     #dsm_path <- dsm_overlap[[df]] 
#     lidar_path <- lidar_dfs[[df]][[2]][[1]]
#     temp_las <- readLAS(lidar_path)
#     #temp_dsm <- stack(dsm_path)
#     
#     # pull out the relevant cols
#     # temp_img_paths <- dsm_dfs[[df]][[5]]
#     # temp_cir_paths <- dsm_dfs[[df]][[8]]
#     
#     temp_img_paths <- lidar_dfs[[df]][[1]]
#     temp_cir_paths <- lidar_dfs[[df]][[4]]
#     
#     # iterate over each image
#     for(i in 1:length(temp_img_paths)){
#         rgb_img <- stack(temp_img_paths[i])
#         
#         temp_las_small <- clip_roi(temp_las, extent(rgb_img))
#         
#         #temp_dsm_small <- crop(temp_dsm,extent(rgb_img))
#         
#         # Name the Bands based on where they sample the electromagentic spectrum
#         cir_img <- stack(temp_cir_paths[i])
#         names(cir_img) <- c("NIR", 'red', 'green')
#         cir_img <- disaggregate(cir_img, fact=2)
#         
#         ndvi <- NDVIfun(cir_img$NIR, cir_img$red)
#         
#         veg <- ndvi %>%
#             reclassify(., cbind(-Inf, .25, NA))
#         
#         # reclassify veg values to 1
#         veg <- veg %>%
#             reclassify(., cbind(.25, 10, 1L)) 
#         veg[is.na(veg[])] <- 0 
#         # ensure no isolated pixels of a given class
#         veg <- focal(veg, matrix(1,3,3), custom_focal_function, pad=TRUE)
#         
#         # get the canopy height model for the full area
#         tree_height_raster <- process_lidar_height(lasfile = temp_las_small)
#         
#         # Process the LiDAR, outputting the raster layer for tree crown
#         #tree_crown_raster <- process_lidar(lasfile = temp_las_small, vegfile = veg)
#         
#         
#         
#         #ndvi <- disaggregate(ndvi, fact=2)
#         
#         tree_height_raster <- projectRaster(from = tree_height_raster, to = raster(
#             extent(rgb_img), resolution = .25, crs = st_crs(tree_crown_raster)$proj4string)
#             , method="ngb")
#         
#         # stack all of the layers together (rgb,lidar)
#         final_stack <- raster::stack(rgb_img,tree_crown_raster,tree_height_raster,ndvi)
#         names(final_stack) <- c("red", 'green', 'blue',"tcover","theight","ndvi")
#         
#         # create patches from the larger raster layers
#         my_patches <- patchifyR(img=final_stack, patch_size=240)
#         
#         # save patches to file
#         output_directory <- "../processed_images/cleaned_rgb_patches_25cm/"
#         
#         for(f in 1:length(my_patches$patches)){
#             writeRaster(my_patches$patches[[f]], paste0(output_directory, my_patches$names[[f]],"_",i, ".tif"), drivername="Gtiff", overwrite=TRUE)
#         }
#         
#         rm(temp_las_small, final_stack)
#         gc()
#          
#     }
#     rm(temp_las)
#     gc()
# }
end_time <- Sys.time()
loop_time <- end_time - start_time
print(loop_time) # Time difference of 9.089856 mins

plot(my_patches$patches[[1]]$tcover,add=T)
plotRGB(my_patches$patches[[1]])
plot(my_patches$patches[[1]]$theight,add=T)
plotRGB(my_patches$patches[[1]])
plot(my_patches$patches[[1]]$theight,add=T)

plotRGB(my_patches$patches[[4]])
plot(my_patches$patches[[5]]$tcover,add=T)
plotRGB(my_patches$patches[[1]])
plot(my_patches$patches[[5]]$ndvi,add=T)

# Test these four extents...
# 527180, 527240, 176940, 177000  (xmin, xmax, ymin, ymax)
# 527240, 527300, 176940, 177000  (xmin, xmax, ymin, ymax)
# 527660, 527720, 176820, 176880  (xmin, xmax, ymin, ymax)
# 527180, 527240, 176640, 176700  (xmin, xmax, ymin, ymax)

# just do a few images
start_time <- Sys.time()
for(i in 1:117){
    print(i)
    rgb_img <- stack(img_path[i])
    
    # test with and without resampling...
    #rgb_img <- aggregate(rgb_img, fact=4) # resample to 1m
    
    # create patches from the larger raster layers
    my_patches <- patchifyR(img=rgb_img, patch_size=240) # need 240 for the model, could consider retraining to 200x200
    
    # save patches to file
    output_directory <- "../processed_images/cleaned_rgb_patches_25cm/"
    
    for(f in 1:length(my_patches$patches)){
        writeRaster(my_patches$patches[[f]], paste0(output_directory, my_patches$names[[f]],"_",i, ".tif"), drivername="Gtiff", overwrite=TRUE)
    }
    gc()
}
end_time <- Sys.time()
loop_time <- end_time - start_time
print(loop_time) # Time difference of 9.089856 mins


# just do a few images
for(i in 1:117){
    print(i)
    rgb_img <- stack(img_path[i])
    rgb_img <- aggregate(rgb_img, fact=4) # resample to 1m
    # create patches from the larger raster layers
    my_patches <- patchifyR(img=rgb_img, patch_size=240)
    
    # save patches to file
    output_directory <- "../processed_images/cleaned_rgb_patches_1m/"
    
    for(f in 1:length(my_patches$patches)){
        writeRaster(my_patches$patches[[f]], paste0(output_directory, my_patches$names[[f]],"_",i, ".tif"), drivername="Gtiff", overwrite=TRUE)
    }
    gc()
}


test <- rast("../test_images/cleaned_patches/P_1_X0_1_X1_240_Y0_1_Y1_240_1.tif")
test_aggregated <- terra::aggregate(test, fact=4)
plotRGB(test)
plotRGB(test_aggregated)
test


################################################################################
# London Testing - JF download
# lidarlist <- list.files("../Download_London_Lidar1618_2421672/national_lidar_programme_point_cloud-2020/") %>% Filter(function(x) {str_detect(x,"laz")}, .)
# lidar_path_new <- unlist(lapply(lidarlist, function(i){paste0("../Download_London_Lidar1618_2421672/national_lidar_programme_point_cloud-2020/",i)}))
# ctg_new <- readLAScatalog(lidar_path_new)
# This is a function to read in the extents of a group of files so that you can map them
tiffcat <- function(f){
    do.call(rbind,
            lapply(f, function(r){
                ras = rast(r)
                poly = as.polygons(ext(ras), crs=crs(ras))
                poly$path = r
                poly
            })
    )
}

# dsmlist <- list.files("../Download_London_Lidar1618_2421672/dsms/") %>% Filter(function(x) {str_detect(x,"tif$")}, .)
# dsm_path_2022 <- unlist(lapply(dsmlist, function(i){paste0("../Download_London_Lidar1618_2421672/dsms/",i)}))
# dsm_overlap<- dsm_path_2022[c(8,9,14,15)]
# 
# tc <- tiffcat(dsm_path_2022[c(8,9,14,15)])


lidarlist_2016 <- list.files("../Download_London_Lidar1618_2421672/england-laz-2016_5346763/tq/") %>% Filter(function(x) {str_detect(x,"laz")}, .)
lidar_path_new <- unlist(lapply(lidarlist_2016, function(i){paste0("../Download_London_Lidar1618_2421672/england-laz-2016_5346763/tq/",i)}))
ctg_2016 <- readLAScatalog(lidar_path_new)

#las_2016 <- readLAS(ctg_2016)

imglist <- list.files("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-rgb-25cm-2019_5357586/tq/") %>% Filter(function(x) {str_detect(x,"jpg")}, .)
img_path <- unlist(lapply(imglist, function(i){paste0("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-rgb-25cm-2019_5357586/tq/",i)}))
tc <- tiffcat(img_path)

msoa_london %>% st_geometry() %>% plot()
plot(ctg_2016,add=T)
plot(tc,add=T)

# prepare las catalog
ctg_df <- ctg_2016@data
lidar_files <- as.data.frame(ctg_2016$filename) # set up a df to append to

# ctg_df <- tc$path
# # 16/01/2024 do this with the DSM data
# tc$path
# dsm_df <- data.frame(dsm1=logical(),
#                      dsm2=logical(),
#                      dsm3=logical(),
#                      dsm4=logical())

img_df <- data.frame(img_path = character(),
                     lidar_num=numeric(),
                     area=numeric())

# dsm1 <- stack(dsm_overlap[1])
# dsm2 <- stack(dsm_overlap[2])
# dsm3 <- stack(dsm_overlap[3])
# dsm4 <- stack(dsm_overlap[4])
# 
# dsm_list <- c(dsm1,dsm2,dsm3,dsm4)

start_time <- Sys.time()
for(i in 1:length(img_path)){
    print(i)
    temp_img <- stack(img_path[i]) # load in the image
    # temp_list <- c()
    # for(i in 1:length(dsm_overlap)){
    #     a <- tryCatch(!is.null(intersect(dsm_list[[i]],temp_img)), error=function(e) return(FALSE)) 
    #     temp_list <- append(temp_list,a)
    #     
    # }
    # get outline of the raster, project, and covert it to an intersectable extent
    temp_r <- terra::as.polygons(terra::rast(temp_img)>-Inf)
    temp_r <- sf::st_as_sf(temp_r)
    st_crs(temp_r) <- st_crs(ctg_2016)
    #temp_intersect <- st_intersects(ctg_df,temp_r) # get a list of each tile and if they intersect
    #temp_intersect <- mapply(function(x,y) c(x,y)[1], temp_intersect, 0)
    #temp_intersect <- ifelse(temp_intersect, img_path[i],NA_character_) # replace 1 with the file names
    
    temp_lidar_list <- st_intersects(temp_r,ctg_df)
    area <- st_area(st_intersection(ctg_df,temp_r))
    if(length(area)==0) next 
    
    temp_row <- do.call(rbind, Map(data.frame, img_path=rep(img_path[i],length(area)),lidar_num=unlist(temp_lidar_list), area=area)) %>% filter(area>units::set_units(1000, m^2))
    
    temp_row$area <- as.numeric(temp_row$area)
    
    img_df <- bind_rows(img_df, temp_row)
    #lidar_files <- bind_cols(lidar_files,temp_intersect)
    # temp_row <-as.data.frame(array(temp_list, dim=c(1,4)))
    # names(temp_row) <- c("dsm1","dsm2","dsm3","dsm4")
    # dsm_df <- bind_rows(dsm_df, temp_row)
    gc()
    
}
end_time <- Sys.time()
loop_time <- end_time - start_time
print(loop_time) # Time difference of 3.189319 mins

ctg_df$lidar_path <- ctg_2016$filename
ctg_df <- ctg_df %>% select(lidar_path,contains("..")) %>% st_drop_geometry()

# replace lidar num with lidar path

lidar_path_df <- as.data.frame(lidar_path_new) %>% mutate(lidar_num=row_number())
img_df <- left_join(img_df,lidar_path_df,by="lidar_num")
write.csv(img_df,"../img_lidar_2016.csv",row.names = F)

# names(temp_row) <- c("dsm1","dsm2","dsm3","dsm4")
# dsm_df$img_path <- img_path
# 
# dsm_df <- dsm_df %>% mutate(
#     sum_col = rowSums(across(where(is.logical)))
# )
# dsm_df <- dsm_df %>% filter(sum_col==1)
# 
# 
# dsm_df <- dsm_df %>% mutate(
#     img_prefix = substr(img_path, start = 79, stop = 84)
# )
# 
# cir_check<- as.data.frame(img_paths_cir)
# cir_check <- cir_check %>% mutate(
#     img_prefix = substr(img_paths_cir, start = 78, stop = 83)
# )
# 
# 
# dsm_df <- left_join(dsm_df,cir_check,by="img_prefix")


#write.csv(dsm_df,"../dsm_rgb_match.csv",row.names = F)

# > dsm_overlap
# [1] "../Download_London_Lidar1618_2421672/dsms/TQ37ne_FZ_DSM_1m.tif"
# [2] "../Download_London_Lidar1618_2421672/dsms/TQ37nw_FZ_DSM_1m.tif"
# [3] "../Download_London_Lidar1618_2421672/dsms/TQ38se_FZ_DSM_1m.tif"
# [4] "../Download_London_Lidar1618_2421672/dsms/TQ38sw_FZ_DSM_1m.tif"

count_na <- function(x) sum(is.na(x))

ctg_df <- ctg_df %>% mutate(
    count_na = apply(.,1,count_na)
#    count_na = rowSums(is.na(.))
)

table(ctg_df$count_na)
table(colSums(is.na(ctg_df)))

ctg_df <- ctg_df[,colSums(is.na(ctg_df))<nrow(ctg_df)]


a <- ctg_df %>% unite("all",dplyr::contains(".."),sep=",,,",na.rm=T,remove=F)
a <- a %>% select(lidar_path, all)

a[1,1]
a[1,2]

refernce_file <- as.data.frame(img_path_2014)

refernce_file <- refernce_file %>% mutate(
    lidar_file_path = case_when(
        str_detect(a[1,2],img_path_2014)~a[1,1],
        str_detect(a[2,2],img_path_2014)~a[2,1],
        str_detect(a[3,2],img_path_2014)~a[3,1],
        str_detect(a[4,2],img_path_2014)~a[4,1],
        str_detect(a[5,2],img_path_2014)~a[5,1],
    )
)

refernce_file <- refernce_file %>% filter(is.na(lidar_file_path)==FALSE)
write.csv(refernce_file,"../lidar_rgb_match.csv",row.names = F)



# no overlap :(
plot(ctg)
plot(tc,add=T)
plot(extent(another_las),add=T)

another_las <- readLAS("../Download_London_Lidar1618_2421672/national_lidar_programme_point_cloud-2021-1-TQ17se/TQ1570_P_12149_20210311_20210311.laz")

msoa_london <- st_read("../statistical-gis-boundaries-london/statistical-gis-boundaries-london/ESRI/London_Borough_Excluding_MHW.shp")

lidarlist_2018 <- list.files("../Download_London_Lidar1618_2421672/england-laz-2016_5346763/tq/") %>% Filter(function(x) {str_detect(x,"laz")}, .)
lidar_path_new <- unlist(lapply(lidarlist_2018, function(i){paste0("../Download_London_Lidar1618_2421672/england-laz-2016_5346763/tq/",i)}))
ctg_2018 <- readLAScatalog(lidar_path_new)

# lidarlist_2012 <- list.files("../Download_London_Lidar1618_2421672/Download_London_Lidar_2007_2012_2423020/england-laz-2012_5349142/tq/") %>% Filter(function(x) {str_detect(x,"laz")}, .)
# lidar_path_new <- unlist(lapply(lidarlist_2012, function(i){paste0("../Download_London_Lidar1618_2421672/Download_London_Lidar_2007_2012_2423020/england-laz-2012_5349142/tq/",i)}))
# ctg_2012 <- readLAScatalog(lidar_path_new)

imglist <- list.files("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-rgb-25cm-2019_5357586/tq/") %>% Filter(function(x) {str_detect(x,"jpg")}, .)
img_path_2019 <- unlist(lapply(imglist, function(i){paste0("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-rgb-25cm-2019_5357586/tq/",i)}))

tc <- tiffcat(img_path_2019)






temp_las_1 <- readLAS(lidar_path_new[2])
msoa_london %>% st_geometry() %>% plot()

plot(ctg,add=T)
plot(tc,add=T)
plot(ctg_2007,add=T)
plot(ctg_2012,add=T)

plot(tc)
plot(ctg_new,add=T)


plot(ctg_new)
plot(tc,add=T)


# add the NIR column for each of the images we are going to use?
cirlist <- list.files("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-cir-500_5357584/tq/") %>% Filter(function(x) {str_detect(x,"jpg")}, .)
img_paths_cir <- unlist(lapply(cirlist, function(i){paste0("../Download_CentralLondon01_2422215_Aerial_DSM/Download_KingstonUponThames02_2427374/getmapping-cir-500_5357584/tq/",i)}))

img_paths_rgb <- dsm_df$img_path
tc <- tiffcat(img_path)

testb <- stack(img_paths_cir[112])

testa <- stack(img_paths_rgb[92])

# for each val in img_paths_rgb, get the associated img_pat# Short function to calculate NVDI
NDVIfun <- function(NIR, Red) {
    NDVI <- (NIR - Red) / (NIR + Red)
    return(NDVI)
}

names(testb) <- c("NIR", 'red', 'green')
testb <- disaggregate(testb, fact=2)

ndvi <- NDVIfun(testb$NIR, testb$red)

veg <- ndvi %>%
    reclassify(., cbind(-Inf, -.01, NA)) # sets values below 0 (or some other value, .2?) to NA, and retains others values

# reclassify veg values to 1
veg <- veg %>%
    reclassify(., cbind(-.01, 10, 1L)) # sets values below 0 (or some other value, .2?) to NA, and retains others values

plotRGB(testb)
plot(veg,add=T,alpha=.6)
final_stack <- raster::stack(testa,testb$NIR,veg)
cirlist



img_prefix <- substr(cirlist, start = 1, stop = 6)

lookup_table <- read_csv("../lidar_rgb_match.csv")
lookup_table <- lookup_table %>% mutate(
    img_prefix = substr(img_path, start = 122, stop = 127)
    )

cir_check <- as.data.frame(img_prefix)
cir_check$cir_path <- img_paths_cir

dsm_check <- dsm_check %>% mutate(
    img_prefix = case_when(
        img_prefix==""~"",
        img_prefix==""~"",
        img_prefix==""~"",
        img_prefix==""~"",
        TRUE~img_prefix
    )
)
5

lookup_table <- left_join(lookup_table,cir_check,by="img_prefix")

# white 22033 .2710
# black 70594 .2686
# latino 83039 .2246
# ell 60724
# sped 19777.6
# 
# 
# chisq.test(table(female, schtyp))
# summary(aov(write ~ prog))


################################################################################

imglist <- list.files("../processed_images/cleaned_rgb_patches_1m/") %>% Filter(function(x) {str_detect(x,"tif")}, .)
img_path <- unlist(lapply(imglist, function(i){paste0("../processed_images/cleaned_rgb_patches_1m/",i)}))


imglist <- gsub(".tif","",imglist)

test <- stack(img_path[1])[[c(1,2,3)]]

test2 <- stack("../processed_images/cleaned_png_patches_1m/P_1_X0_1_X1_240_Y0_1_Y1_240_1.png")


output_directory <- "../processed_images/cleaned_png_patches_1m/"

png(paste(paste0(output_directory, imglist[1]), ".png", sep = ""), width=240, height=240)
print(plotRGB(test),maxpixels=ncell(test))
dev.off()


for (i in 1:length(img_path)){
    r <- stack(img_path[i])[[c(1,2,3)]]
    png(paste(paste0(output_directory, imglist[i]), ".png", sep = ""), width=240, height=240)
    print(plotRGB(r),maxpixels=ncell(r))
    dev.off()
}
