
library(dplyr)

##################################################
##################################################
##################################################

#### A script for finding the nearest neighbors between two cell types
## Given central and neighboring cell types, this script finds all the
## kNeighbours-closest cells for each cell in the central cell type
## neighboring cells of the same cell type are then ignored
## output gives you the distances from each central_cell to its nearest neighbor_cell type


DistancesBySample <- function(Seuratobject, Centralcluster, 
                              NeighbouringCluster, 
                      clusterCol = 'seurat_clusters', sampleCol='sample',
                      fov=NULL,
                      kNeighbours = 20,
                      minDistance=0, multisessionCores=1,
                      makeCellNamesUnique=F) {
  ### Centralcluster: cell type of interest in the 'clusterCol'
  ### NeighbouringCluster: neighbour cell type of interest in the 'clusterCol'
  ### clusterCol: seurat metadata column containing cell type information
  ### sampleCol: metadata column to specify different samples if there are multiple
  ### kNeighbours: How many of the nearest neighbors should be found per central cell
  ### minDistance: Minimum distance of a neighbor to be considered valid 
  #     (to filter out cells which may be artifacts or overlap)
  ### multisessionCores: Experimental, to enable parralelization
  ### makeCellNamesUnique: Rename cells to ensure uniqueness
  
  if (is.null(sampleCol)) {
    sampleCol="tempDistanceColumn"
    Seuratobject@meta.data[[sampleCol]] <- 'TempDistanceGroup'
  }
  
  xy_cells <- do.call(rbind, lapply(unique(Seuratobject@meta.data[[sampleCol]]), function(smp) {
    # Subset metadata for this sample
    cells_in_sample <- rownames(Seuratobject@meta.data[Seuratobject@meta.data[[sampleCol]] == smp, ])
    
    # Get coordinates for those cells
    # Checks @images in the seuratobject.
    # if no FOV given then the first FOV is used
    if ( typeof(fov) != "character" ) {
      fov <- names(subset(Seuratobject, subset= !!sym(sampleCol)==smp)@images)[1]
    } else if (! fov %in% names(Seuratobject@images) ) {
      stop(paste0("FOV '", fov, "' not found in names(SeuratObject@images)"))
    }
    image <- Seuratobject@images[[fov]]  # assumes image name matches sample
    coords <- GetTissueCoordinates(image$centroids)
    
    # Keep only coords for cells present in the metadata subset
    coords <- coords[coords$cell %in% cells_in_sample, ]
    
    if (makeCellNamesUnique){
      coords$cell <- paste0(smp, ".", coords$cell)  # make cell names globally unique
    }
    coords$sample <- smp
    rownames(coords) <- coords$cell
    return(coords)
  }))
  
  meta <- Seuratobject@meta.data
  meta$sample <- as.character(meta[[sampleCol]])  # ensure it's a string
  if (makeCellNamesUnique) {
  # Sync cell names in metadata with the modified names
    meta$cell <- paste0(meta[[sampleCol]], ".", rownames(meta))
    rownames(meta) <- meta$cell
  } else {
    meta$cell <- rownames(meta)
  }
  xy_cells <- xy_cells[rownames(meta), ]
  
  
  # Cells in the central cluster
  cells_central <- rownames(meta[meta[[clusterCol]] == Centralcluster, ])
  
  all_samples_Central_Neighbour <- list()
  
  #### For each sample, get all the nearest neighbors for each cell and return them into 
  ### the all_samples_Central_Neighbour list.
  start.time <- Sys.time()
  if (multisessionCores==1) {
    for (sample_id in unique(meta[[sampleCol]])) {
      
      all_samples_Central_Neighbour[[sample_id]] <- individualSampleDistanceCalc(sample_id, xy_cells=xy_cells, meta=meta,
                                                             kNeighbours=kNeighbours, cells_central=cells_central,
                                                             clusterCol=clusterCol, sampleCol=sampleCol,
                                                             Centralcluster=Centralcluster, NeighbouringCluster=NeighbouringCluster)
      } 
    } else {
      ##### FUTURE add parralelization
      library(future)
      library(future.apply)
      plan(multisession, workers = multisessionCores)
      print("PARALLEL")
      
      out <- numeric(length(unique(meta[[sampleCol]]))) # Allocate storage
      
      all_samples_Central_Neighbour[unique(meta[[sampleCol]])] <- future_lapply(
        unique(meta[[sampleCol]]), individualSampleDistanceCalc, 
        xy_cells=xy_cells, meta=meta,  #### All the arguments
        kNeighbours=kNeighbours, cells_central=cells_central,
        clusterCol=clusterCol, 
        Centralcluster=Centralcluster, NeighbouringCluster=NeighbouringCluster,future.stdout = NA)
      
      plan(sequential)
    }
  combined_distances <- do.call(rbind, all_samples_Central_Neighbour)
  rownames(combined_distances) <- NULL
  
  end.time <- Sys.time()
  time.taken <- round(end.time - start.time, digits=2)
  message("Time Taken: ", time.taken, " minutes")
  
  
  ### Remove cells under a minimum distance - to prevent segmentation error bias
  cellNum <- dim(combined_distances)[1]
  combined_distances <- combined_distances[combined_distances$distance>minDistance,]
  newCellNum <- dim(combined_distances)[1]
  if (minDistance>0) {
    print(paste0("Cell Pairs removed because they have a distance under minDistance ", 
               minDistance, ': ', cellNum-newCellNum))
  }
  
  ### Remove all cell-cell pairs which are not nearest to each other
  combined_distances <- combined_distances %>%
    arrange(from, distance)
  combined_distances <- combined_distances[!duplicated(combined_distances$from),]
  rownames(combined_distances) <- combined_distances$from
  
  return(combined_distances)
}

  
  

individualSampleDistanceCalc <- function(sample_id, xy_cells=NULL, meta=NULL,
                                      kNeighbours=20, cells_central=NULL, 
                                      clusterCol=NULL, sampleCol='sample',
                                      Centralcluster=NULL, NeighbouringCluster=NULL) {
  
  ### For a given sample, subsets only those cells and finds the nearest
  ## kNeighbours for each cell. Keeps only pairs of cells where the 'from' cell
  ## is from the "Centralcluster" and the 'to' cell is from the 'NeighbouringCluster'
  ## Set the number of kNeighbours very high to ensure you can find at least
  ## one neighbor for each Central_cell to one Neighbour_cell
  ## Later on when using the "CreateDistancesColumn", if a cell in the CentralCluster
  ## does not have a cell from the "NeighbouringCluster" as a neighbour it will be
  ## deemed 'NA' .
  
  message("Processing sample/FOV: ", sample_id)
  # Subset per sample
  xy_cells_sample <- xy_cells[xy_cells[[sampleCol]] == sample_id, c("x", "y")]
  row_ids <- rownames(xy_cells_sample)
  if (nrow(xy_cells_sample) < kNeighbours) return(NULL)
  
  ### Find Neighbors for each cell
  knn <- dbscan::kNN(as.matrix(xy_cells_sample), k = kNeighbours)
  knn_df <- data.frame(
    from = rep(row_ids, each = kNeighbours),
    to = row_ids[c(t(knn$id))],
    distance = c(t(knn$dist)),
    weight = 1 / (1 + c(t(knn$dist))),
    nNeighbour = rep(1:kNeighbours, times = length(row_ids))
  )
  
  # Add cluster info
  knn_df$from_cluster <- meta[knn_df$from, clusterCol]
  knn_df$to_cluster <- meta[knn_df$to, clusterCol]
  
  # Filter Central → Neighbour
  df <- knn_df[knn_df$from_cluster == Centralcluster & knn_df$to_cluster == NeighbouringCluster, ]
  df <- df[df$from %in% cells_central, ]
  
  # Add coordinates
  df <- merge(df, xy_cells[, c("x", "y")], by.x = "from", by.y = "row.names", all.x = TRUE)
  colnames(df)[colnames(df) %in% c("x", "y")] <- c("x_from", "y_from")
  df <- merge(df, xy_cells[, c("x", "y")], by.x = "to", by.y = "row.names", all.x = TRUE)
  colnames(df)[colnames(df) %in% c("x", "y")] <- c("x_to", "y_to")
  
  return(df)
}




CreateDistancesColumn <- function(Seuratobject, combined_distances, 
          clusterFrom=NULL, clusterTo=NULL, 
          clusterCol='seurat_clusters', # Column containing cell identities
          sampleCol='sample', #Column containing sample information
          method='percentile', # percentile or threshold
          distanceThreshold=150,  # if method=='threshold', what is the "near" vs "far" cutoff?
          percentileThreshold=0.15, # if method=='percentile', what is the "near" vs "far" cutoff?
          minNearDistance=0, maxNearDistance=Inf, minFarDistance=0, maxFarDistance=Inf,
          printPercentiles=F
          ) {
  
  ### Once the combined_distances object has been created using DistancesBySample()
  ## then you can pass your seurat object and the data.frame in order to create a new
  ## column in the seurat object which signifies whether cells are 'Near' or 'Far' 
  ## based on the selected criteria from the parameters.
  
  toCells <- rownames(Seuratobject@meta.data[Seuratobject@meta.data[[clusterCol]] == clusterTo, ])

  if (method=='threshold') {
    distClusters = c()
    for (cell in rownames(Seuratobject@meta.data)) {
      if (cell %in% combined_distances$from) {
        if (combined_distances[cell,]$distance <= distanceThreshold) { 
          distClusters<-append(distClusters, "Near")
        } else {
          distClusters<-append(distClusters, "Far")
        }
      } else if (cell %in% toCells) {
        distClusters<-append(distClusters, clusterTo)
      } else {
        distClusters<-append(distClusters, "Far")
      }
    }
  } else if (method=='percentile') {
    
    tempCol <- as.data.frame( rep('NA', length(rownames(Seuratobject@meta.data))), 
                              row.names = rownames(Seuratobject@meta.data))
    names(tempCol) <- 'Ident'
    for (samp in unique(Seuratobject@meta.data[[sampleCol]])) {
      
      tempCells <- rownames(Seuratobject@meta.data[Seuratobject@meta.data[[sampleCol]] == samp, ]) #Subset cells from each Sample
      bottomPercentile=quantile(combined_distances[rownames(combined_distances) %in% tempCells,]$distance, c(percentileThreshold))[[1]]
      topPercentile=quantile(combined_distances[rownames(combined_distances) %in% tempCells,]$distance, c(1-percentileThreshold))[[1]]
      
      if (printPercentiles) { 
        print( paste0("For sample ", samp, ": Top Thresh=", topPercentile, ", Bottom Thresh=", bottomPercentile) )
        }
      tempCol[ rownames( combined_distances[
                (rownames(combined_distances) %in% tempCells) & 
                (combined_distances$distance <= bottomPercentile) &
                (combined_distances$distance > minNearDistance) &
                (combined_distances$distance <= maxNearDistance),] 
                        ), "Ident"] <- paste0(clusterFrom, "_Near")
      tempCol[ rownames(combined_distances[
                (rownames(combined_distances) %in% tempCells) & 
                (combined_distances$distance >= topPercentile) &
                (combined_distances$distance > minFarDistance) &
                (combined_distances$distance <= maxFarDistance) ,]
                        ), "Ident"] <- paste0(clusterFrom, "_Far")
    }
    tempCol[ toCells, "Ident"] <- clusterTo
    distClusters <- tempCol[['Ident']]
    
  }
  
  return(distClusters)
}



