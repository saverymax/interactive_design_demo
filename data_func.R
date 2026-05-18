# Liu 2020 rejection sampling
design_rejection <- function(be_subgrid_sf_km, sim_y0, be_border_sf_km, mesh, m, p_max){
  print("Predicting over design region for rejection design")
  lgcp_fit_iter <- fit_inlabru(sim_y0, be_border_sf_km, be_subgrid_sf_km, mesh)
  pred_locs <- st_centroid(be_subgrid_sf_km)
  pred_locs <- cbind(pred_locs, st_drop_geometry(be_subgrid_sf_km))
  formula_pred <-  geometry ~ -1 + intercept + closest_road + agg_evi + agg_elev + frac_2 + frac_12 + frac_24 + field
  predictions <- predict(lgcp_fit_iter, newdata=pred_locs, formula = formula_pred)
  rejection_design <- c()
  # Correction of for transformation
  all_exp_ints <- exp(predictions$mean + (predictions$sd^2)/2)
  max_ints <- max(all_exp_ints)
  sites <- nrow(be_subgrid_sf_km)
  max_attempts <- sites * 1000
  attempts <- 0
  print(all_exp_ints)
  while((length(rejection_design) < m) && (attempts < max_attempts) ){
    site_i <- sample(1:sites, 1, replace=F)
    p_draw <- runif(1)
    exp_ints <- all_exp_ints[site_i]
    p_ints <- exp_ints / max_ints
    p_accept <- min(p_max, p_ints)
    if((p_draw < p_accept) && !(site_i %in% rejection_design)){
      print(paste("Site accepted:", site_i))
      rejection_design <- c(rejection_design, site_i)
    }
    attempts <- attempts + 1
    if (attempts >= max_attempts) {
      stop("Maximum attempts reached. Design not found. Intensity is potentially too low.")
    }
  }
  return(list(design=rejection_design, pred=predictions$mean))
}

# Similar to Mondain-Monval 2024
design_weighted_pred <- function(sim_sf_pd, subgrid, border, mesh, m){
  lgcp_fit_iter <- fit_inlabru(sim_sf_pd, border, subgrid, mesh)
  pred_locs <- st_centroid(subgrid)
  pred_locs <- cbind(pred_locs, st_drop_geometry(subgrid))
  formula_pred <-  geometry ~ -1 + intercept + closest_road + agg_evi + agg_elev + frac_2 + frac_12 + frac_24 + field
  predictions <- predict(lgcp_fit_iter, newdata=pred_locs, formula = formula_pred)
  # Count the number of points in each cell
  point_counts <- st_intersects(subgrid, sim_sf_pd, sparse=F)
  pp_counts <- apply(point_counts, MARGIN=1, FUN=sum)
  # Create condition for 0 observations
  pp_counts[which(pp_counts==0)] <- 1
  #weighted_preds <- (predictions$sd^2) / pp_counts
  # Target the "halos" or gaps in points around clusters.
  # $$Utility = \frac{Var(x) \times Expected\_Points(x)}{Actual\_Counts(x) + 1}$$
  halo_preds <- ((predictions$sd^2) * exp(predictions$mean)) / pp_counts
  return(halo_preds) 
}

# Design that stratifies sites with observations and sites without. 
design_stratified_sampling <- function(subgrid, sim_y0, m){
  set.seed(12)
  # Get unsampled sites 
  unsampled_n <- floor(m / 2)
  sampled_n <- m - unsampled_n
  unsampled_sites <- design_unsampled_regions(subgrid, sim_y0, unsampled_n)
  point_counts <- st_intersects(subgrid, sim_y0, sparse=F)
  pp_counts <- apply(point_counts, MARGIN=1, FUN=sum)
  sampled_idx <- which(pp_counts>0)
  if (length(sampled_idx) > sampled_n){
    # For standalone design, there will always be more (counts > 0) than desired design locations, unless
    # data is very sparse
    sampled_sites <- sample(sampled_idx, sampled_n, replace=F)
  }else{
    # we can also repeat sites in training data for GP training
    sampled_sites <- sample(sampled_idx, sampled_n, replace=T)
  }
  strat_sampled <- c(unsampled_sites, sampled_sites)
  return(strat_sampled)
}

design_unsampled_regions <- function(be_subgrid_sf_km, sim_y0, m){
  n_sites <- nrow(be_subgrid_sf_km)
  site_ids <- seq(1:n_sites)
  point_counts <- st_intersects(be_subgrid_sf_km, sim_y0, sparse=F)
  pp_counts <- apply(point_counts, MARGIN=1, FUN=sum)
  counts_sorted <- sort(pp_counts, index.return=TRUE, decreasing=F)
  n_sample <- floor(length(pp_counts) / 3)
  # m should be smaller
  stopifnot(m < n_sample)
  min_n <- counts_sorted$ix[1:n_sample]
  design_unsampled <- sample(min_n, m, replace=F)
  return(design_unsampled)
}

prepare_covar_data <- function(data_dir, save_dir, save_file, pixel_size, seed_sim){
  #map_path <- file.path(data_dir, "maps", "flanders_border", "Shapefile", "Refprv.shp")
  map_path <- file.path(data_dir, "maps", "belgium_border", "adminvector_3812.gpkg")
  st_layers(file.path(map_path))
  belgium_map <- st_read(file.path(map_path), layer = "belgianterritory")
  be_border <- belgium_map$shape
  # Need to remove z dimension for later
  be_border <- st_zm(be_border)
  be_border <- st_union(be_border)
  class(be_border)
  plot(be_border)
  
  # Unfortunately it is necessary to get rid of those other random slivers
  be_border_polygon <- st_cast(be_border, "POLYGON")
  be_border_polygon
  class(be_border_polygon)
  class(be_border_polygon[[1]])
  plot(st_sfc(be_border_polygon[[1]]))
  
  ## Get the first polygon which is the border
  be_border_final <- be_border_polygon[[1]]
  ## We still need sf object
  ##projMercator<-"+proj=merc +a=6378137 +b=6378137 +lat_ts=0 +lon_0=0 +x_0=0 +y_0=0 +k=1 +units=km +nadgrids=@null +wktext +no_defs"
  be_border_final <- st_sfc(be_border_final, crs=st_crs(belgium_map))
  be_border_final <- st_as_sf(be_border_final)
  be_border_final <- st_concave_hull(be_border_final, 0.025)
  # Save for later
  #be_vec <- vect(be_border)
  #writeVector(be_vec, "be_border.shp")
  
  # Let's see the processed map
  p <- ggplot() +
    geom_sf(data = be_border_final, color=alpha("blue",0.9), fill='transparent') +
    theme_minimal() + 
    ggtitle("Belgium border")
  fig_name <- file.path(save_dir, paste("be_border.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Sum of greenness index from greenup to dormancy
  # Missing data due to farmland not meeting the greenness threshold
  evi_path <- file.path(data_dir, "be_modis_evi", "MCD12Q2.061_EVI_Area_0_doy2018001_aid0001.tif")
  file.exists(evi_path)
  evi_rast <- terra::rast(evi_path)
  # Project full raster then crop.
  evi_rast_prj <- terra::project(evi_rast, crs(belgium_map))
  
  # Corfine landcover
  lc_path <- file.path(data_dir, "corfine_landcover", "U2018_CLC2018_V2020_20u1.tif")
  file.exists(lc_path)
  lc_rast <- terra::rast(lc_path)
  # Project full raster then crop.
  lc_rast_prj <- terra::project(lc_rast, crs(belgium_map))
  # Crop to BE
  crop_evi_rast <- terra::crop(evi_rast_prj, be_border_final)
  crop_lc_rast <- terra::crop(lc_rast_prj, be_border_final)
  # Additional covars
  elev_path <- file.path(data_dir, "be_nasa_elevation_model", "NASADEM_NC.001_NASADEM_HGT_doy2000042_aid0001.tif")
  file.exists(elev_path)
  # Only run projecting and cropping if the cropped file does not yet exist
  crop_elev_filename <-  file.path(data_dir, "be_nasa_elevation_model", "elev_crop_fl_wn.tif")
  file.exists(crop_elev_filename)
  if (!file.exists(crop_elev_filename)){
    elev_rast <- terra::rast(elev_path)
    print(st_crs(elev_rast))
    print(plot(elev_rast))
    # Project full raster then crop.
    # This step is slow
    elev_rast_prj <- terra::project(elev_rast, crs(belgium_map))
    print(res(elev_rast))
    print(res(elev_rast_prj))
    # And this step is slow
    crop_elev_rast <- terra::crop(elev_rast_prj, be_border_final)
    writeRaster(crop_elev_rast, crop_elev_filename, overwrite=T)
  }else{
    crop_elev_rast <- rast(crop_elev_filename)
  }
  plot(crop_elev_rast)
  
  #road_path <- file.path(data_dir, "hh_belangrijke_en_aan_wegen_2021", "hh_belangrijke_en_aan_wegen_2021.shp")
  road_path <- file.path(data_dir, "belgium_all_roads", "Top10Vector_gpkg_L08.gpkg")
  st_layers(road_path)
  be_roads <- st_read(file.path(road_path), layer="RO_roadsegment")
  # 1 is highways, 3 is primary roads
  #be_roads <- be_roads[be_roads$roadstatus==1 | be_roads$roadstatus==3,]
  be_roads <- be_roads[be_roads$roadstatus==1,]
  print(dim(be_roads))
  be_roads <- st_transform(be_roads, st_crs(be_border_final))
  
  p <- ggplot() +
    geom_sf(data = be_border_final, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    geom_sf(data=be_roads, color=alpha("red",0.5), size=0.5) +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_roads.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  p <- ggplot() +
    geom_spatraster(data=crop_evi_rast) +
    geom_sf(data = be_border_final, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7, na.value="transparent") +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_evi.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  p <- ggplot() +
    geom_spatraster(data=crop_lc_rast) +
    geom_sf(data = be_border_final, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7, na.value="transparent") +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_landcover.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  p <- ggplot() +
    geom_spatraster(data=crop_elev_rast) +
    geom_sf(data = be_border_final, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7) +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_elev.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Next step: discretize the region
  template_raster <- rast(ext(be_border_final), crs=crs(be_border_final), resolution=c(pixel_size, pixel_size))
  stopifnot(crs(template_raster)==crs(be_border_final))
  stopifnot(crs(template_raster)!="")
  # Grid from raster so the two match
  be_fullgrid <- terra::as.polygons(template_raster, aggregate = FALSE) %>% st_as_sf()
  be_subgrid <- st_intersection(be_fullgrid, st_geometry(be_border_final))
  print(paste("Number of sites:", nrow(be_subgrid)))
  
  p <- ggplot() +
    geom_spatvector(data=be_subgrid, color=alpha("black", 0.4)) +
    geom_sf(data = be_border_final, color=alpha("blue",0.9), fill='transparent') +
    theme_minimal() +
    ggtitle(paste(pixel_size, "m grid", sep=""))
  fig_name <- file.path(save_dir, paste("be_grid.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Aggregate the resolution of the raster to the resolution of the grid we are using
  evi_buff <- exact_extract(crop_evi_rast, be_subgrid, "mean", progress=F)
  elev_buff <- exact_extract(crop_elev_rast, be_subgrid, "mean", progress=F)
  be_subgrid_sf <- st_sf(be_subgrid)
  be_subgrid_sf$agg_evi <- evi_buff
  be_subgrid_sf$agg_elev <- elev_buff
  p <- ggplot() + 
    geom_sf(data=be_subgrid_sf, aes(fill=agg_evi), color=alpha("#B6B6B6", 0.5)) +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7) +
    theme_minimal()+
    ggtitle("Aggregated covariates")
  fig_name <- file.path(save_dir, paste("be_aggregated_evi.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  p <- ggplot() + 
    geom_sf(data=be_subgrid_sf, aes(fill=agg_elev), color=alpha("#B6B6B6", 0.5)) +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7) +
    theme_minimal()+
    ggtitle("Aggregated covariates")
  fig_name <- file.path(save_dir, paste("be_aggregated_elev.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Imputation
  # In the previous plots there were a few missing values, even after aggregation
  be_subgrid_sf <- be_subgrid_sf %>% mutate(agg_evi= replace(agg_evi, is.na(agg_evi), mean(agg_evi, na.rm=TRUE)))
  p <- ggplot() + 
    geom_sf(data=be_subgrid_sf, aes(fill=agg_evi), color=alpha("#B6B6B6", 0.5)) +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7) +
    theme_minimal()+
    ggtitle("Aggregated covariates in Belgium")
  fig_name <- file.path(save_dir, paste("be_imputed_evi.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Create fractional version of landcover covariates
  # Will transform subgrid to raster crs, which is faster
  lc_ext_frac <- exact_extract(lc_rast, be_subgrid_sf, "frac", progress=F)
  colnames(lc_ext_frac)
  dim(lc_ext_frac)
  max_cols <- max.col(lc_ext_frac)
  max_col_names <- colnames(lc_ext_frac)[max_cols]
  str_sub(max_col_names, 6, -1)
  mode_sites <- as.numeric(str_sub(max_col_names, 6, -1))
  mode_sites
  covar_names <- c("frac_1", "frac_2", "frac_3", "frac_4", "frac_10", "frac_12", "frac_18", "frac_20", "frac_21", "frac_24", "frac_25", "frac_25", "frac_26", "frac_27", "frac_41", "frac_43", "frac_44")
  covar_labels <- c(
    "1 - Continuous urban fabric",
    "2 - Discontinuous urban fabric",
    "3 - Industrial or commercial units",
    "4 - Road and rail networks and associated land",
    "10 - Green urban areas",
    "12 - Non-irrigated arable land",
    "18 - Pastures",
    "20 - Complex cultivation patterns",
    "21 - Land principally occupied by agriculture with significant areas of natural vegetation",
    "23 - Broad-leaved forest",
    "24 - Coniferous forest",
    "25 - Mixed forest",
    "26 - Natural grasslands",
    "27 - Moors and heathland",
    "41 - Water bodies",
    "43 - Estuaries",
    "44 - Sea and ocean" )
  
  lc_ext_frac <- lc_ext_frac[, covar_names]
  print(colnames(lc_ext_frac))
  
  # Minimum distance to a highway
  # This step is slow as well 
  distances <- st_distance(be_subgrid_sf, be_roads)
  min_dist_roads <- apply(distances, FUN=min, MARGIN=1)
  # Leave roads in meters for parameter estimability, so do not / 1000 here.
  be_subgrid_sf$closest_road <- min_dist_roads
  p <- ggplot() +
    geom_sf(data=be_subgrid_sf, aes(fill=closest_road), color=alpha("#B6B6B6", 0.5)) +
    geom_sf(data = be_border_final, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    geom_sf(data=be_roads, color=alpha("red",0.5), size=0.5) +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7, option="plasma") +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_road_distances.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  # Can be helpful to standardize the predictors
  be_subgrid_sf$closest_road <- scale(be_subgrid_sf$closest_road)
  be_subgrid_sf$agg_evi <- scale(be_subgrid_sf$agg_evi)
  be_subgrid_sf$agg_elev <- scale(be_subgrid_sf$agg_elev)
  lc_ext_frac <- scale(lc_ext_frac)
  be_subgrid_sf <- bind_cols(be_subgrid_sf, lc_ext_frac)
  
  sv_temp <- vect(be_subgrid_sf)
  for(i in 1:length(covar_names[1:length(covar_names)])){
    covar <- covar_names[i]
    covar_label <- covar_labels[i]
    covar_rast <- terra::rasterize(sv_temp, crop_evi_rast, field=covar)
    p <- ggplot() + 
      geom_spatraster(data=covar_rast) +
      scale_fill_viridis_c(begin=0.2, end=1, option="viridis",alpha=0.8, na.value="white") +
      #geom_sf(data = prj_state, color=alpha("black",0.4), fill='transparent', linewidth=0.7) + 
      theme_minimal()+
      ggtitle(paste(covar_label, " in Belgium at sites of 10k resolution", sep=""))
    fig_name <- file.path(save_dir, paste("be_fractional-landcover-", covar_label, ".png", sep=""))
    ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  }
  
  # Now everything is at the resolution of the grid
  grid_area <- (pixel_size/1000)^2
  # Useful to add offset to dataframe, for GLM or other purpose
  be_subgrid_sf$area <- rep(grid_area, nrow(be_subgrid_sf))
  be_subgrid_sf$sf_id <- seq(1:nrow(be_subgrid_sf))
  
  # Important conversion step 
  be_subgrid_sf_km <- scale_geo(be_subgrid_sf, 1000)
  be_border_sf_km <- scale_geo(be_border_final, 1000)
  stopifnot(crs(be_subgrid_sf_km)==crs(be_border_sf_km))
  
  # Make raster_template in km as well.
  template_raster_km <- rast(ext(be_border_sf_km), crs=crs(be_border_sf_km), resolution=c(pixel_size/1000,pixel_size/1000))
  stopifnot(crs(template_raster_km)==crs(be_subgrid_sf_km))
  st_crs(template_raster_km)==st_crs(be_border_sf_km)
  stopifnot(crs(template_raster_km)!="")
  
  # Check for coordinate units
  stopifnot(st_bbox(be_border_final)/1000==st_bbox(be_border_sf_km))
  p <- ggplot() +
    geom_sf(data = be_border_sf_km, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    coord_sf(datum = st_crs(be_border_sf_km)) +
    theme_minimal()
  fig_name <- file.path(save_dir, paste("be_border_km.png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=21, height=18, bg="white", units="cm")
  
  data_pack <- list(be_subgrid_sf_km=be_subgrid_sf_km, be_border_sf_km=be_border_sf_km, 
                    pixel_size=pixel_size)
  saveRDS(data_pack, save_file)
}
