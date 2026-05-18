################################################################################
# Script to demo changing designs under different data conditions
################################################################################

library(dplyr)
library(exactextractr)
library(geostatsp)
library(ggplot2)
library(ragg)
library(INLA)
library(inlabru)
library(optparse)
library(openxlsx)
library(parallel)
library(sf)
library(spatstat.geom) 
library(spatstat.random) 
library(gstat)
library(stringr)
library(terra) 
library(tidyterra)
library(matrixcalc)

print(sessionInfo())
# Create command line arguments
parser <- OptionParser()
parser <- add_option(parser, "--working_dir", type="character", default=".", help="Path to the directory containing code to source for the main script and associated functions")
parser <- add_option(parser, "--shared_modules", type="character", default=".", help="Path to the directory containing code shared between multiple projects")
parser <- add_option(parser, "--data_dir", type="character", default="data", help="Directory to in which preprocessed covariate data is saved")
parser <- add_option(parser, "--exp_name", type="character", default="demo_test", help="Name of current experiment, which is used for dir to save output")
parser <- add_option(parser, "--m", type="integer", default=20, help="Number of sites to recommend as outcome of design.")
parser <- add_option(parser, "--design_alg", type="character", default="stratified", help="Algorithm used for design optimization")
parser <- add_option(parser, "--pixel_size", type="integer", default=10000, help="Size of survey sites or pixels")
parser <- add_option(parser, "--p_max", type="double", default=0.7, help="Cutoff for rejection sampling. Will use minimum of p_max or proportional intensity.") 

if (interactive()) {
  exp_args <- parse_args(parser, args = c("--working_dir=.", "--data_dir=D:/data" ,
                                          "--shared_modules=C:/Users/msavery/OneDrive - UGent/Documents/ghent_phd_spatial_doe/code/optimal_design_integrated_comparison",
                                          "--design_alg=rejection","--m=20")) 
                                          #"--design_alg=weighted_pred_var","--m=20")) 
                                          #"--design_alg=stratified","--m=20")) 
} else {
  exp_args <- parse_args(parser)
}

seed_sim <- 11
set.seed(seed_sim)
# Get other functions
source(file.path(exp_args$shared_modules, "data_functions.R"))
source(file.path(exp_args$working_dir, "data_func.R"))
source(file.path(exp_args$working_dir, "model_func.R"))
design_alg <- exp_args$design_alg
exp_name <- paste(exp_args$exp_name, design_alg, sep="_")
data_dir <- file.path(exp_args$data_dir)
exp_dir <- file.path(exp_args$working_dir, "leaflet_design_app", "runs", exp_name)
fig_dir <- file.path(exp_dir, "figures")
dir.create(exp_dir, recursive=T)
dir.create(fig_dir)
m <- exp_args$m
p_max <- exp_args$p_max
pixel_size <- exp_args$pixel_size
# Name of prepped environmental data
# Need to save these in separate folder for app to work with shinylive
# so that we host on github pages
save_dir <- file.path(exp_args$working_dir, "leaflet_design_app", "data", paste("processed_data_res-", pixel_size, sep="")) 
save_dir_sim <- file.path(exp_args$working_dir, "leaflet_design_app", "data", paste("sim_po_pixel_res-", pixel_size, sep="")) 
dir.create(save_dir_sim, recursive=T)
dir.create(save_dir, recursive=T)
save_file <- file.path(save_dir, paste("environment_pack.rds", sep=""))
if (!file.exists(save_file)){
  print(paste("File:", save_file, "not found. Creating new environment pack."))
  prepare_covar_data(data_dir, save_dir, save_file, pixel_size, seed_sim)
}
environment_list <- readRDS(save_file)
be_border_sf_km <- environment_list$be_border_sf_km
be_subgrid_sf_km <- environment_list$be_subgrid_sf_km
stopifnot(environment_list$pixel_size==pixel_size)
template_raster_km <- rast(ext(be_border_sf_km), crs=crs(be_border_sf_km), resolution=c(pixel_size/1000,pixel_size/1000))
# Get full grid again for plotting
be_fullgrid <- terra::as.polygons(template_raster_km, aggregate = FALSE) %>% st_as_sf()
# Will generate PO datasets for a set of intercepts
intercept_list <- seq(from=-4, to=0, by=0.25)
# List for checking which are model-based methods
model_based_designs <- c("rejection", "weighted_pred_var")
for (b0_thin in intercept_list){
  sim_save_file <- file.path(save_dir_sim, paste("point_process_sim_b0-", b0_thin,".rds", sep=""))
  if (file.exists(sim_save_file)){
    next
  }
  spatial_field_params <- list(sigma2 = 0.5, phi = 5, nu = 1)
  params <- list(
    betas = list(
      intercept = -2,
      agg_evi = -0.33,
      agg_elev = 0.31,
      frac_2 = -0.1,
      frac_12 = -0.5,
      frac_24 = 0.3
    ),
    sampling_bias_betas = list(
      intercept_b = b0_thin,
      closest_road = -0.85
    ),
    spatial_field = spatial_field_params
  )
  # uses 1 sim per intercept perm
  n_sim <- 1
  # No correlation induction between covariates atm.
  sim_env <- sim_virtual_environment(params, be_subgrid_sf_km, template_raster_km, be_border_sf_km, seed_sim, pixel_size, save_dir, corr_mat=NULL)
  sim_po <- sim_po_data(params, sim_env$log_intensity_surface, be_subgrid_sf_km, template_raster_km, be_border_sf_km, 
                        seed_sim, n_sim, save_dir, thinning=T)
  # n_sim is 1 so get the only list element 
  sim_sf <- sim_po$po_data[[1]]
  
  p <- ggplot() +
    geom_sf(data=be_subgrid_sf_km, color=alpha("#B6B6B6", 0.5)) +
    geom_sf(data=sim_sf, color=alpha("black",0.5), size=0.7) +
    geom_sf(data = be_border_sf_km, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
    coord_sf(datum = st_crs(be_border_sf_km)) +
    scale_fill_viridis_c(begin=0.2, end=1,alpha=0.7, option="plasma") +
    theme_minimal()
  if (interactive()){
    print(p)
  }
  fig_name <- file.path(save_dir_sim, paste("point_process_sim_b0-", b0_thin,".png", sep=""))
  ggsave(fig_name, plot=p, dpi=300, width=10, height=10, units="cm", bg = "white")
  
  # Need to serialize spatrasters for datapack
  ints_wrapped <- terra::wrap(sim_env$log_intensity_surface)
  linear_comb_wrapped <- terra::wrap(sim_env$linear_comb)
  rast_field_wrapped <- terra::wrap(sim_env$field)
  sim_env_wrap <- list(
    log_intensity_surface = ints_wrapped,
    linear_comb = linear_comb_wrapped,
    field = rast_field_wrapped
  )
  data_pack <- list(simulated_points=sim_sf, sim_env=sim_env_wrap)
  saveRDS(data_pack, sim_save_file)
}

# Once datasets are generated, make the designs
for (b_thin in intercept_list){
  sim_save_file <- file.path(save_dir_sim, paste("point_process_sim_b0-", b_thin,".rds", sep=""))
  if (!file.exists(sim_save_file)){
    warning(paste("Sim file not found:", sim_save_file, ". Skipping!"))
    next
  }
  po_pack <- readRDS(sim_save_file)
  sim_sf <- po_pack$simulated_points
  log_intensity_surface <- terra::unwrap(po_pack$sim_env$log_intensity_surface)
  # Remake template raster for sim spatial field from ppd 
  template_raster_km <- rast(ext(be_border_sf_km), crs=crs(be_border_sf_km), resolution=c(pixel_size/1000,pixel_size/1000))
  stopifnot(environment_list$pixel_size==pixel_size)
  # Prep for model fit
  if (design_alg %in% model_based_designs){
    sim_coords <- st_coordinates(sim_sf)
      mesh <- build_mesh(sim_coords, be_border_sf_km, crs(be_border_sf_km), mesh_debug=FALSE)
      p <- ggplot() + 
        gg(data=mesh) +
        geom_sf(data = be_border_sf_km, color=alpha("black",0.9),linewidth=1.5, fill='transparent') +
        theme_minimal()+
        ggtitle("Mesh over Belgium")
      fig_name <- file.path(exp_dir, "figures", paste("be_mesh_b0-", b_thin, ".png", sep=""))
      ggsave(fig_name, plot=p, dpi=300, width=10, height=10, units="cm", bg = "white")
  }
  if (design_alg=="weighted_pred_var"){
    print(paste("Evaluating prediction variance weighted by data set:", b_thin))
    model_utility <- design_weighted_pred(sim_sf, be_subgrid_sf_km, be_border_sf_km, mesh, m)
    max_info <- sort(model_utility, index.return=TRUE, decreasing=TRUE)
    design_index <- max_info$ix[1:m]
    be_subgrid_sf_km$util <- model_utility
    design_sites_1 <- be_subgrid_sf_km[design_index,]
  } else if (design_alg=="stratified"){
    print(paste("Creating design based on stratified sample"))
    design_index <- design_stratified_sampling(be_subgrid_sf_km, sim_sf, m)
    design_sites_1 <- be_subgrid_sf_km[design_index, ]
    #design_sites_1 <- be_fullgrid[design_index, ]
  } else if (design_alg=="rejection"){
    design_output <- design_rejection(be_subgrid_sf_km, sim_sf, be_border_sf_km, mesh, m, p_max)
    design_index <- design_output[[1]]
    preds <- design_output[[2]]
    be_subgrid_sf_km$util <- preds
    design_sites_1 <- be_subgrid_sf_km[design_index, ]
  } else{
    stop("No other designs implemented")
  }
  fig_title <- paste0(design_alg, " design, with (b0 = ", b_thin, ")")
  fig_name <- file.path(exp_dir, "figures", paste0("design_alg-", design_alg, "_b0-", b_thin, ".png"))
  # base grid
  p <- ggplot() +
    #geom_sf(data=be_fullgrid, color=alpha("#B6B6B6", 0.5), fill='transparent')
    geom_sf(data=be_subgrid_sf_km, color=alpha("#B6B6B6", 0.5), fill='transparent')
  # Add utility surface if rejection algorithm is used
  if (design_alg %in%model_based_designs){
    p <- p + geom_sf(data=be_subgrid_sf_km, aes(fill=util), color=alpha("#B6B6B6", 0.5))
  }
  # Add simulation points and border 
  p <- p +
    geom_sf(data=sim_sf, color=alpha("black",0.5), size=0.5) +
    geom_sf(data=be_border_sf_km, color=alpha("black",0.9), linewidth=1.0, fill='transparent') +
    geom_sf(data=design_sites_1, color=alpha("red",1), fill=alpha("red", 0.5), size=0.5) +
    coord_sf(datum=st_crs(be_border_sf_km), clip='off') + # clip='off' prevents edge sites from disappearing
    scale_fill_viridis_c(begin=0.2, end=1, alpha=0.7, option="plasma") +
    labs(title=fig_title) +
    theme_minimal()
  
  if (interactive()){
    print(p)
  }
  fig_name <- file.path(exp_dir, "figures", paste0("design_alg-", design_alg, "_b0-", b_thin, ".png"))
  ggsave(fig_name, plot=p, dpi=300, width=10, height=10, units="cm", bg = "white")
  
  print("Writing results")
  design_df <- data.frame(m_sites=design_index)
  xlsx_list <- list("design"=design_df)
  write.xlsx(xlsx_list, file=file.path(exp_dir, paste(exp_name, "_b0-", b_thin, "_results.xlsx", sep="")), rowNames=F)
}


