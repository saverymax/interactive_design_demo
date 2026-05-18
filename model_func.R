fit_inlabru <- function(sim_po, be_border_sf_km, covar_grid, mesh){
  
  spde_matern <- inla.spde2.pcmatern(mesh = mesh, alpha = 2, constr = FALSE, prior.range = c(5, 0.01), prior.sigma = c(0.5, 0.01))
  formula_inlabru <-  geometry ~ -1 + intercept(1, model="linear", mean.linear=-3, prec.linear=1) + closest_road(covar_grid, model = "linear") + 
    agg_evi(covar_grid, model = "linear") + agg_elev(covar_grid, model = "linear") + frac_2(covar_grid, model = "linear") +
    frac_12(covar_grid, model = "linear") + frac_24(covar_grid, model = "linear") + 
    field(geometry, model = spde_matern)
  
  lgcp_fit <- inlabru::lgcp(formula_inlabru, data=sim_po, samplers=list(geometry = be_border_sf_km), domain = list(geometry = mesh), 
                            options = list(num.threads=1, control.inla=list(int.strategy = 'eb', strategy="laplace"),
                                           control.fixed=list(prec=.001^2),
                                           control.compute=list(config=TRUE)))
  return(lgcp_fit)
}
