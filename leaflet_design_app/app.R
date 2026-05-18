library(shiny)
library(leaflet)
library(sf)
library(openxlsx)
library(dplyr)

# --- App Configuration & Initial Data Load ---
# Match parameters from your generation script
pixel_size <- 10000
data_dir <- file.path("data", paste0("processed_data_res-", pixel_size))
sim_dir <- file.path("data", paste0("sim_po_pixel_res-", pixel_size))

# Load the base environment (border and grid)
env_file <- file.path(data_dir, "environment_pack.rds")
if(!file.exists(env_file)){ stop("Environment pack not found. Run generation script first.") }

env_list <- readRDS(env_file)
# leaflet uses WGS84 (EPSG:4326) for rendering. sf/leaflet handles reprojection automatically, 
# but it's computationally cheaper to transform the static border once at startup.
be_border_wgs84 <- st_transform(env_list$be_border_sf_km, 4326)
be_subgrid_wgs84 <- st_transform(env_list$be_subgrid_sf_km, 4326)

# UI Definition
ui <- fluidPage(
  titlePanel("Interactive Design Simulation"),
  
  sidebarLayout(
    sidebarPanel(
      h4("Design parameters"),
      sliderInput(inputId="b_thin", label="Sampling Bias (b0):", 
                  min=-4.0, max=0.0, value=-2.0, step=0.25,
                  animate=animationOptions(interval=1000)),
      
      selectInput(inputId="design_alg", label="Design Algorithm:",
                  choices=c("stratified", "rejection", "weighted_pred_var"),
                  selected="stratified"),
      hr(),
      p(strong("Interactive map:")),
      p("- Gray grid: Possible sites"),
      p("- Black dots: Simulated point process"),
      p("- Red squares: Selected design sites")
    ),
    
    mainPanel(
      leafletOutput("designMap", width="100%", height="80vh")
    )
  )
)

# Server Logic
server <- function(input, output, session) {
  
  # Reactive block to load the correct dataset based on inputs
  mapData <- reactive({
    b0 <- input$b_thin
    alg <- input$design_alg
    
    # Load sims 
    sim_file <- file.path(sim_dir, paste0("point_process_sim_b0-", b0, ".rds"))
    req(file.exists(sim_file)) # stops if file is missing
    sim_pack <- readRDS(sim_file)
    sim_sf_wgs84 <- st_transform(sim_pack$simulated_points, 4326)
    
    # Load designs 
    exp_name <- paste("demo_test", alg, sep="_")
    print(exp_name)
    print(alg)
    print(b0)
    res_file <- file.path("runs", exp_name, paste0(exp_name, "_b0-", b0, "_results.xlsx"))
    print(res_file)
    req(file.exists(res_file))
    design_df <- read.xlsx(res_file)
    
    # Get design sites and geometries
    design_index <- design_df$m_sites
    design_sites_sf <- be_subgrid_wgs84[design_index, ]
    list(points=sim_sf_wgs84, sites=design_sites_sf)
  })
  
  # Static base map setup (rendered only once)
  output$designMap <- renderLeaflet({
    leaflet() %>%
      addProviderTiles(providers$CartoDB.Positron) %>%
      # Add the Belgian border
      addPolygons(data=be_border_wgs84, color="black", weight=2, fill=FALSE) %>%
      # Add the base subgrid (light gray)
      addPolygons(data=be_subgrid_wgs84, color="#B6B6B6", weight=0.5, fillColor="transparent", fillOpacity=0.1)
  })
  
  # Observer to update dynamic layers (Points & Design Sites)
  observe({
    req(mapData()) # Ensure data is loaded
    dat <- mapData()
    
    leafletProxy("designMap") %>%
      clearGroup("sim_points") %>%
      clearGroup("design_sites") %>%
      
      # Add new simulated points
      addCircleMarkers(data=dat$points, 
                       radius=2, 
                       color="black", 
                       stroke=FALSE, 
                       fillOpacity=0.6, 
                       group="sim_points") %>%
      
      # Add new design sites (full squares)
      addPolygons(data=dat$sites, 
                  color="red", 
                  weight=1, 
                  fillColor="red", 
                  fillOpacity=0.5, 
                  group="design_sites",
                  popup=~paste("Site ID:", sf_id)) # Adds a popup when you click the red square!
  })
}

# Run App
shinyApp(ui=ui, server=server)