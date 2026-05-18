# If the app lives in the dir below, we can set up shinylive which will install ALL R packages
# and run the app in the users browser.
library(shinylive)
shinylive::export(appdir = "leaflet_design_app", destdir = "docs")
