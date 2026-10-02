# Curation app launcher. From the repo root:
#   Rscript -e 'shiny::runApp("apps/curation", launch.browser = TRUE)'
# or open this file in RStudio and press "Run App".

root <- Sys.getenv("SDM_GAP_ROOT", normalizePath(file.path(getwd(), "..", "..")))
setwd(root)
for (f in list.files("R", full.names = TRUE)) source(f)
curation_app(root)
