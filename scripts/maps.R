
# Loading Libraries ------------------------------------------------------


load_packages <- function(packages) {
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE)) {
      install.packages(pkg, dependencies = TRUE)
      library(pkg, character.only = TRUE)
    }
  }
}

packages <- c("terra",
              "tidyterra",
              "tidyverse",
              "tmap",
              "geodata",
              "cowplot",
              "grid")
load_packages(packages)


# Data Import ------------------------------------------------------------


pastures <- vect("shapefiles/PastureBoundaries/PastureBoundaries.shp") |> 
  mutate(Treatment = case_when(
    (startsWith(Pasture, "Bob's") | startsWith(Pasture, "Barker's")) & endsWith(Pasture, "W") ~ "PBG",
    (startsWith(Pasture, "Bob's") | startsWith(Pasture, "Barker's")) & endsWith(Pasture, "E") ~ "PG-VF",
    startsWith(Pasture, "MTORG") ~ "MTORG",
    startsWith(Pasture, "Refuge") ~ "SLG",
    .default = NA)) |> 
  filter(Treatment %in% c("MTORG"))

patches <- vect("shapefiles/PatchPaddockBoundaries/PatchPaddockBoundaries.shp") |> 
  mutate(Treatment = case_when(
    (startsWith(Pasture, "Bob's") | startsWith(Pasture, "Barker's")) & endsWith(Pasture, "W") ~ "PBG",
    (startsWith(Pasture, "Bob's") | startsWith(Pasture, "Barker's")) & endsWith(Pasture, "E") ~ "PG-VF",
    startsWith(Pasture, "MTORG") ~ "MTORG",
    startsWith(Pasture, "Refuge") ~ "SLG",
    .default = NA)) |> 
  filter(Treatment %in% c("MTORG"))


# Plotting Data ----------------------------------------------------------


(site_map <- tm_basemap("Esri.WorldGrayCanvas") +
             tm_shape(patches) +
             tm_borders(col = "red",
                        lwd = 1.7) +
             tm_shape(pastures) +
             tm_polygons(fill_alpha = 0,
                         col = "black",
                         lwd = 3) +
             tm_scalebar(position = c("left", "bottom"),
                         text.size = 0.8) +
             tm_compass(type = "arrow", position = c("left", "top"), size = 5) +
             tm_layout(frame = FALSE,
                       frame.lwd = 3))

tmap_save(site_map,
          filename = "maps/Site_Map.png",
          width = 5.48,
          height = 6.45,
          dpi = 600,
          bg = "transparent")
