# Mapping basics - R Ladies workshop
# By Marie-Pier Poulin
# 2023-10-30


# Load libraries
## For data
library(sf)
library(tidyverse)
library(mapview)
library(raster)
## For plotting examples
library(ggplot2)
library(scico)
library(ggspatial)
## For extra plotting
library(ggmap)
library(leaflet)

# 0) Set working directory ####################################################

# Replace this path with the path to the folder that contains the 'data' folder
# data can be downloaded for the krueger map example from: https://github.com/pratikunterwegs/elemove/tree/master/data
setwd("~/Downloads/RLadies_GGPlot and Mapping Workshop_Oct 2023/")


# 1) Prepare bounding box #####################################################

# Set the extent that we want to plot
bbox <- c(
  xmin = 330000,
  xmax = 393000,
  ymin = 7260000,
  ymax = 7298050
) 

bbox_sf <- bbox %>%
  st_bbox() %>%
  st_as_sfc() %>%
  st_crs(32736)



# 2) Read in data for mapping #################################################

## Read in elephant movement data --------------------------------
data <- st_read("./data/tracking_elephants/lines.shp") %>%
  st_transform(32736) %>% # Change coordinate reference system
  rename(id = name) %>%
  mutate(id = str_split(id, "-", simplify = T)[,1]) # Clean up ID column

# Look at class of movement data
class(data)

# Quickly map movement data
mapview(data)

# Get data from elephant 253
data_253 <- data %>%
  filter(id == "AM253")

# Get data from other elephants
data_rest <- data %>%
  filter(id %in% c("AM255", "AM99", "AM239", "AM308"))
rm(data)


## Get boundary of the park --------------------------------------
kruger <- st_read("./data/kruger_clip/kruger_clip.shp") %>%
  st_transform(32736)
mapview(kruger)

# Get inverse of the park
kruger_invert <- st_difference(
  st_as_sfc(st_bbox(kruger)),
  kruger
)

# Get Kruger point
kruger_point <- st_point(c(31.5, -24)) %>%
  st_sfc(crs = 4326) %>%
  st_transform(32736)


## Get rivers ----------------------------------------------------
rivers <- st_read("./data/river_crop/kruger_rivers_cropped.shp")
mapview(rivers)


## Get waterholes ------------------------------------------------
waterholes <- st_read("./data/waterholes/waterpoints_zambatis_2011.shp")
mapview(waterholes)


## Get temperature -----------------------------------------------
temp <- raster("./data/kruger_temp_200m.tif") %>%
  crop(extent(bbox))
mapview(temp)

## Transform into dataframe to plot
temp.df <- rasterToPoints(temp) %>%
  data.frame() %>%
  rename(temperature = kruger_temp_200m)
 


# 3) Map vector and raster data in {ggplot2} ##################################


# Mapping vector data ----------------------------------
ggplot() + # First, call the ggplot() function
  
  # Now we'll add a polygon - we use geom_sf() to add objects of class sf.
  geom_sf(data = kruger,  # The name of the sf dataframe with the spatial data
          fill = "antiquewhite", # Color to fill polygon
          col = "grey50", # Color of line around polygon
          linewidth = 0.3, # Width of line around polygon
          linetype = "dashed") + # Type of line around polygon

  # Let's add lines now
  geom_sf(data = data_253, # Sf dataframe with the line data
          linewidth = 0.15, # Width of lines
          col = "darkred", # Color of lines
          alpha = 0.5) + # Set transparency

  # Let's add points
  geom_sf(data = waterholes, # Sf dataframe with the point data
        col = "#05598C", # Color of points
        alpha = 0.9, # Transparency
        shape = 1, # Shape of the points
        size = 0.5) # Size of the points
  

# Mapping raster data ----------------------------------

ggplot() + # Again, call the ggplot() function first
  
  # Now let's add the raster data
  geom_tile(data = temp.df, # Dataframe (not raster object) with data from the raster
            aes(x = x, # Column with X coordinates
                y = y, # Column with Y coordinates
                fill = temperature), # Column with values of the cell - will be our color gradient!
             alpha = 0.9) + # Set transparency
  
  # We can also choose our own color gradient
  # More info on all our options here: https://ggplot2.tidyverse.org/reference/scale_gradient.html
  scale_fill_gradient(low = "#91bfdb", high = "#fc8d59")



# 4) Map elephant movements in Kruger NP #####################################

## Full data and code are available here:
## https://github.com/pratikunterwegs/elemove/tree/master

## The figure will be saved as 'fig_main'
fig_main <- ggplot() +
  
  # Add polygon of Kruger NP
  geom_sf(data = kruger, fill = "antiquewhite", col = "grey50", linewidth = 0.3, linetype = "dashed") +
  
  # Add raster with temperature data
  geom_tile(data = temp.df, aes(x = x, y = y, fill = temperature), alpha = 0.4, show.legend = F) +
  # Choose color gradient for temperature layer
  scale_fill_gradientn(colours = scico(20, palette = "vikO")) +
  
  # Add rivers
  geom_sf(data = rivers[is.na(rivers$seasonal), ], linewidth = 1, col = "#05598C", alpha = 0.35) +
  
  # Add movement data of many elephants and data of elephant 253
  geom_sf(data = data_rest, linewidth = 0.15, linetype = "solid", alpha = 0.2) +
  geom_sf(data = data_253, linewidth = 0.15, col = "darkred", alpha = 0.8) +
  
  # Add waterholes
  geom_sf(data = waterholes, col = "#05598C", alpha = 0.45) +
  
  # Add polygon for areas outside Kruger NP
  geom_sf(data = kruger_invert, fill = "grey80", alpha = 0.3, col = NA) +
  
  # Fix extent of the map - this is a super important step when layers have different extents!
  coord_sf(
    xlim = bbox[c("xmin", "xmax")], # Choose limits of X axis, based on our bounding box
    ylim = bbox[c("ymin", "ymax")], # Choose limits of Y axis, based on our bounding box
    expand = FALSE) # Does not add a small expansion factor to the limits - data and axes may overlap when FALSE.


## Look at the map we just made
fig_main



# 5) Customize the map #######################################################

## The new figure will be saved as 'fig_main2'
fig_main2 <- fig_main + # Keep the same base figure
  
  # Add North arrow
  annotation_north_arrow(
    style = north_arrow_minimal(
      text_size = 10,
      text_col = "black",
      line_col = "black",
      fill = "black"),
    location = "br") +
  
  # Add scale
  annotation_scale(
    height = unit(1, units = "mm"),
    style = "ticks",
    text_col = "black") +
  
  # Add rectangle around plot
  annotate(geom = "rect", fill = NA, col = "black", lwd = 0.3,
           xmin = bbox[1], xmax = bbox[2],
           ymin = bbox[3],ymax = bbox[4]) +
  
  # Add text labels on map
  annotate(geom = "text",
    x = bbox[c("xmin")] +
      c(20000, 30000),
    y = bbox["ymin"] +
      c(12600, 15400),
    label = c("Private\nNature\nReserves",
      "Kruger\nNational\nPark"),
    fontface = "italic",
    alpha = 0.7,
    size = 3.5,
    col = "black") +
  
  # Change theme
  theme_void(base_size = 10) 
  

## Look at figure
fig_main2



# 6) Save map #################################################################

# Export figure as a .png
ggsave(fig_main2,
       filename = "./figures/fig_map_wide.png",
       height = 9.68, width = 16,
       bg = "grey")


# The code for the full figure (with insets and text boxes) is available here: 
# https://github.com/pratikunterwegs/elemove/blob/master/04_plot_code.Rmd



# ::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::: #
                            # other mapping tools #
# ::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::: #

# I) ggmap ####################################################################
## More info here: https://journal.r-project.org/archive/2013-1/kahle-wickham.pdf
## It's easier to make nice maps when you have an API key!

# Get the extent we want for our map
kruger.LatLon <- st_transform(kruger, crs = "EPSG:4326")
extent(kruger.LatLon)

# Get our basemap
myMap <- get_stamenmap(bbox = c(left = 31.22342, bottom = -25.38062, right = 32.00499, top = -23.9748),
                       zoom = 10,
                       maptype = "terrain")
                       
# Look at our basemap
ggmap(myMap)



# II) mapview #################################################################
## More info here: https://r-spatial.github.io/mapview/

# Plot the temperature raster layer with the movement data
mapview(temp) + mapview(data_rest, zcol = "id")



# III) leaflet ###############################################################
## More info here: https://rstudio.github.io/leaflet/

# Change CRS of data to latitude & longitude - this is what leaflet needs!
waterholes.LonLat <- st_transform(waterholes, crs = "EPSG:4326")
data_rest.LonLat <- st_transform(data_rest, crs = "EPSG:4326")

# Make a leaflet map
waterholeMap <- leaflet() %>%
  addProviderTiles("CartoDB.Positron", group = "Carto Map (black & white)") %>%  
  addProviderTiles("CartoDB.VoyagerLabelsUnder", group = "Carto Map (color)") %>%  
  addProviderTiles("Esri.WorldImagery", group = "Esri World Imagery") %>%  
  addCircleMarkers(data = waterholes.LonLat,
                   stroke = TRUE,
                   color = "#05598C",
                   weight = 1,
                   fillOpacity = 0.5, 
                   radius = 3,
                   fillColor = "#05598C",
                   label= ~as.character(TYPE),
                   group = "Waterholes") %>%
  addLayersControl(
    baseGroups = c("Carto Map (black & white)", "Carto Map (color)", "Esri World Imagery"),
    position = "topleft",
    options = layersControlOptions(collapsed = FALSE))

# Look at the map
waterholeMap
