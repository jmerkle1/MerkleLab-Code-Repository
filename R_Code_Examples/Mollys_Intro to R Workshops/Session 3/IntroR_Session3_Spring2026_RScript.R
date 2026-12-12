# Intro to R: Session 3 #######################################################
## Spring 2026
## Molly Caldwell
###############################################################################

# website for plotting in R: https://r-graph-gallery.com/

#clear environment
rm(list = ls())

#install new packages(if needed, only run once)
# install.packages("RColorBrewer") #https://r-graph-gallery.com/38-rcolorbrewers-palettes.html
# install.packages("patchwork") #https://patchwork.data-imaginist.com/
# install.packages("ggpubr") #https://rpkgs.datanovia.com/ggpubr/
# install.packages("gapminder") #world socioeconomic data, https://github.com/jennybc/gapminder


#load packages
library(tidyverse)
library(RColorBrewer) #different color palettes we can use with graphs
library(patchwork) #allows us to combine graphs
library(ggpubr) #publication-ready plots
library(gapminder) #socioeconomic dataset

#We are going to visualize socioeconomic data by country from gapminder package
#view data
head(gapminder)

#First, let's creat a graph looking at year and population for the Americas
#create dataset with only countries in the Americas and years after 1960 from gapminder
am_data <- gapminder %>%
  filter(continent == "Americas" & year > 1960)

View(am_data) #view Americas data

# graph the relationship between year and population with am_data
ggplot(am_data, aes(x = year, y = pop)) + #ggplot sets up the data and x, y variables
  geom_point(aes(color = country))

# fancier graph of the relationship between year and population with am_data
ggplot(am_data, aes(x = year, y = pop)) + #ggplot sets up the data and x, y variables
  geom_point(aes(color = country, size = pop)) +  #add points to plot, colored by country and sized by pop
  geom_smooth(method ="lm", se = FALSE) + #add linear regression line, with no standard errors
  scale_y_log10() + #scale population by log10
  labs(title = "Americas population size",
       subtitle = "Relationship between year and pouplation size",
       y = expression(log[10](Population)), #expression allows us to put in mathematical expressions
       x = "Year") #set labels

# same plot, but remove color legend
ggplot(am_data, aes(x = year, y = pop)) + #ggplot sets up the data and x, y variables
  geom_point(aes(color = country, size = pop)) +  #add points to plot, colored by country and sized by pop
  geom_smooth(method ="lm", se = FALSE) + #add linear regression line, with no standard errors
  scale_y_log10() + #scale population by log10
  labs(title = "Americas population size",
       subtitle = "Relationship between year and pouplation size",
       y = expression(log[10](Population)), #expression allows us to put in mathematical expressions
       x = "Year") + #set labels
  guides(color = "none") # remove color legend

#Now, let's create 2 datasets to plot- one with Japan and one with Ireland data
japan_data <- gapminder %>%
  filter(country == "Japan") #Japan dataset

irel_data <- gapminder %>%
  filter(country == "Ireland") #Ireland dataset

#create a single plot with violin plots of both Japan and Ireland life expectancy
ggplot() +
  geom_violin(data = japan_data, aes(x = country, y = lifeExp, fill = country),
              alpha = 0.5) + #japan violin plot, alpha sets transparency, fill sets color
  geom_violin(data = irel_data, aes(x = country, y = lifeExp, fill = country),
              alpha = 0.5) + #ireland violin plot
  theme_bw() + #set graph appearance to bw theme
  theme(legend.position = "none") + #get rid of legend
  labs(title = "Japan and Ireland Life Expectancy",
       y = "Life Expectancy", 
       x = "Country") +
  coord_flip() #switches x and y axis to create horizontal violin plots

##########Patchwork (multiple) plots ###########################################

#Use patchwork to create separate plots for Ireland and Japan
##Ireland bubble chart
irel_plot <- ggplot(irel_data, aes(x = year, y = lifeExp, color = pop)) +
  geom_point(aes(size = pop)) + #set size of points to population
  theme_classic() + #set appearance of graph to classic theme
  theme(legend.position = "left") + #change legend position
  labs(title = "Ireland Life Expectancy",
       x = "Year", 
       y = "Life Expectancy",
       color = "Popluation",
       size = "Population") #add labels, color and size change legend labels

##Japan bar chart
japan_plot <- ggplot(japan_data) +
  geom_col(aes(x = year, y = lifeExp, fill = factor(year))) + #bar chart, colored by year (set as factor to get unique color for each year)
  scale_fill_brewer(palette = "Paired") + #set fill to RColorBrewer palette
  scale_y_continuous(breaks = seq(0, 90, by = 5)) + #set y axis breaks
  theme(legend.position = "none", #get rid of legend
        axis.text.x = element_text(size = 12, angle = 65, vjust = 0.6)) + #angle x-axis labels
  labs(title = "Japan Life Expectancy",
       x = "Year", 
       y = "Life Expectancy") #add labels

##patchwork, side-by-side plots
irel_plot / japan_plot

##########Faceted plot ########################################################

#create a facet_wrap plot of connected scatterplots for gdp per capita by year
##facet by continent, color by country, and use entire gapminder dataset
ggplot(gapminder, aes(x = year, y = gdpPercap, color = country)) +
  geom_point() + #create points with x= year and y = gdpPercap
  geom_line() + #create lines
  theme(legend.position = "none", #get rid of legend
        axis.text.x = element_text(angle = 65, vjust = 0.6)) + #angle x-axis labels
  labs(y = "GDP per capita", 
       x = "Year") +
  facet_wrap(vars(continent)) #create separate plots for each continent


########## ggpubr plots ########################################################

# create a density plot of Italy & Brazil & Australia life expectancy
gapminder %>% 
  filter(country %in% c("Australia", "Italy", "Brazil")) %>% 
  ggdensity(x = "lifeExp",
add = "mean", rug = TRUE,
color = "country", fill = "country",
palette = c("#00AFBB", "#E7B800", "#ff8533")) + 
  labs(x = "Life expectancy")
# you can find hex color codes here: https://www.w3schools.com/colors/colors_picker.asp

# boxplot of life expectancy with Kruskal-Wallis test
my_comparisons <- list( c("Australia", "Brazil"), c("Australia", "Italy"), 
                        c("Brazil", "Italy") )

gapminder %>% 
  filter(country %in% c("Australia", "Italy", "Brazil")) %>% 
ggboxplot(x = "country", y = "lifeExp",
          color = "country", palette =c("#00AFBB", "#E7B800", "#ff8533"),
          add = "jitter", shape = "country") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif")+ # Add significance levels
  stat_compare_means(label.y = 45) + # positon of global p-value label                                  
labs(x = "", y = "Life expectancy")

##########Mapview & Spatial Data ###############################################

#Here we are creating maps of spatial data (data with x,y coordinates)
#We are using a GPS tracking dataset of fishers (the animal) in New York

##install needed packages (only run once)
install.packages("mapview")
install.packages("move")
install.packages("sf")

##load packages
library(move) #for loading in GPS data from movebank
library(mapview) #for mapping data
library(sf) #for working with spatial data in R

#load fisher GPS location data from MoveBank (https://www.movebank.org/cms/movebank-main)
##we need to make a login to access the movebank data
loginStored <- movebankLogin(username="MovebankWorkshop", 
                             password="genericuserforthisexercise") 

##now we can pull the GPS data from movebank using the saved login
fisher.move <- getMovebankData(study = "Martes pennanti LaPoint New York",
                               login = loginStored)

#set data as an sf spatial object for working with and plotting
fisher.sf <- st_as_sf(fisher.move, crs = crs(fisher.move)) #crs defines how to identify the coordinates

#look at sf object
View(fisher.sf) # the geometry column has the coordinates for each location

#filter to two individuals
fisher.sf <- fisher.sf %>% 
  filter(tag_id %in% c(8623917, 8624887)) %>% #tag_id is the id for each individual
  mutate(tag_id = as.factor(tag_id)) #change the tag_id to a factor for plotting colors

#plot fisher locations
mapview(fisher.sf, zcol = "tag_id")
#zcol is the color argument
#we need to put the variable we're using for color in quotes


##########Group Activity #######################################################

#install and load datasets package for data you will use
install.packages("datasets")
library(datasets)

#load U.S. states dataset
##this link has info about data -> https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/state.html
##scroll down webpage to state.x77 heading to see information about each column

states <- data.frame(state.x77) #load data as dataframe
View(states) #view dataset, notice that the state names are rownames and not a column

##set row name (states) as a new state column
states <- states %>% 
  mutate(State = row.names(states))

##remove row name
row.names(states) <- NULL

#Use any variables within the states dataset to accomplish the following tasks:

##you can refer to this session's code and websites to build customized plots
##useful websites: https://r-graph-gallery.com/
##https://r-graphics.org/

#Task 1. create a faceted chart (use facet_wrap). Can you set the axes to allow for different values? 
#Hint: you will probably want to group the states by adding a column that groups based on another variable (e.g., states with population > 500k). Then you can facet by that grouped column.

#Task 2. combine 3 plots using patchwork and use the RColorBrewer package for colors. Can you make custom axes titles & change the size of their text? Can you change the transparency on a plot? Can you change the position of or remove any of the legends?

#Task 3. create a plot with some statistical summaries using ggpubr

#Extra challengs: if you have you own data try loading it in and plotting it!

