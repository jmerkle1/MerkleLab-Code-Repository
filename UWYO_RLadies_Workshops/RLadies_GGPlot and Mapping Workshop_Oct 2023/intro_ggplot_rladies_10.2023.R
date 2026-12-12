# Intro to ggplot: R Ladies workshop ###########################################
## 30 October 2023
## Molly Caldwell
###############################################################################

#clear environment
rm(list = ls())

#install new packages(if needed, only run once)
#install.packages("RColorBrewer") #https://r-graph-gallery.com/38-rcolorbrewers-palettes.html
#install.packages("patchwork") #https://patchwork.data-imaginist.com/
#install.packages("gapminder") #world socioeconomic data, https://github.com/jennybc/gapminder
#install.packages("GGally") #https://ggobi.github.io/ggally/

#load packages
library(tidyverse)
library(RColorBrewer)
library(patchwork)
library(gapminder)
library(GGally)

#view data- we're using socioeconomic data by country from gapminder package
head(gapminder)

#graph the relationship between year and population in the Americas
gapminder %>% #you can directly pipe the original dataset into filter and ggplot
  filter(continent == "Americas" & year > 1960) %>% #filter data to countries in the Americas and after 1960
  ggplot(aes(x = year, y = pop)) + #ggplot sets up the data and x, y variables
    geom_point(aes(color = country, size = pop)) +  #add points to plot, colored by country and sized by pop
    scale_y_log10() + #scale population by log10
    labs(title = "Americas population size",
         subtitle = "Relationship between year and pouplation size",
         y = expression(log[10](Population)), 
         x = "Year") #set labels

#use a linear model to look at relationship between the U.S. life expectancy and GDP
  ##first, filter dataset to U.S.
  us_data <- gapminder %>% filter(country == "United States")
  
  ##next, assess correlation and view data with ggally
  ggpairs(us_data[,c("lifeExp", "gdpPercap")])
  
  ##now, let's check the relationship with a linear model
  mod1 <- lm(lifeExp ~ gdpPercap, data = us_data)
  summary(mod1) #view model output
  
  ##finally, let's plot it!
  ggplot(us_data, aes(x = gdpPercap, y = lifeExp)) + 
    geom_point(color = "red", size = 2) +  #add points to plot
    geom_smooth(method ="lm", se = TRUE) + #add linear regression line, with standard errors
    labs(title = "U.S. life expectancy vs. GDP",
         y = "Life expectancy", 
         x = "GDP (per capita)") #set labels

#Next we're going to look at two countries at once: Japan and Ireland
#first, filter the data to each country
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
irel_plot + japan_plot

##########Faceted plot ########################################################

#create a facet_wrap plot of connected scatterplots for gdp per capita by year
##facet by continent, color by country, and use entire gapminder dataset
ggplot(gapminder, aes(x = year, y = gdpPercap, color = country)) +
  geom_point() +
  geom_line() +
  theme(legend.position = "none", #get rid of legend
        axis.text.x = element_text(angle = 65, vjust = 0.6)) + #angle x-axis labels
  labs(y = "GDP per capita", 
       x = "Year") +
  facet_wrap(vars(continent)) #create separate plots for each continent


##########Group Activity #######################################################

#install and load datasets package for data you will use
install.packages("datasets")
library(datasets)

#load U.S. states dataset
##this link has info about data -> https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/state.html
##scroll down webpage to state.x77 to see information about each column

states <- data.frame(state.x77) #load data as dataframe
View(states) #view dataset, notice that the state names are rownames and not a column

##set row name (states) as a new state column
states <- states %>% 
  mutate(State = row.names(states))

##remove row name
row.names(states) <- NULL

#Use any variables within the states dataset to accomplish the following tasks:

##you can refer to this session's powerpoint, code, and websites to build customized plots
##useful websites: https://r-graph-gallery.com/
##https://r-graphics.org/

#Task 1. create a faceted chart (use facet_wrap)

#Task 2. combine 3 plots using patchwork and use the RColorBrewer package for colors


