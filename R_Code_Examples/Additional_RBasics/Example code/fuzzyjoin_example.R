#fuzzy join example ###########################################################
#Molly Caldwell ###############################################################
#9 October 2023 ###############################################################

#load libraries
library(tidyverse)
library(fuzzyjoin)

#create two datasets of names to match
d1 <- data.frame(names = c("iris", "lily", "rose", "lavender")) #correct names
d2 <- data.frame(names = c("iriss", "lilly", "clover", "rase", "rosee", "lavendar", "lavendarrr")) #"messy" names

#now, use fuzzy join to match correct and messy names
j <- stringdist_join(d1, d2, by = "names", max_dist = 2, method = "lv", 
                     mode = "left") #look at first website below to learn about the "method" argument
j #view matched names

#useful resources
#https://search.r-project.org/CRAN/refmans/stringdist/html/stringdist-metrics.html
#https://github.com/dgrtwo/fuzzyjoin