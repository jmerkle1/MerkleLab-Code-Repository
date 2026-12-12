##########Janitor Package Examples #####
####Automatically cleaning up column names
#Ellen Whittle
#oct 2023

#Janitor works well with Tidyverse, so load both packages
library(tidyverse)
library(janitor)

#Example dataset with clumsy names, often when imported from csv


df1 <- as.data.frame(matrix(ncol = 7))
names(df1) <- c("speciesName", "# of Observations**", "......observers",
                    "%cover", "repeat", "repeat", "$^@&distance")

colnames(df1) #look at the column names we created. Variable spacing, funky symbols, etc.

clean1 <- df1 %>%   
  clean_names()  #use the clean_names function

colnames(clean1) #spaces are replaced with underscore, symbols converted to words (# to number, % to percent, and repeated columns assigned numbers so that they are unique)

#Bonuses from this package--
    #I also like the tabyl function in this package for a fuller-featured frequency table
    #function get_dupes() will return duplicate records

