 # Intro to R: Session 2 #######################################################
## Spring 2026
## Molly Caldwell

#This code loads in a dataset on WY bird surveys and a dataset on WY climate
#It uses several tidyverse package functions to clean up the data
#And then it goes through a few ways to initially explore the data
 
#For additional help: https://intro-to-r.weebly.com/modifying-data.html

#clear environment
rm(list = ls())

#change working directory
#change this to folder you want to be working from on your computer (where data is saved)
 setwd("~/OneDrive - University of Wyoming/Documents/UWyo/Teaching/Intro R Workshop Series/Spring 2026/Session 2/data/")

 getwd() #check that your working directory is correct

#load packages
library(tidyverse) #in this code we will just be working with the tidyverse package

#load in bird survey data (download from gdrive session 2 folder)
wy_bird <- read.csv("./WY_birdsurvey_raw.csv")

#load in annual climate data (download from gdrive session 2 folder)
wy_clim <- read.csv("./WY_annual_clim.csv")

#look at the wy_bird dataset
head(wy_bird) # this prints the first 10 rows in the console

#check the structure of the wy_bird dataset
str(wy_bird)

#set all counts in wy_bird to numeric
#we will use the tidyverse pipe symbol (%>%) to apply the mutate function to wy_bird
#the mutate function is used to either modify existing variables, or add a new variable
#in this case, we want to modify all the count columns (that are the count per year)
#the yearly count columns start with X, so we specify that we want to modify across 
#all columns starting with X
#then we apply the as.numeric function to these columns
#the .x within as.numeric(.x), is a placehoder that specifies that we are applying
#the as.numeric function to each of the columns starting with X 
wy_bird <- wy_bird %>%
  mutate(across(starts_with("X"), ~as.numeric(.x))) #will give NA warning because there is missing data

#check which column(s) have NAs
data_NA <- wy_bird %>% #creates new dataset (called data_NA) of NAs from wy_bird
  map(is.na) %>% #map runs functions across each variable (column)
  map_dfr(sum) #sums number of NAs per column, and puts them in a dataframe

#look at the output
View(data_NA)

#look at the variables that there are > 0 NAs
data_NA %>% 
  select_if(~any(. > 0)) #select_if allows us to select columns based on their values
  #in this case, we are selecting any columns whose values (denoted by .) are greater than 0
  #year 2020 has NAs because no data was collected due to COVID

#remove year 2020 data from wy_bird
wy_bird <- wy_bird %>%
  dplyr::select(-X2020) #putting the "-" before the column name will remove that column

#convert bird survey from wide to long format
#right now the data has all of its counts spread across several year columns (wide format)
#however, we would like all of the counts to be in the same column (long format),
#with year being in a separate column
wy_bird <- wy_bird %>% pivot_longer(cols = c(2:ncol(wy_bird)), #specify which columns 
                                    names_to = "year", values_to = "count") #specify names of column values

#look at the transformed dataset
View(wy_bird)

#now, let's get rid of the X in years
wy_bird <- wy_bird %>%
  mutate(year = str_replace(year, "X", "")) %>% #remove X by replacing it with nothing, ""
  mutate(year = as.integer(year)) #set year as integer (number)

wy_bird$year #take a look at year now
class(wy_bird$year) #check class of year to make sure it's an integer

#summarize number of bird species present (count > 0) per year
#we will use 3 tidyverse functions to do this
#filter reduces the dataset to only certain data of interest, depending on variable values
#group_by groups the data by specified variables, allowing summaries or functions to be run per group
#summarize runs specified functions across the dataset (doing so by groups with group_by),
#and returns only the summarized data
bird_spp <- wy_bird %>% #create new dataset called bird_spp to save summary
  filter(count > 0) %>% #first you want to reduce data to only species that were present in survey counts
  group_by(year) %>% #now you want to group by years, so data is summarized per year
  summarise(num_spp = n()) #n() counts the number of rows per group, in this case it will represent the number of species present

bird_spp #look at the summarized output

#join the number of bird species data with the climate data
#joining data combines to different datasets by common variables
#in this case, we want the annual climate data to be added to the bird counts, 
#and for the correct years to be matched up across the datasets
#left_join keeps all the data in the first dataset (in this case bird_spp)
#and it only keeps data from the second dataset (wy_clim) that matches years in the first
bird_clim <- left_join(bird_spp, wy_clim, by = "year") #adds precipitation and temperature by year

head(bird_clim) #take a look at new data set

# before we plot a few things, let's look at the help page for plot
?plot # here, we chose the scatter plot function from the graphics package

#plot number of species vs. annual average temperature
plot(bird_clim$annual_temp, bird_clim$num_spp, xlab = "Annual temperature",
     ylab = "No. species")

#plot number of species vs. annual precipitation
plot(bird_clim$annual_precip, bird_clim$num_spp, xlab = "Annual precipitation",
     ylab = "No. species")

#check the correlation of variables of interest (numbers of bird species, precipitation, and temperature)
bird_cor <- bird_clim %>% 
  dplyr::select(num_spp, annual_temp, annual_precip) %>% # a lot of packages have a select funciton, using dplyr:: allows us to pull the select function from dplyr
  cor() #default method is the pearson correlation

#take a look at the correlation values
bird_cor

#linear regression of number of species vs. annual temp and precip
#lm is a common function to fit linear models in R
#the first lm argument is the formula for the model, which is in the format:
#response variable ~ predictor variable + predictor variable
#you can also do interactions between predictors using the *
#the second argument in lm is the dataset with all the variables
model.1 <- lm(num_spp ~ annual_temp + annual_precip, data = bird_clim) 

summary(model.1) #print out summary of model

#use ggplot to plot data points and regression line
ggplot(bird_clim, aes(x = annual_temp, y = num_spp)) + 
  geom_point(alpha = .5) + #add points, alpha sets transparency
  stat_smooth(method = "lm", se = TRUE) #add regression line
    #with stat_smooth, we are adding a regression line using the lm method,
    #and adding the standard error around the line

## Group Activity ##############################################################
#Step 1: Read in the candy_data and candy_vote csv's

#candy_data has information about 85 different kinds of common candies
#these are the variable definitions for candy_data:
  #chocolate, fruity, carmel, peanutalmonds, nougat, crispedricewafer: 
    ##1s for candy that contains these items/flavors, and 0s if it does not
  #hard_candy and bar_candy: 1s for candy that is a hard or bar candy, 0s if not
  #sugar_percentile: the percentile of sugar content of the candy
  #price_percentile: the percentile of price of the candy

#candy_votes has the number of votes (num_votes) for people’s top candy choice.

#Step 2: Rename peanutalmonds to nuts in candy_data 
#(hint: use function rename)

#Step 3: Create a new variable with the percentage of votes per candy in candy_votes
#(hint: use function mutate)

#Step 4: Combine candy_data and candy_votes
#(hint: use a joining function)

#Step 5: Use your combined data to answer the following questions

#Question 1: What is the total number of people that voted?

#Question 2: What are the 5 most and least preferred candies?
#(hint: use the arrange function)

#Question 3: What is the percentage of votes of chocolate versus non-chocolate candies?
#(hint: use the group_by and summarize functions)

#Question 4:	Which candy_data variables have a significant effect on the number of votes? 
#(hint: use lm)

#Extra challenge- use ggplot to plot data and regression lines of significant effects
#hint: use the stat_smooth function within ggplot to create regression lines
#for variables that are binomial [1s and 0s], input the method = “glm” and set family as binomial
#for continuous variables input the method = “lm”

