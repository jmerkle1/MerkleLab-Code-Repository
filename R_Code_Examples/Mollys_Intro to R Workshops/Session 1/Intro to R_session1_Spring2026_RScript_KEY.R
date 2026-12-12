
# Intro to R: Session 1 KEY ####################################################
## Spring 2026
## Molly Caldwell
###############################################################################

#this is an R Script, where you can edit and save code
#anything after the '#' is a comment, which is not code, it is just for you to read and will not run

#the first step in most R Scripts is to do some housekeeping of your R environment
#this is important for making sure R is working out of the correct folders
#and that any previous work you have done in R is not interfering with current work

#first, clear the environment to remove any previous saved objects
rm(list = ls()) #rm is a function in r, and the stuff inside () are the arguments of the function
#to see what the rm function does, and what arguments to use, type ?rm into the console

#functions are tools in R that allow us to accomplish different tasks,
#without having to write out all of the code required to tell the computer how to do that task
#you can use a ? to look at the help info for a function

#next, set working directory- this is the folder you want R to work out of
getwd() #check current working directory
setwd() #change working directory 
# ~/ pulls from a relative file path, in this case my computer's main drive
#but you can also set an absolute path to a specific drive (e.g., C:/)
getwd() #check for changed directory

#install packages- once package is installed, no need to run again
#the install.packages lines are commented out, so they will not run- you can remove the # to run
#install.packages("tidyverse")
#install.packages("MASS")

#load packages, this brings in previously installed packages to your working environment
library(tidyverse) # this package has a lot of great data wrangling and visualization tools
library(MASS) # this package has some datasets that we will be using
#the console prints out some messages after loading these packages
#as long as they do not have ERROR in them, the packages loaded
#if it does have ERROR, the package did not load and you will need to troubleshoot why

# Objects and operators #######################################################
#in R, we work with several different kinds of objects, or data formats
#we can use different R operators (e.g., + to add things)
#and functions to modify and work with objects

## Object type 1: vectors ######################################################

#the most basic type is a vector, which is a 1-dimensional set of data 
#that is of the same class (e.g., all numbers)

#create vectors
v1 <- c(1, 2, 3) #this is the basic syntax of making an object in r
#the first part (v1) is the name of the object, which should be something informative to you
#the middle part (<-) is the assignment arrow, which tells r 
#that the name is attached to anything after the arrow
#the last part (c(1, 2, 3)) is what we want the object to contain
#the c() function allows us to combine values inside the () into a vector in r

v2 <- c(4, 5, 6) #create another vector called v2
v2 # look at v2 output in console 

#add and subtract vectors
v3 <- v1 + v2
v3 #view output

v4 <- v1 - v2
v4

#multiply and divide vectors
v5 <- v1*v2
v5

v6 <- v1/v2
v6

#equivalent?
v2 == v4

#not equivalent?
v1 != v2

#greater/less than?
v1 > v2
v1 <= v2

#maximum and minimum
max(v1) # this is a function, with the arguments nested in the ()
min(v1)

#select part of vector
v2[3] #select 3rd item of v2
v1[c(1:2)] #select 1st and second item of v1


## Group Activity 1 ###########################################################
#With your neighbor, fill in the blanks (replacing the ###) with the correct code below
#reminder, if you do not recognize a function, you can type ? with the function name (e.g., ?max) 
#in the console, and hit enter to see help page

#Step 1: create a vector called seq1 that is a sequence of numbers from 5 to 50 by 2s
seq1 <- seq(from = 5, to = 50, by = 2)

#Step 2: calculate sum of seq1
sum(seq1)

#Step 3: create a vector called rep1 that is the number 2 repeated 100 times
rep1 <- rep(2, times = 100)

#Step 4: determine whether the sum of seq1 is greater than the sum of rep1
sum(seq1) > sum(rep1)

## End Group Activity 1 ########################################################

## Classes of objects ##########################################################
#there are more classes (i.e., types) of objects than just numbers,
#there are characters (e.g., words), factors (categorical variables),
#logical (True or False), NA (missing values), and NULL (value never existed)

#first, let's make a vector with the character class
v5 <- c("a", "b", "c") #create vector of characters
class(v5) #check class of v5
class(v1) #check class of v1, the vector we made previously

#change class of objects
v5 <- as.factor(v5) #change v5 to a factor (categorical variable)
class(v5) #check new class of v5

## Object type 2: matrices #####################################################
#now, we are going to work with a second type of data object, matrices
#a matrix is similar to a vector where it is all the same class of data (e.g., all numbers)
#BUT, it has multiple dimensions (e.g., rows and columns)

#create matrix
m1 <- matrix(1:9, nrow = 3, ncol = 3) #create matrix with numbers 1-9, 3 rows and 3 columns
m1 #look at m1 in console

#create matrix from vectors
m2 <- rbind(v1, v2) #combine v1 and v2 into a matrix as rows
m2 #look at m2
m3 <- cbind(v1, v2) #combine v1 and v2 into a matrix as columns
m3 #look at m3

#check dimensions and structure
length(v1)
dim(m2)
nrow(m2)
ncol(m2)
str(m2)

## Object type 3: dataframes ###################################################
#the next, and often most useful type of object to work with data, is a dataframe
#a dataframe is similar to a matrix, where it has 2 dimensions (rows and columns)
#BUT you can have multiple kinds of data in each column (e.g., characters and numbers)

#create dataframe
df1 <- data.frame(var1 = v1, var2 = v2) #data frame of v1 and v2, named var1 and var2
str(df1) #check structure
head(df1) #print first lines of data

#select different parts of the dataframe
df1$var1 #select var1
df1$var1[1] #select first argument of var1
df1[1, 2] #select first row, second column of data frame
df1[1, ] #select first row

#check class of object and variables
class(df1) #class of entire dataframe
class(df1$var2) #class of var2 in dataframe

## Object type 4: lists ########################################################
#a final type of object you can work with in R is lists
#lists allow you to combine any type of other object (vectors, matrices, dataframes)
#into one object that you can work with in R

#create list
ls1 <- list(df1, m1, v1) 
ls1 #look at list
ls1[[3]] #select 3rd item of list
ls1[[1]][1,2] #select 1st row and 2nd column of dataframe in list

## Group Activity 2 ############################################################
#With your neighbor, fill in the blanks (replacing the ###) with the correct code below
#reminder, if you do not recognize a function, you can type ? with the function name (e.g., ?max) in the console, and hit enter to see help page

#You and your neighbor started a friendly fishing competition. You want to keep track of the fish you each catch to keep things fair
#Step 1: create a vector called days of the days of week you both fished (Wednesday, Thursday, Friday, Saturday)
days <- c("Wednesday", "Thursday", "Friday", "Saturday")
        
#Step 2: create a vector of the fish you caught, called my_fish.
  #You caught 2 fish the first two days and 3 the rest of the days.
my_fish <- c(2, 2, 3, 3)
                
#Step 3: create a vector of the fish your neighbor caught, called neigh_fish.
  #They caught 0 fish the first day, 1 fish the next day, and 4 the rest of the days.
neigh_fish <- c(0, 1, 4, 4)
                
#Step 4: make a data frame called fish_df, combining the days, my_fish, and neigh_fish vectors.
  #name each column the same as the vector names.
fish_df <- data.frame(days, my_fish, neigh_fish)
  
#Step 5: change the class of days to a factor in the dataframe
fish_df$days <- as.factor(fish_df$days)

#Step 7: determine if you caught more fish than your neighbor
  sum(fish_df$my_fish) > sum(fish_df$neigh_fish)

#Step 8: determine if you caught more average fish than your neighbor
  mean(fish_df$my_fish) > mean(fish_df$neigh_fish)

## End Group Activity 2 ########################################################

# Working with dataframes using tidyverse ######################################
#often, when working with your own data you will want to load it into R as a dataframe
#then, you may have to clean it up and look at some plots and statistics (e.g., averages)
#to get an idea of what your data looks like

#we are going to do this using data on starwars characters
#and use functions from the tidyverse package to help clean it up

#load in starwars data from dplyr package
data("starwars")
class(starwars) #check class
starwars <- as.data.frame(starwars) #set as data frame
class(starwars) #recheck class

#check structure
str(starwars)
head(starwars) #look at first rows in console
View(starwars) #view in separate window

#select variables of interest
starwars <- starwars %>% #this is called a pipe, used in tidyverse to move dataset through functions
  dplyr::select(name, height, mass, species) #use select function from dplyr package
#the dplyr::function tells R that we are pulling a function from the dplyr package
#sometimes, packages may have the same names for functions
#so it can be important to specify the package

#check and set class of variables
str(starwars) #check structure of dataset
starwars$species <- as.factor(starwars$species) #set species as factor
str(starwars) #re-check structure

#remove NA (missing) values
table(is.na(starwars)) #check for NAs in entire dataset
colSums(is.na(starwars)) #check for NAs across columns

starwars <- starwars %>%
  drop_na(height, mass) #to remove NAs from only some variables, input variable names into drop_na

table(is.na(starwars$height)) #check NAs again for height
table(is.na(starwars$mass)) #check NAs again for mass

#set height from cm to feet and mass from kg to lbs
#to do this, I looked up the conversion factor for cm to feet and kg to lbs online
#then I multiplied each variable by the conversion factor
starwars <- starwars %>% 
  mutate(height_ft = height*(1/30.48)) %>% #mutate creates a new variable for the converted data
  mutate(mass_lbs = mass*2.205)

#remove original height and mass columns
starwars <- starwars %>%
  dplyr::select(-c(height, mass)) #the -c(variable names) means to remove them

head(starwars) #check first rows of dataset

#histogram of height and mass
hist(starwars$height_ft)
hist(starwars$mass_lbs)

#base R scatterplot of height vs mass
plot(x = starwars$height_ft, y = starwars$mass_lbs)

#calculate mean and standard deviation of heights and assign name
avg_height <- mean(starwars$height_ft) #mean height
avg_height #print mean in console
sd_height <- sd(starwars$height_ft) #standard deviation of height
sd_height #print standard deviation in console

#determine which starwars characters are above average height
starwars_tall <- starwars %>% #I'm assigning to a new dataset name, so it won't replace original dataset
  filter(height_ft > avg_height) #filter height to only observations that are above the average

starwars_tall$name #look at the names within this new dataset, to determine who is above average height

# Final group activity #########################################################

#prep data
data("mammals") #load mammal data (from MASS package)
head(mammals) #look at dataset, not that species is not a variable, but a rowname

mammals <- mammals %>%
  rownames_to_column() %>% #change species rowname to a column
  rename(species = rowname) #rename rowname column

head(mammals) #look at modified dataset

#1. convert body weight (kg) and brain weight (g) to ounces
mammals <- mammals %>% 
  mutate(body_oz = body * 35.274,
         brain_oz = brain * 0.03527)

#2. create a new variable in the data that contains the brain/body ratio of each species. 
mammals <- mammals %>% 
  mutate(ratio = brain_oz/body_oz)

#3. Determine which species have larger than average brains.
avg_brain <- mean(mammals$brain_oz)

mammals %>% 
  filter(brain_oz > avg_brain) %>% 
  dplyr::select(species) 

#4. Which species has the lowest brain/body ratio and which has the highest?
# filtering by min/max ration is also a common way to find this
# lowest
mammals %>% 
  arrange(ratio) %>% 
  head(1)

# highest
mammals %>% 
  arrange(desc(ratio)) %>% 
  head(1)

#5. Plot the relationship between body size and brain size.
plot(mammals$body_oz, mammals$brain_oz)

#6. Replot the relationship with only body sizes less than 1,000 lbs (16,000 oz).
sm_mamm <- mammals %>% 
  filter(body_oz < 16000)

plot(sm_mamm$body_oz, sm_mamm$brain_oz)

#7. Which species is the outlier in the plot from #6?
sm_mamm %>% 
  filter(brain_oz > 30) %>% 
  dplyr::select(species)
