#-------------------------------------------------------------------------------
# Intro to Parallel Processing in R
# Seth Rankins
# 3/28/2025
#-------------------------------------------------------------------------------

# Note this is the code that I am going to work from on my computer. It may be 
# easier to copy and paste the code from the html file for many people.

# Manual example here ----------------------------------------------------------


# for loops in parallel --------------------------------------------------------
# Make data
df <- data.frame(group = rep(1:10, 100),
                 x = 1:1000,
                 y = 2 + 3*1:1000 + rep(1:10, 100) + rnorm(1000, 0, 10))

# Load package
library(lme4)

# Initialize vector to store results
vec <- NULL

# Run loop and time it
system.time(
  for(i in 1:1000) {
    bs_df <- df[sample(1000, replace = TRUE), ]
    out <- lmer(y ~ x + (1|group), data = bs_df)
    vec[i] <- ranef(out)$group[[1]][1]
  }
)

# We can look at the output if we want
hist(vec)
quantile(vec, probs = c(0.025, 0.975))

# Load the foreach package and doParallel (there are many options here; e.g., doFuture)
library(foreach)
library(doParallel)

# See how many physical cores we have
detectCores(logical = FALSE)

# Set up parallel backend to use
cl <- makeCluster((detectCores(logical = FALSE) - 1))
registerDoParallel(cl)

# Run loop and time it
system.time(
  vec2 <- foreach(i = 1:1000, .packages = "lme4", .combine = c) %dopar% {
    bs_df <- df[sample(1000, replace = TRUE), ]
    out <- lmer(y ~ x + (1|group), data = bs_df)
    ranef(out)$group[[1]][1]
  }
)

# Explicitly stop the cluster
stopCluster(cl)

# [l]apply in parallel ---------------------------------------------------------
# Make some data that takes longer to run
# Make data
df2 <- data.frame(group = rep(1:10, 5000),
                 x = 1:50000,
                 y = 2 + 3*1:50000 + rep(1:10, 5000) + rnorm(50000, 0, 10))

# Now duplicate it a bunch of times
df_list <- list(df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2,
                df = df2)

# Run a separate model on each dataframe in the list df_list and time it
system.time(
  lapply(seq_along(df_list), function(n){
    out <- lmer(y ~ scale(x) + (1|group), data = df_list[[n]])
    return(out)
  })
)

# Run the same code in parallel

# load the parallel package
library(parallel)

# Windows does not support forking. So we have some set up.
cl <- makeCluster(detectCores(logical = FALSE) - 1)
clusterExport(cl = cl, varlist = "df_list")
invisible(clusterEvalQ(cl = cl, expr = library(lme4)))

# Run the code and time it
system.time(
  mod_out <- parLapply(cl, seq_along(df_list), function(n){
    out <- lmer(y ~ scale(x) + (1|group), data = df_list[[n]])
    return(out)
  })
)

stopCluster(cl)
# showConnections()

# We could also do the same thing with load balancing.
cl <- makeCluster(detectCores(logical = FALSE) - 1)
clusterExport(cl = cl, varlist = "df_list")
invisible(clusterEvalQ(cl = cl, expr = library(lme4)))

system.time(
  mod_out <- parLapplyLB(cl, seq_along(df_list), function(n){
    out <- lmer(y ~ scale(x) + (1|group), data = df_list[[n]])
    return(out)
  })
)

stopCluster(cl)

# If you have a Mac we could use forking.
system.time(
  results <- mclapply(seq_along(df_list), function(n){
    out <- lmer(y ~ scale(x) + (1|group), data = df_list[[n]])
    return(out)
  }, mc.cores = (detectCores(logical = FALSE) - 1))
)

#-------------------------------------------------------------------------------
# Many packages and functions come pre-optimized and may have built in methods 
# for parallelization

# library(brms)
# mod <- brm(y ~ x, data = df, iter = 105000, chains = 3, cores = 3, 
#             warmup = 5000, thin = 10,
#             prior = c(set_prior("normal(0, 10^6)", class = "b", coef = "slope"),
#                       set_prior("normal(0, 10^6)", class= "Intercept")))


# Some functions are running in parallel as the default
library(data.table)
# fread("MyFolder/MyFile.csv", nThread = getDTthreads(verbose))
getDTthreads()
getDTthreads(verbose = TRUE) # Here we see this is through OpenMP

# Modelling and model selection in parallel ------------------------------------
# Make up some data to practice coding with
set.seed(123)

x1 = 1:10000
x2 = rnorm(10000, 5, 1)
x3 = rnorm(10000, 3, 2)
group = rep(1:10, 1000)
y <- x1*2.5 + x2*0.6 + x3*1.7 + x1*x2*3 + group*3 + rnorm(10000, 0, 3)


dredge_df <- data.frame(x1 = x1,
                        x2 = x2,
                        x3 = x3,
                        group = group,
                        y = y)


library(glmmTMB)
library(MuMIn)

glob_mod <- glmmTMB(y ~ x1 + x2 + x3 + x1*x2 + x1*x3 + x2*x3 + (1|group),
                    data = dredge_df)

# This is needed for dredge
options(na.action = "na.fail")

# On a single core
system.time(
  mod_AIC <- dredge(glob_mod)
)

# make dredge run on multiple cores
# Tip: MuMIn does not like it if you name the cluster "cl" 
clust <- makeCluster(detectCores(logical = FALSE) - 1)
clusterExport(cl = clust, varlist = c("glob_mod", "dredge_df"))
invisible(clusterEvalQ(cl = clust, expr = library(glmmTMB)))

system.time(
  mod_AIC <- dredge(glob_mod, cluster = clust)
)

stopCluster(clust)

# Make the models run on multiple cores
glob_mod2 <- glmmTMB(y ~ x1 + x2 + x3 + x1*x2 + x1*x3 + x2*x3 + (1|group),
                     data = dredge_df, control = glmmTMBControl(parallel = 8))

system.time(
  mod_AIC <- dredge(glob_mod2)
)

# Learn by doing ---------------------------------------------------------------

# Use the code below to create some x, y location data and a function that 
# calculates the area of a 95% minimum convex polygon of spatial locations 
# (often used as an estimate of a home range in ecology). Then calculate a 95% 
# confidence interval for the area of the "locations" dataframe using 1,000 
# bootstrap samples in parallel. MCP_area(locations) will produce one area 
# calculation. Hint: there are multiple ways to do this, but I would use a for 
# loop of some sort. Feel free to calculate a bootstrapped confidence interval 
# for any value that does not have a built in confidence interval, if there is 
# something more relevant to your own work.

set.seed(777)

locations <- data.frame(x = runif(n = 1000, min = 570000, max = 590000),
                        y = runif(n = 1000, min = 4700000, max = 4800000))
  
MCP_area <- function(data, percent = 0.95) {
  cent <- apply(data[ , c("x", "y")], 2, mean)
  data$dist2cent <- sqrt(((data$x - cent[1])^2) + ((data$y - cent[2])^2))
  data <- subset(data, data$dist2cent <= quantile(data$dist2cent, percent))
  tmp <- chull(data$x, data$y)
  shp <- data[tmp, c("x", "y")]
  if(nzchar(system.file(package = "sp")) == 0) {
    install.packages("sp")
  }
  sp::Polygon(shp, hole = FALSE)@area/10000
}




# Use the code below to get a list of data frames. Then write some code that 
# will run a separate simple linear regression model for each data set using 
# lm(y ~ x, data = your_data) using parallel processing. FYI, this is just 
# practice, so the data sets are all identical and will produce the same values. 

# Create some data
lm_df <- list(df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2,
              df = df2, df = df2, df = df2, df = df2, df = df2)








