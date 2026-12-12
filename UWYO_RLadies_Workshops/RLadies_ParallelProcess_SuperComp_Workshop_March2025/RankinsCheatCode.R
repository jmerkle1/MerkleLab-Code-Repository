
# Set up parallel backend to use
cl <- makeCluster((detectCores(logical = FALSE) - 1))
registerDoParallel(cl)

# Run loop and time it
vals <- foreach(i = 1:1000, .combine = c) %dopar% {
  locs_boot <- locations[sample(nrow(locations), replace = TRUE), ]
  MCP_area(locs_boot)
}


# Explicitly stop the cluster
stopCluster(cl)

# Look at the output
# We can look at the output if we want
hist(vals)
quantile(vals, probs = c(0.025, 0.975))


#-------------------------------------------------------------------------------



# Set up
cl <- makeCluster(detectCores(logical = FALSE) - 1)
clusterExport(cl = cl, varlist = "lm_df")

# Run the code
l_mods <- parLapply(cl, seq_along(lm_df), function(n){
  out <- lm(y ~ x, data = lm_df[[n]])
  return(out)
})


# Stop
stopCluster(cl)

# Look at the first model summary (they are all the same, but in a real example
# you would presumably want to see the results?)
summary(l_mods[[1]])


#-------------------------------------------------------------------------------