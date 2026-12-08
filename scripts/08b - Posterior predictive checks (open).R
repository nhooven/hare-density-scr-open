# PROJECT: Open multi-session SCR
# SCRIPT: 08b - Posterior predictive checks (open)
# AUTHOR: Nate Hooven
# EMAIL: nathan.d.hooven@gmail.com
# BEGAN: 08 Dec 2026
# COMPLETED: 
# LAST MODIFIED: 08 Dec 2026
# R VERSION: 4.5.2

# ______________________________________________________________________________
# 1. Load packages ----
# ______________________________________________________________________________

library(tidyverse)
library(nimble)
library(coda)
library(tidybayes)
library(abind)

# ______________________________________________________________________________
# 2. Read in data ----
# ______________________________________________________________________________

constant.list <- readRDS("for_model/constants.rds")
data.list <- readRDS("for_model/data.rds")

# samples for PPC (phi)
samples <- readRDS("final_samples/samples_clean_2.rds")

# ______________________________________________________________________________
# 3. Clean data ----
# ______________________________________________________________________________

# prepare posterior samples - ie keep only the phi parameters
samples.1 <- lapply(samples, function (x) { x[ , 1:28] })
samples.1 <- as.mcmc.list(samples.1)

# ______________________________________________________________________________
# 4. Prepare observed m-arrays ----

# m-arrays are supposedly the "sufficient statistic for CJS models" (Rankin et al 2016)
# According to: https://rstudio-pubs-static.s3.amazonaws.com/1271142_2893eb248b63461bb62c702007e05e0b.html

# rows are initial capture years
# columns are recapture years (the last column is individuals never seen again)
# cells are counts

# we could do this overall (m.all) and site-by-site (m.site) for the PPC

# for example, cell [1, 1] would be how many individuals were caught in t1 and re-caught in t2

# ______________________________________________________________________________

# subset open CHs (i.e., z) for observed individuals
open.ch <- data.list$z[1:constant.list$n, ]

# overall m.array (aggregate sites)
m.all <- matrix(data = NA,
                nrow = 4,
                ncol = 4)

rownames(m.all) <- paste0("t", 1:4)
colnames(m.all) <- c("t2", "t3", "t4", "never recaptured")

m.all

# loop over rows (initial capture years)
for (i in 1:4) {
  
  # total recaptures
  m.all[i, "t2"] <- length(which(open.ch[ , i] == 2 & open.ch[ , i + 1] == 2))
  m.all[i, "t3"] <- length(which(open.ch[ , i] == 2 & open.ch[ , i + 2] == 2))
  m.all[i, "t4"] <- length(which(open.ch[ , i] == 2 & open.ch[ , i + 3] == 2))
  
  
  
  
  # total never seen again
  #m.all[i, 4] <- nrow(which(open.ch[ , i] == 2 & open.ch[ , (i + 1):4] != 2,
                            #arr.ind = T))
                          
  } # i
