# PROJECT: Open multi-session SCR
# SCRIPT: 08b - Posterior predictive checks (open)
# AUTHOR: Nate Hooven
# EMAIL: nathan.d.hooven@gmail.com
# BEGAN: 08 Dec 2026
# COMPLETED: 11 Dec 2026
# LAST MODIFIED: 11 Dec 2026
# R VERSION: 4.5.2

# ______________________________________________________________________________
# 1. Load packages ----
# ______________________________________________________________________________

library(tidyverse)   # multifunctional
library(nimble)      # nimbleFunctions
library(coda)        # deal with posterior samples
library(tidybayes)   # deal with posterior samples

# ______________________________________________________________________________
# 2. Read in data ----
# ______________________________________________________________________________

constant.list <- readRDS("for_model/constants.rds")
data.list <- readRDS("for_model/data.rds")

# samples for PPC (phi)
samples <- readRDS("final_samples/samples_clean_2.rds")

# sex
samples.sex <- readRDS("final_samples/samples_clean_1.rds")

# ______________________________________________________________________________
# 3. Clean data ----
# ______________________________________________________________________________

# prepare posterior samples - i.e., keep only the phi parameters
samples.1 <- lapply(samples, function (x) { x[ , 1:28] })
samples.2 <- as.mcmc.list(samples.1) |>
  
  # bind
  do.call(rbind, args = _) |>
  
  # data frame |> tibble
  as.data.frame() |> tibble()

# sensible colnames
colnames(samples.2) <- c("phi_b0", "phi_sd", "phi_u_sd", 
                         paste0("phi_c", 1:4),
                         paste0("phi_u_z", 1:12),
                         paste0("phi_b", 1:9))

# keep only sex (possibly latent) for observed individuals
samples.sex.1 <- lapply(samples.sex, function (x) { x[ , 49:(48 + constant.list$n)] })
samples.sex.2 <- as.mcmc.list(samples.sex.1) |>
  
  # bind
  do.call(rbind, args = _) |>
  
  # data frame |> tibble
  as.data.frame() |> tibble()

# remove large files
rm(samples)
rm(samples.sex)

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
# 4a. Functions ----
# ______________________________________________________________________________

# function - make_m_array
# accept a (real or simulated) CH and create an m-array from it
make_m_array <- function (.ch) {
  
  m.array <- matrix(0, nrow = 4, ncol = 4)
  rownames(m.array) <- paste0("t", 1:4)
  colnames(m.array) <- c("t2", "t3", "t4", "never recaptured")
  
  for (i in 1:nrow(.ch)) {
    
    cap.years <- which(.ch[i, 1:4] == 2)
    
    if (length(cap.years) == 0) next          # never captured (e.g., row 738)
    
    first.cap <- cap.years[1]
    
    if (length(cap.years) > 1) {
      # first re-detection only
      m.array[first.cap, cap.years[2] - 1] <- m.array[first.cap, cap.years[2] - 1] + 1
    } else {
      m.array[first.cap, 4] <- m.array[first.cap, 4] + 1
    }
  }
  
  m.array
}

# ______________________________________________________________________________
# 4b. Create m-arrays ----
# ______________________________________________________________________________

# full aggregated
open.ch <- data.list$z[1:842, ]

# importantly we manually imputed some state 2s
# we need to find which ones, and flip them to NAs

# build a 0/1 detection history from the ground up
binary.det <- matrix(data = NA,
                     nrow = nrow(data.list$ch),
                     ncol = 4)

for (i in 1:nrow(data.list$ch)) {
  
  for (j in 1:4) {
    
    # closed ch
    closed.ch <- data.list$ch[i, , j]
    closed.ch <- closed.ch[is.na(closed.ch) == F]  # remove NAs
    
    # are any NOT 37?
    if (any(closed.ch != 37)) {
      
      binary.det[i, j] <- 1
      
    } else {
      
      binary.det[i, j] <- 0
      
    }
    
  }
  
}

sum(open.ch[is.na(open.ch) == F] == 2) - sum(binary.det) # difference of 15 individuals

# clone open ch to work off of
open.ch.true <- open.ch

# change NAs to 0, we'll change back
open.ch.true[is.na(open.ch.true) == T] <- 0

for (i in 1:nrow(data.list$ch)) {
  
  for (j in 1:4) {
    
    # only change if necessary
    if (open.ch.true[i, j] == 2 & binary.det[i, j] == 0) {
      
      open.ch.true[i, j] <- 0
      
    }
    
  }
  
}

# change back
open.ch.true[open.ch.true == 0] <- NA

# FYI - row 738 is all NAs

full.m.array <- make_m_array(open.ch)
full.m.array.true <- make_m_array(open.ch.true)

# site-by-site - REMOVED FOR NOW
# add site ID
#open.ch.bysite <- cbind(open.ch, constant.list$site[1:constant.list$n]) |> as.data.frame()

#open.ch.bysite.list <- split(open.ch.bysite, f = factor(open.ch.bysite$V5, levels = 1:12))

#site.m.arrays <- lapply(open.ch.bysite.list, make_m_array)

# ______________________________________________________________________________
# 5. Functions for posterior predictive check ----

# we want to compare discrepancies for each MCMC iteration
# we have the observed m.arrays, and we can make them easily for simulated datasets
# we need to also calculate the expected frequencies, conditioning on first capture

# we can grab these from the posterior probabilities of each possible capture history

# thankfully, persistence is the only parameter we have to focus on

# ______________________________________________________________________________
# 5a. Function - Initialize unique conditions ----

# these must condition on each possible CH AND each sex, cluster, site, and landscape
# we only need ones that we actually observed

# we'll pull the data.list and constant.list from the global env

# start by taking the values that are constant throughout the whole CH
# then pull in the dynamic ones (what a headache it will be)

# ______________________________________________________________________________

init_conditions <- function (.ch) {
  
  # loop through ch, extracting values
  all.conditions <- tibble()
  
  for (i in 1:nrow(.ch)) {
    
    # subset
    ch.i <- .ch[i, ]
    
    # which years did we capture?
    cap.years <- which(ch.i == 2)
    
    # first year of capture
    first.cap <- cap.years[1]
    
    if (is.na(first.cap) == T) { first.cap <- 2 } # so we don't have to completely remove 738
    
    focal.conditions <- tibble(
      
      t = 1:4,
      
      cluster = rep(constant.list$cluster[i], 4),
      site = rep(constant.list$site[i], 4),
      sex = rep(data.list$sex[i], 4),                 # THIS depends on the model - fuck
      ret = rep(constant.list$op.ret[i], 4),
      pil = rep(constant.list$op.pil[i], 4),
      dm = rep(constant.list$op.dm[i], 4),
      o = rep(constant.list$op.o[i], 4),
      
      post1 = c(0, 0, 1, 0),
      post2 = c(0, 0, 0, 1)
      
    ) |>
      
      # condition on first capture
      slice(first.cap:4)
    
    # bind in
    all.conditions <- rbind(all.conditions, focal.conditions)
    
  } # i
  
  # drop duplicates and remove NA sex from all.conditons (we'll deal with these by individual later)
  all.conditions <- all.conditions |> 
    
    distinct() |>
    
    drop_na(sex)
  
  return(all.conditions)
  
} # f()

# use - importantly, this makes no sense on individual sites
# but we can easily filter later
all.init.conditions <- init_conditions(open.ch)

# ______________________________________________________________________________
# 5b. Function - Calculate expected probabilities by condition ---- 
# ______________________________________________________________________________

calc_prob <- function(.draw,             # posterior draw
                      .conditions) {
  
  # split parameters for ease (is it really easy if it's an extra step?)
  params.1 <- as.numeric(.draw[ , 1:3])   # mean and SDs
  params.2 <- as.numeric(.draw[ , 4:7])   # cluster means
  params.3 <- as.numeric(.draw[ , 8:19])  # site zs
  params.4 <- as.numeric(.draw[ , 20:28]) # betas
  
  cond.with.phi <- .conditions |>
    
    mutate(
  
        phi = nimble::ilogit(
              
              # nested intercept
              params.2[cluster] + params.1[2] * params.3[site] +
                
                params.4[1] * sex +
                params.4[2] * post1 +
                params.4[3] * post2 +
                params.4[4] * ret * post1 +
                params.4[5] * ret * post2 +
                params.4[6] * pil * post1 +
                params.4[7] * pil * post2 +
                params.4[8] * dm +
                params.4[9] * o
              
            )
            
          )
  
  return(cond.with.phi)
  
} # f()

# ______________________________________________________________________________
# 5c. Calculate p ---- 

# so for each individual in each year, we need a total detection probability
# we can borrow from the SCR PPC

# ______________________________________________________________________________

# samples for PPC
samples.scr <- readRDS("final_samples/samples_clean_4.rds")

# create tibble
samples.scr.1 <- samples.scr |>
  
  # bind
  do.call(rbind, args = _) |>
  
  # data frame |> tibble
  as.data.frame() |> tibble()

# remove huge list
rm(samples.scr)

# prepare for tidying - remove spaces from colnames
colnames(samples.scr.1) <- gsub(" ", "", colnames(samples.scr.1))

# tidy
# s
samples.s <- samples.scr.1 |>
  
  posterior::as_draws_df() |>
  
  spread_draws(s[i, j, k]) |>
  
  # drop sampling indices
  dplyr::select(-c(.chain, .iteration)) |>
  
  # rename
  # i is the individual, j is the coordinate, k is the year
  rename(
    
    indiv = i,
    coord = j,
    year = k
    
  )

# detection
samples.detec <- samples.scr.1 |>
  
  dplyr::select(
    
    lam0_b0, `lam0_b[1]`, `lam0_b[2]`, `lam0_b[3]`,
    alpha2_b0, `alpha2_b[1]`, `alpha2_b[2]`, `alpha2_b[3]`,
    alpha1_b0, `alpha1_b[1]`, `alpha1_b[2]`, `alpha1_b[3]`
    
  ) |>
  
  # rename
  rename(
    
    lam0_b1 = `lam0_b[1]`, 
    lam0_b2 = `lam0_b[2]`, 
    lam0_b3 = `lam0_b[3]`,
    alpha2_b1 = `alpha2_b[1]`, 
    alpha2_b2 = `alpha2_b[2]`, 
    alpha2_b3 = `alpha2_b[3]`,
    alpha1_b1 = `alpha1_b[1]`, 
    alpha1_b2 = `alpha1_b[2]`, 
    alpha1_b3 = `alpha1_b[3]`
    
  ) |>
  
  posterior::as_draws_df() |>
  
  # drop sampling indices (keep draw)
  dplyr::select(-c(.chain, .iteration))

# detection
samples.scr.sex <- samples.scr.1 |>
  
  posterior::as_draws_df() |>
  
  spread_draws(sex[i]) |>
  
  # drop sampling indices (keep draw)
  dplyr::select(-c(.chain, .iteration)) %>%
  
  # rename
  rename(indiv = i)

# remove samples.scr.1 now that it's split
rm(samples.scr.1)

gc()

# cat_p function
source("functions/cat_p.R")

# create table of individuals and possible years
ind.yr.tbl <- tibble()

for (i in 1:nrow(open.ch)) {
  
  # subset
  ch.i <- open.ch[i, ]
  
  # which years did we capture?
  cap.years <- which(ch.i == 2)
  
  # first year of capture
  first.cap <- cap.years[1]
  
  if (is.na(first.cap) == T) { first.cap <- 2 } # so we don't have to completely remove 738
  
  focal.tbl <- tibble(
    
    ID = i,
    t = 1:4
    
  ) |>
    
    # condition on first capture
    slice(first.cap:4)
  
  # bind in
  ind.yr.tbl <- rbind(ind.yr.tbl, focal.tbl)
  
} # i

# function - loop over individuals and years to calculate total p
calc_total_p <- function (.iter.i,
                          .ind.yr) {
  
  # subset by iteration
  draw.s <- samples.s |> filter(.draw == .iter.i) |> ungroup()
  draw.detec <- samples.detec |> filter(.draw == .iter.i) |> ungroup()
  draw.scr.sex <- samples.scr.sex |> filter(.draw == .iter.i) |> ungroup()
  
  # internal function - format_and_calc_cat_p
  # to apply over individuals
  format_and_calc_cat_p <- function (.x) {
    
    # individual
    ID <- .x$ID[1]
    
    # extract required covariate values
    x.site <- constant.list$site[ID]
    
    # extract parameter estimates
    # activity center
    ind.s <- draw.s |> filter(indiv == ID) |> dplyr::select(-c(indiv, .draw))
    
    # loop over years
    # initialize total.p
    .x <- .x |> mutate(total.p = NA)
    
    for (t in min(.x$t):4) {
      
      # secondary occasions K
      K <- unname(constant.list$K[x.site, t])
      
      # only proceed if K is real
      if (is.na(K) == F) {
        
        # initialize p
        p <- matrix(NA, nrow = K, ncol = 37)
        
        # loop over occasions
        for (k in 1:K) {
          
          # calculate probabilities
          p[k, 1:37] <- cat_p(
            
            # baseline hazard of detection
            lam0_b0 = draw.detec$lam0_b0,
            lam0_b = unlist(draw.detec[c("lam0_b1", "lam0_b2", "lam0_b3")]),
            
            # previous capture effect
            alpha2_b0 = draw.detec$alpha2_b0,
            alpha2_b = unlist(draw.detec[c("alpha2_b1", "alpha2_b2", "alpha2_b3")]),
            
            # spatial scale of movement
            alpha1_b0 = draw.detec$alpha1_b0,
            alpha1_b = unlist(draw.detec[c("alpha1_b1", "alpha1_b2", "alpha1_b3")]),
            
            # constants
            sex = as.integer(draw.sex[ID]),   # 0 == F 
            ret = constant.list$det.ret[ID, t],
            pil = constant.list$det.pil[ID, t],
            z = 1,  # must be 1, not 2!
            prev.cap = 0, # we'll just assume no previous capture here - only would work in simulation
            trap.deaths = constant.list$trap.deaths[ID, k, t],  
            trap.op = constant.list$trap.op[ , k, t, x.site],
            J = 36,
            trap.coords = constant.list$trap.coords[ , 1:2, x.site],
            
            # activity center coords
            s = c(ind.s$s[ind.s$year == t & ind.s$coord == 1],
                  ind.s$s[ind.s$year == t & ind.s$coord == 2])
            
          )
          
        } # K 
      
      # probability of being observed at all
      .x$total.p[.x$t == t] <- 1 - prod(p[ , 37])
        
      } # if
      
    } # t
    
    return(.x)
    
  } # f()
  
  # split by individual
  ind.yr.list <- split(.ind.yr, .ind.yr$ID)
  
  # apply over individuals
  all.total.p <- do.call(rbind, lapply(ind.yr.list, format_and_calc_cat_p))
  
  return(all.total.p)
  
}

# ______________________________________________________________________________
# 5d. Function - Calculate expected CH frequencies ----

# this one is conceptually tricky - 
# I need to use the conditional phi estimates from the previous function
# to calculate the expected frequencies of each unique CH
# conditioning on first capture

# it will wrap around a function that calculates the expected CH by individual
# then summarize the frequencies

# ALSO - I need to include a draw for latent sex, ugh

# ______________________________________________________________________________

calc_e_ch_freq <- function (.probs,
                            .ch,
                            .draw,
                            .total.probs) {
  
  # loop through ch, extracting values
  # for this one, include an individual ID
  # DON'T keep only unique values
  all.tbl <- tibble()
  
  for (i in 1:nrow(.ch)) {
    
    # only proceed if the row isn't 738
    if (i != 738) {
    
    # subset
    ch.i <- .ch[i, ]
    
    # which years did we capture?
    cap.years <- which(ch.i == 2)
    
    # first year of capture
    first.cap <- cap.years[1]
    
    if (is.na(first.cap) == T) { first.cap <- 2 } # so we don't have to completely remove 738
    
    focal.tbl <- tibble(
      
      ID = i,
      
      t = 1:4,
      
      cluster = rep(constant.list$cluster[i], 4),
      site = rep(constant.list$site[i], 4),
      sex = as.integer(rep(.draw[ , i], 4)),          # must take from .draw
      ret = rep(constant.list$op.ret[i], 4),
      pil = rep(constant.list$op.pil[i], 4),
      dm = rep(constant.list$op.dm[i], 4),
      o = rep(constant.list$op.o[i], 4),
      
      post1 = c(0, 0, 1, 0),
      post2 = c(0, 0, 0, 1)
      
    ) |>
      
      # condition on first capture
      slice(first.cap:4)
    
    # bind in
    all.tbl <- rbind(all.tbl, focal.tbl)
    
    }
  
  } # i
  
  # join in predicted probabilities (keep only those in probs)
  suppressMessages(all.tbl.prob <- all.tbl |> right_join(.probs))
  
  # join in total probs
  suppressMessages(all.tbl.prob <- all.tbl.prob |> left_join(.total.probs))
  
  # split by individuals first caught in each year
  first.year.tbl <- all.tbl.prob |> group_by(ID) |> slice(1) |> dplyr::select(ID, t)
  
  year1.IDs <- first.year.tbl$ID[first.year.tbl$t == 1]
  year2.IDs <- first.year.tbl$ID[first.year.tbl$t == 2]
  year3.IDs <- first.year.tbl$ID[first.year.tbl$t == 3]
  year4.IDs <- first.year.tbl$ID[first.year.tbl$t == 4]
  
  year1.tbl.prob <- all.tbl.prob |> filter(ID %in% year1.IDs)
  year2.tbl.prob <- all.tbl.prob |> filter(ID %in% year2.IDs)
  year3.tbl.prob <- all.tbl.prob |> filter(ID %in% year3.IDs)
  year4.tbl.prob <- all.tbl.prob |> filter(ID %in% year4.IDs)
  
  # define possible CHs
  year1.chs <- list(c(2, 2, 2, 2), c(2, 2, 2, 3), c(2, 2, 3, 3), c(2, 3, 3, 3))
  year2.chs <- list(c(NA, 2, 2, 2), c(NA, 2, 2, 3), c(NA, 2, 3, 3))
  year3.chs <- list(c(NA, NA, 2, 2), c(NA, NA, 2, 3))
  year4.chs <- list(c(NA, NA, NA, 2))
  
  # internal function - calculate the probability of observing each possible CH per individual
  calc_ch_prob <- function (.x,
                            .chs) {
    
    # loop through CHs
    prob.chs <- data.frame()
    
    for (i in 1:length(.chs)) {
      
      .ch <- .chs[[i]]
      
      # add states to .x
      x.i <- .x |> mutate(z = .ch[is.na(.ch) == F])
      
      # set up predicted transitions tau
      pred.tau <- vector(length = nrow(x.i) - 1)
      
      # start with the first tau - the first t is given
      for (j in 2:nrow(x.i)) {
        
        phi.j <- x.i$phi[j - 1]
        
        pred.tau[j - 1] <- if (x.i$z[j - 1] == 3) {
          
          1                         # 3-3
          
        } else if (x.i$z[j] == 2) {
          
          phi.j                     # 2-2
          
        } else {
          
          1 - phi.j                 # 2-3
          
        }
      }
      
      # P(CH|pred.tau)
      prob.ch <- prod(pred.tau)
        
      # implement detection
      z.post <- x.i$z[-1]                    # states after release
      p.post <- x.i$total.p[-1]              # detection prob after release
      n.post <- length(z.post)
        
      # every possible detection pattern after release (0 = not seen, 1 = seen)
      det.patterns <- as.matrix(expand.grid(rep(list(0:1), n.post)))
        
      prob.chs.i <- tibble()
      
      for (r in 1:nrow(det.patterns)) {
        
        d <- det.patterns[r, ]
        
        # alive: p if seen, 1 - p if not; dead: only "not seen" is possible
        p.det <- ifelse(z.post == 2,
                        ifelse(d == 1, p.post, 1 - p.post),
                        ifelse(d == 0, 1, 0))
        
        prob.chs.i <- rbind(prob.chs.i,
                            data.frame(t1 = .ch[1], t2 = .ch[2], t3 = .ch[3], t4 = .ch[4],
                                       pattern = paste(d, collapse = ""),
                                       p = prob.ch * prod(p.det)))
        
      } # r
      
      # bind in
      prob.chs <- rbind(prob.chs, prob.chs.i)
      
    } # i
    
    # add first year and collapse by observed pattern
    
    prob.chs <- prob.chs |>
      
      group_by(pattern) |>
      
      summarise(p = sum(p), .groups = "drop") |>
      
      mutate(first.year = min(.x$t))
    
    return(prob.chs)
    
  } # f()
  
  # split each first year capture individuals into lists
  year1.list <- split(year1.tbl.prob, year1.tbl.prob$ID)
  year2.list <- split(year2.tbl.prob, year2.tbl.prob$ID)
  year3.list <- split(year3.tbl.prob, year3.tbl.prob$ID)
  year4.list <- split(year4.tbl.prob, year4.tbl.prob$ID)
  
  # apply function
  
  all.ch.probs <- rbind(
      
    do.call(rbind, lapply(year1.list, calc_ch_prob, .chs = year1.chs)),
    do.call(rbind, lapply(year2.list, calc_ch_prob, .chs = year2.chs)),
    do.call(rbind, lapply(year3.list, calc_ch_prob, .chs = year3.chs))
      
    )
  
  # sum to frequencies
  suppressMessages(
    
  all.ch.freqs <- all.ch.probs |>
    
    group_by(pattern, first.year) |>
    
    summarize(freq = sum(p)) |>
    
    ungroup()
  
  )
  
  return(all.ch.freqs)
  
} # f()

# ______________________________________________________________________________
# 5e. Function - Simulate capture histories ---- 
# ______________________________________________________________________________

sim_ch <- function (.probs,
                    .ch,
                    .draw,
                    .total.probs) {
  
  # this begins as the previous function
  # loop through ch, extracting values
  # for this one, include an individual ID
  # DON'T keep only unique values
  all.tbl <- tibble()
  
  for (i in 1:nrow(.ch)) {
    
    # only proceed if the row isn't 738
    if (i != 738) {
    
    # subset
    ch.i <- .ch[i, ]
    
    # which years did we capture?
    cap.years <- which(ch.i == 2)
    
    # first year of capture
    first.cap <- cap.years[1]
    
    if (is.na(first.cap) == T) { first.cap <- 2 } # so we don't have to completely remove 738
    
    focal.tbl <- tibble(
      
      ID = i,
      
      t = 1:4,
      
      cluster = rep(constant.list$cluster[i], 4),
      site = rep(constant.list$site[i], 4),
      sex = as.integer(rep(.draw[ , i], 4)),          # must take from .draw
      ret = rep(constant.list$op.ret[i], 4),
      pil = rep(constant.list$op.pil[i], 4),
      dm = rep(constant.list$op.dm[i], 4),
      o = rep(constant.list$op.o[i], 4),
      
      post1 = c(0, 0, 1, 0),
      post2 = c(0, 0, 0, 1)
      
    ) |>
      
      # condition on first capture
      slice(first.cap:4)
    
    # bind in
    all.tbl <- rbind(all.tbl, focal.tbl)
    
    }
    
  } # i
  
  # join in predicted probabilities
  suppressMessages(all.tbl.prob <- all.tbl |> right_join(.probs))
  
  # join in total probs
  suppressMessages(all.tbl.prob <- all.tbl.prob |> left_join(.total.probs))
  
  # split by individual
  all.list <- split(all.tbl.prob, all.tbl.prob$ID)
  
  # internal function - Markovian simulation
  markov_sim <- function (.x) {
    
    # only proceed if necessary (i.e., those capped during t4 don't need this)
    if (nrow(.x) == 1) {
      
      realized.pattern.df <- data.frame(pattern = NA,
                                        first.year = min(.x$t))
      
      return(realized.pattern.df)
      
    }
      
    # initialize z
    z <- vector(length = nrow(.x))
    
    z[1] <- 2  # must be present during the first time
    
    for (i in 2:length(z)) {
      
      z[i] <- if (z[i - 1] == 3) 3 else if (rbinom(1, 1, .x$phi[i - 1]) == 1) 2 else 3
      
    } # i
    
    # now - apply the total detection probability
    # we need to calculate the probability of each detection pattern
    # then draw one based on that probability!
    z.post <- z[-1]                    # states after release
    p.post <- .x$total.p[-1]          # detection prob after release
    n.post <- length(z.post)
    
    # every possible detection pattern after release (0 = not seen, 1 = seen)
    det.patterns <- as.matrix(expand.grid(rep(list(0:1), n.post)))
    
    prob.chs.i <- tibble()

    for (r in 1:nrow(det.patterns)) {
      
      d <- det.patterns[r, ]
      
      # alive: p if seen, 1 - p if not; dead: only "not seen" is possible
      p.det <- ifelse(z.post == 2,
                      ifelse(d == 1, p.post, 1 - p.post),
                      ifelse(d == 0, 1, 0))
      
      prob.chs.i <- rbind(prob.chs.i,
                          data.frame(pattern = paste(d, collapse = ""),
                                     p = prod(p.det)))
      
    } # r
    
    # MUST drop zeroes in p
    prob.chs.i <- prob.chs.i |> filter(p >0)
    
    # draw a pattern (only needed if >1 pattern is possible)
    if (sum(prob.chs.i$p > 0) > 1) {
      
      realized.pattern <- prob.chs.i$pattern[sample(1:nrow(prob.chs.i),
                                                    size = 1,
                                                    prob = prob.chs.i$p)]
      
    } else {
      
      realized.pattern <- prob.chs.i$pattern[prob.chs.i$p == 1]
      
    }
    
    realized.pattern.df <- data.frame(pattern = realized.pattern,
                                      first.year = min(.x$t))
    
    return(realized.pattern.df)
    
  } # f()
  
  # apply
  all.sim <- do.call(rbind, lapply(all.list, markov_sim))
  
  # frequencies
  all.sim.freq <- all.sim |>
    
    group_by(pattern) |>
    
    summarize(freq = n())
  
  return(all.sim.freq)
  
} #f()
  
# ______________________________________________________________________________
# 5f. Function - Convert frequency tables to m-arrays ---- 
# ______________________________________________________________________________

freq_to_marray <- function (.freqs) {
  
  m.array <- .freqs |>
    
    # drop NAs
    drop_na() |>
    
    mutate(
      
      k = regexpr("1", pattern),                       # -1 if no 1
      next.seen = ifelse(k == -1, NA_integer_, first.year + k)
      
    ) |>
    
    group_by(first.year, next.seen) |>
    
    summarise(n = sum(freq), .groups = "drop") |>
    
    # pivot
    mutate(col = ifelse(is.na(next.seen), 
                        "never", 
                        as.character(next.seen))) |>
    
    complete(first.year = 1:(4 - 1),
             col = c(as.character(2:4), "never"),
             fill = list(n = 0)) |>
    
    select(first.year, col, n) |>
    
    tidyr::pivot_wider(names_from = col, 
                       values_from = n, 
                       values_fill = 0) |>
    
    # drop first.year
    dplyr::select(-first.year)
  
  # convert to matrix
  m.array.mat <- as.matrix(m.array)
  
  return(m.array.mat)
  
} # f()

# ______________________________________________________________________________
# 5g. Function - Calculate discrepancies ---- 

# the discrepancy measure here will be the Freeman-Tukey statistic:
# (sqrt(freq.sim/obs) - sqrt(E))^2

# ______________________________________________________________________________

calc_discrep <- function (.ch.obs,
                          .sim.freq,
                          .e.freq) {
  
  # convert frequencies to an m-array
  array.sim <- freq_to_marray(.sim.freq)
  array.e <- freq_to_marray(.e.freq)
  
  # make m-arrays from observed CHs
  array.obs <- make_m_array(.ch.obs)
    
  # drop the bottom row - it's always the same
  array.obs <- array.obs[1:3, ]
  
  # compute FT discrepancies
  # internal function - calculate FT statistic
  calc_ft <- function (.data, .e) {
    
    sum((sqrt(.data) - sqrt(.e))^2)
    
  }
  
  # use over dimensions
  discrep.df <- data.frame(
    
    d.obs = calc_ft(array.obs, array.e),
    d.sim = calc_ft(array.sim, array.e)
    
  )

} # f()

# ______________________________________________________________________________
# 6. Conduct posterior predictive check - all aggregated CHs ----

# timed loop that calls all the functions

# ______________________________________________________________________________

# set seed for sampling
set.seed(1223)

# loop over iterations
iters <- sample(1:7500, size = 1500)

all.discrep <- data.frame()

# also store E and sims
all.e <- array(data = NA,
               dim = c(3,
                       4,
                       length(iters)))

all.sim <- array(data = NA,
               dim = c(3,
                       4,
                       length(iters)))

for (i in 1:length(iters)) {
  
  # timer
  if (i == 1) start.time <- Sys.time()
  
  iter.i <- iters[i]
  
  # extract posterior draws
  draw.open <- samples.2[iter.i, ]
  draw.sex <- samples.sex.2[iter.i, ]
  
  # calculate probabilities
  probs.tbl <- calc_prob(.draw = draw.open, .conditions = all.init.conditions)
  
  # calculate total probabilities
  total.probs.tbl <- calc_total_p(.iter.i = iter.i, .ind.yr = ind.yr.tbl)
  
  # expected CH frequencies
  freqs.tbl <- calc_e_ch_freq(.probs = probs.tbl, 
                              .ch = open.ch.true, 
                              .draw = draw.sex, 
                              .total.probs = total.probs.tbl)
  
  # add NA observation (those caught in t4)
  freqs.tbl <- freqs.tbl |>
    
    add_row(pattern = NA, first.year = 4, freq = 175)
  
  # simulate CHs
  sim.ch <- sim_ch(.probs = probs.tbl, 
                   .ch = open.ch.true, 
                   .draw = draw.sex,
                   .total.probs = total.probs.tbl)
  
  # add "first.year" column
  sim.ch <- sim.ch |> mutate(first.year = 4 - nchar(pattern))
  
  # calculate discrepancies
  discrep.tbl <- calc_discrep(.ch.obs = open.ch.true,
                              .sim.freq = sim.ch,
                              .e.freq = freqs.tbl)
  
  # store m arrays
  all.e[, , i] <- freq_to_marray(freqs.tbl)
  all.sim[, , i] <- freq_to_marray(sim.ch)
  
  # add iteration and bind
  all.discrep <- rbind(all.discrep,
                       cbind(data.frame(iter = i),
                             discrep.tbl))
  
  # time iterations after 10 draws
  if (i == 10) {
    
    # compute time difference, convert to numeric seconds
    total.secs <- (Sys.time() - start.time) |> as.numeric(units = "secs")
  
    # divide by 10
    sec.per.draw <- total.secs / 10
    
    # print
    print(paste0("Time per draw: ", round(sec.per.draw, digits = 2), " s"))
    
    # estimate how long length(iters) - 10 should take in h
    h.til.done <- ((length(iters) - 10) * sec.per.draw) / 3600
    
    # print it in the console
    print(paste0("Estimated time remaining: ", round(h.til.done, digits = 1), " h"))
    
  }
  
  # progress
  if (i %% 10 == 0) {
    
    # current time
    # time difference
    
    print(paste0("Completed draw ", i, " of ", length(iters)))
    
    # if > 10, give an estimate of the remaining time
    # AND the 
    if (i > 10) {
      
      # calculate time
      s.til.done <- ((length(iters) - i) * sec.per.draw)
      
      clock.time.when.done <- as.POSIXct(Sys.time()) + s.til.done
      
      print(paste0("Estimated completion at ", 
                   substr(as.character(clock.time.when.done), 1, 16), " PST"))
      
    }
    
  }
  
} # i

# save
saveRDS(all.discrep, "ppc/open/discrep.all.rds")

# ______________________________________________________________________________
# 8. Posterior predictive p-values ----
# ______________________________________________________________________________
# 8a. Calculate PPPval ----
# ______________________________________________________________________________

sum(all.discrep$d.sim > all.discrep$d.obs) / nrow(all.discrep)  # 0.1713333

# ______________________________________________________________________________
# 8b. Plot ----
# ______________________________________________________________________________

ggplot(data = all.discrep) +
  
  theme_classic() +
  
  geom_abline(intercept = 0,
              slope = 1,
              linetype = "dashed") +
  
  geom_point(aes(x = d.obs,
                 y = d.sim),
             color = "#CC0033",
             shape = 21,
             size = 0.8,
             alpha = 0.25) +
  
  coord_cartesian(xlim = c(min(c(all.discrep$d.obs, all.discrep$d.sim)),
                           max(c(all.discrep$d.obs, all.discrep$d.sim))),
                  ylim = c(min(c(all.discrep$d.obs, all.discrep$d.sim)),
                           max(c(all.discrep$d.obs, all.discrep$d.sim)))) +
  
  xlab("Discrepancy (observed)") +
  ylab("Discrepancy (simulated)")

ggsave(filename = "discrep_plot.png",
       path = paste0(getwd(), "/final_plots/"),
       width = 300,
       height = 300,
       units = "px",
       scale = 4,
       dpi = 400)

# next - add log discrepancy

# ______________________________________________________________________________
# 8c. Distribution ----
# ______________________________________________________________________________

# pivot
all.discrep.long <- all.discrep |>
  
  pivot_longer(cols = c(d.obs, d.sim),
               names_to = "dataset",
               values_to = "discrepancy") |>
  
  # factor names
  mutate(dataset = factor(dataset,
                          levels = c("d.obs", "d.sim"),
                          labels = c("observed", "simulated"))) |>
  
  # log discrepancy
  mutate(log.discrepancy = log(discrepancy))

# plot
ggplot(data = all.discrep.long) +
  
  theme_classic() +

  
  geom_density(aes(x = log.discrepancy,
                   color = dataset,
                   fill = dataset),
               linewidth = 0.6,
               alpha = 0.5) +
  
  xlab("ln(Discrepancy)") +
  ylab("Density") +
  
  scale_color_manual(values = c("#CC0033", "gray")) +
  scale_fill_manual(values = c("#CC0033", "gray")) +
  
  theme(legend.title = element_blank(),
        legend.position = c(0.23, 0.85),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.5, "cm"))

ggsave(filename = "discrep_dist.png",
       path = paste0(getwd(), "/final_plots/"),
       width = 300,
       height = 300,
       units = "px",
       scale = 4,
       dpi = 400)
