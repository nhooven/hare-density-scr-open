# PROJECT: Open multi-session SCR
# SCRIPT: 09 - Posterior contrasts
# AUTHOR: Nate Hooven
# EMAIL: nathan.d.hooven@gmail.com
# BEGAN: 14 Dec 2026
# COMPLETED: 14 Dec 2026
# LAST MODIFIED: 14 Dec 2026
# R VERSION: 4.5.2

# ______________________________________________________________________________
# 1. Load packages ----
# ______________________________________________________________________________

library(tidyverse)

# ______________________________________________________________________________
# 2. Read in samples ----
# ______________________________________________________________________________

params.open <- readRDS("final_samples/samples_clean_2.rds")
params.d <- readRDS("final_samples/samples_clean_1.rds")

# ______________________________________________________________________________
# 3. Parameter estimates ----

# these will be very similar to the hazard model coefficients

# HELPER FUNCTIONS
# long draws (for densities)
long_draws <- function (x) {
  
  x.1 <- x |>
    
    as.data.frame() %>%
    
    pivot_longer(cols = colnames(x))
  
  return(x.1)
  
}

# function to extract medians and CIs
extract_med_ci <- function (x, ci.1 = 0.50, ci.2 = 0.90) {
  
  x.1 <- x %>%
    
    group_by(name) %>%
    
    summarize(
      
      med = median(value),
      sd = sd(value),
      lo.1 = as.numeric(hdi(value, ci = ci.1)[2]),
      up.1 = as.numeric(hdi(value, ci = ci.1)[3]),
      lo.2 = as.numeric(hdi(value, ci = ci.2)[2]),
      up.2 = as.numeric(hdi(value, ci = ci.2)[3])
      
    ) %>%
    
    ungroup()
  
  return (x.1)
  
}

# ______________________________________________________________________________
# 4. Rho ----
# ______________________________________________________________________________

# which ones?
real.rho <- c(30, 31, 33, 34, 36:49, 51:55, 57, 58, 60, 61, 63, 64)

# subset data
params.rho <- params.open |>
  
  # bind together
  do.call(rbind, args = _) |>
  
  # subset
  subset(select = real.rho) |>
  
  long_draws()

# extract summaries
rho.summary <- extract_med_ci(params.rho)

# add site and tau
rho.summary <- rho.summary |>
  
  mutate(
    
    site = c(1, 1, 10, 10, 11, 11, 12, 12, 2, 2, 3, 3, 4, 4, 4, 5, 5, 5, 6, 6, 6, 7, 7, 7, 8, 8, 9, 9, 9),
    tau = c(2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 2, 3, 1, 2, 3)
    
  ) |>
  
  # trt and cluster
  mutate(
    
    trt = case_when(
      
      site %in% c(3, 6, 9, 12) ~ "control",
      site %in% c(1, 5, 8, 10) ~ "retention",
      site %in% c(2, 4, 7, 11) ~ "piling"
      
    ),
    
    cluster = case_when(
      
      site %in% 1:3 ~ "1",
      site %in% 4:6 ~ "2",
      site %in% 7:9 ~ "3",
      site %in% 10:12 ~ "4"
      
    )
    
  ) |>
  
  mutate(trt = factor(trt, levels = c("control", "retention", "piling")))

# posterior contrasts within cluster
# use summary table for info so we can cleanly compute the contrasts by posterior draw
rho.info <- rho.summary |> dplyr::select(name, site, tau, trt, cluster)

# loop through draws
rho.contrasts <- data.frame()

for (i in 1:nrow(params.open[[1]])) {
  
  params.rho.i <- params.rho |>
    
    group_by(name) |>
    
    slice(i) |>
    
    ungroup()
  
  # loop by tau
  for (.tau in 2:3) {
    
    # loop by cluster
    for (.cluster in 1:4) {
      
      # subset rho.info
      focal.rho.info <- rho.info |> filter(tau == .tau,
                                           cluster == .cluster)
      
      focal.name.ctrl <- focal.rho.info$name[focal.rho.info$trt == "control"]
      focal.name.ret <- focal.rho.info$name[focal.rho.info$trt == "retention"]
      focal.name.pil <- focal.rho.info$name[focal.rho.info$trt == "piling"]
      
      # focal.df
      focal.df <- data.frame(
        
        "tau" = .tau,
        "cluster" = .cluster,
        "contrast" = c("ret-ctrl", "pil-ctrl"),
        "value" = c(params.rho.i$value[params.rho.i$name == focal.name.ret] -
                    params.rho.i$value[params.rho.i$name == focal.name.ctrl],
                    params.rho.i$value[params.rho.i$name == focal.name.pil] -
                    params.rho.i$value[params.rho.i$name == focal.name.ctrl])
        
      )
      
      # bind in
      rho.contrasts <- rbind(rho.contrasts, focal.df)
      
    } # .cluster
    
  } # .tau
  
} # i

# summarize
rho.contrasts.summary <- rho.contrasts |>
  
  group_by(tau, cluster, contrast) |>
  
  summarize(med = median(value),
            lo.2 = as.numeric(hdi(value, ci = 0.90))[2],
            up.2 = as.numeric(hdi(value, ci = 0.90))[3]) |>
  
  ungroup()

rho.contrasts.summary

# ______________________________________________________________________________
# 5. Density change ----
# ______________________________________________________________________________

# just the N values
d.df <- params.d |> do.call(rbind, args = _) |>
  
  as.data.frame() |>
  
  dplyr::select(1:48)

# S areas
S.areas <- readRDS("for_model/S_area.rds")

# constants
constant.list <- readRDS("for_model/constants.rds")

# site year lookup (these are in order)
site.year <- expand.grid(site = 1:12, year = 1:4)

# loop through each site-year and calculate D
all.D <- matrix(data = NA,
                nrow = nrow(d.df),
                ncol = ncol(d.df))

for (j in 1:48) {
  
  # focal site.year
  focal.col = site.year[j, ]
  
  # summarize (only if we trapped that year)
  if (focal.col$year == 1 & constant.list$first.year[focal.col$site] == 2) {
    
    focal.D <- vector(length = nrow(d.df))
    
  } else {
    
    # posterior density
    all.D[ , j] <- d.df[ , j] / S.areas$area.rect[focal.col$site]
    
  }
  
} # j

# ______________________________________________________________________________
# 7c. Calculate deltaD and percent deltaD - site-tau ----
# ______________________________________________________________________________

# site lookup
site.lookup <- read.csv("for_model/site_lookup.csv") |>
  
  group_by(SiteName) |>
  slice(1)  # keep only 1

# function
calc_deltaD <- function (.siteName,
                         .tau) {
  
  # translate .site to integer
  .siteID <- site.lookup$siteID[site.lookup$SiteName == .siteName]
  
  # if .tau == 1 and first.year == 2, throw an error
  if (.tau == 1 & constant.list$first.year[.siteID] == 2) { 
    
    print("Site not trapped during t1!") 
    
    # if good, proceed
  } else {
    
    # correct years
    if (.tau == 1) { t1 <- 1 ; t2 <- 2 }
    if (.tau == 2) { t1 <- 2 ; t2 <- 3 }
    if (.tau == 3) { t1 <- 3 ; t2 <- 4 }
    
    # pick correct columns
    col.t1 <- all.D[ , which(site.year$site == .siteID & site.year$year == t1)]
    col.t2 <- all.D[ , which(site.year$site == .siteID & site.year$year == t2)]
    
    # change metrics
    deltaD <- col.t2 - col.t1
    perc.deltaD <- (deltaD / col.t1) * 100
    
    # df
    out.df <- data.frame(
      
      site = .siteName,
      tau = .tau,
      perc.deltaD = perc.deltaD
      
    )
    
    return(out.df)
    
  }
  
} # fn

# bind together
all.deltaD <- bind_rows(
  
  calc_deltaD("1A", 2),
  calc_deltaD("1B", 2),
  calc_deltaD("1C", 2),
  calc_deltaD("2A", 2),
  calc_deltaD("2B", 2),
  calc_deltaD("2C", 2),
  calc_deltaD("3A", 2),
  calc_deltaD("3B", 2),
  calc_deltaD("3C", 2),
  calc_deltaD("4A", 2),
  calc_deltaD("4B", 2),
  calc_deltaD("4C", 2),
  
  calc_deltaD("1A", 3),
  calc_deltaD("1B", 3),
  calc_deltaD("1C", 3),
  calc_deltaD("2A", 3),
  calc_deltaD("2B", 3),
  calc_deltaD("2C", 3),
  calc_deltaD("3A", 3),
  calc_deltaD("3B", 3),
  calc_deltaD("3C", 3),
  calc_deltaD("4A", 3),
  calc_deltaD("4B", 3),
  calc_deltaD("4C", 3)
  
)

# add identifiers
all.deltaD <- all.deltaD |>

  mutate(
  
    cluster = case_when(
      
      site %in% paste0(1, c("A", "B", "C")) ~ "1",
      site %in% paste0(2, c("A", "B", "C")) ~ "2",
      site %in% paste0(3, c("A", "B", "C")) ~ "3",
      site %in% paste0(4, c("A", "B", "C")) ~ "4"
      
    ),
    
    trt = case_when(
      
      site %in% c("1A", "2B", "3B", "4A") ~ "retention",
      site %in% c("1B", "2A", "3A", "4B") ~ "piling",
      site %in% c("1C", "2C", "3C", "4C") ~ "control"
      
    )
    
  )

# posterior contrasts
# loop through draws
d.contrasts <- data.frame()

for (i in 1:nrow(params.d[[1]])) {
  
  params.d.i <- all.deltaD |>
    
    group_by(site, tau) |>
    
    slice(i) |>
    
    ungroup()
  
  # loop by tau
  for (.tau in 2:3) {
    
    # loop by cluster
    for (.cluster in 1:4) {
      
      focal.ctrl <- params.d.i |> filter(tau == .tau, cluster == .cluster, trt == "control")
      focal.ret <- params.d.i |> filter(tau == .tau, cluster == .cluster, trt == "retention")
      focal.pil <- params.d.i |> filter(tau == .tau, cluster == .cluster, trt == "piling")
      
      # focal.df
      focal.df <- data.frame(
        
        "tau" = .tau,
        "cluster" = .cluster,
        "contrast" = c("ret-ctrl", "pil-ctrl"),
        "value" = c(focal.ret$perc.deltaD - focal.ctrl$perc.deltaD,
                    focal.pil$perc.deltaD - focal.ctrl$perc.deltaD)
        
      )
      
      # bind in
      d.contrasts <- rbind(d.contrasts, focal.df)
      
    } # .cluster
    
  } # .tau
  
} # i

# summarize
d.contrasts.summary <- d.contrasts |>
  
  group_by(tau, cluster, contrast) |>
  
  summarize(med = median(value),
            lo.2 = as.numeric(hdi(value, ci = 0.90))[2],
            up.2 = as.numeric(hdi(value, ci = 0.90))[3]) |>
  
  ungroup()

# bind together for final table
all.summary <- d.contrasts.summary |>
  
  left_join(
    
    rho.contrasts.summary |> rename(rho.med = med,
                                    rho.lo = lo.2,
                                    rho.up = up.2)
    
  )

write.table(all.summary, "clipboard", sep = "\t")
