library(langevinSSM)
library(sf)
library(terra)
library(here)
library(dplyr)
library(ggplot2)
library(aniMotum)

source(here("code","getCovs.R"))

pv_locs_sf <- readRDS(here("data","processed","pv_locs_sf.rds"))

pf_ani <- aniMotum::format_data(pv_locs_sf %>% rename(x.sd=x.err,y.sd=y.err) %>% select(-latitude,-longitude))
pf <- aniMotum::fit_ssm(pf_ani, pf=TRUE, vmax=25)
pf$region <- pv_locs_sf$region

# filter out locations with low quality
pf_clean <- pf %>% 
  filter(keep==TRUE) %>%
  #filter(keep == TRUE & lc != "Z") %>% 
  rename(x.err = x.sd, y.err = y.sd) %>% 
  mutate(eor = eor * 180 / pi)

predTimes <- readRDS(here("data","processed","predTimes.rds"))

track_ranges <- pf_clean %>%
  group_by(id, region) %>%
  summarise(
    min_date = min(date), 
    max_date = max(date),
    .groups = "drop"
  )

predTimes_clean <- predTimes %>%
  inner_join(track_ranges, by = "id") %>%
  filter(date >= min_date & date <= max_date) %>%
  select(-min_date, -max_date) 

interp <- 30 

regular_times <- track_ranges %>%
  group_by(id, region) %>%
  reframe(date = seq(from = min_date, to = max_date, by = paste(interp, "mins")))

predTimes_interp <- predTimes_clean %>%
  as.data.frame() %>%                 
  select(-any_of("geometry")) %>%     
  bind_rows(regular_times) %>%          
  distinct(id, date, .keep_all = TRUE) %>% 
  arrange(id, date)     

pvDat <- formatData(data = pf_clean, predTimes=predTimes_clean)
pvDat$x <- pvDat$x * 1000
pvDat$y <- pvDat$y * 1000
pvDat$smaj <- pvDat$smaj * 1000
pvDat$smin <- pvDat$smin * 1000

pvDat_noNA <- formatData(data = pf_clean)
pvDat_noNA$x <- pvDat_noNA$x * 1000
pvDat_noNA$y <- pvDat_noNA$y * 1000
pvDat_noNA$smaj <- pvDat_noNA$smaj * 1000
pvDat_noNA$smin <- pvDat_noNA$smin * 1000

pv_ext <- sf::st_bbox(sf::st_as_sf(pvDat %>% filter(!is.na(x)),coords=c("x","y"),crs=3571))

covs_buffered <- getCovs(target_ext = pv_ext[c("xmin", "xmax", "ymin", "ymax")], buffer_meters = 1000000, target_res = 500)

plot(covs_buffered$bathy)
points(pvDat$x[which(pvDat$region=="eastern")],pvDat$y[which(pvDat$region=="eastern")],col=2,type="o")
points(pvDat$x[which(pvDat$region=="central")],pvDat$y[which(pvDat$region=="central")],col=4,type="o")
points(pvDat$x[which(pvDat$region=="western")],pvDat$y[which(pvDat$region=="western")],col=5,type="o")

mask <- terra::ifel(covs_buffered$mask == 0, 1, 0)
maskBuff <- maskBuffer(mask, bufferCells = 0)

scaleFactor <- 1000

land_cells <- terra::ifel(mask == 0, 1, NA)
seal_pts <- terra::vect(as.data.frame(pvDat_noNA), geom = c("x", "y"), crs = terra::crs(mask))
seal_corridor <- terra::aggregate(terra::buffer(seal_pts, 205000))
aleutians_land <- terra::mask(land_cells, seal_corridor)
aleutians_dist <- terra::distance(aleutians_land)

raw_bathy <- terra::ifel(covs_buffered$bathy > 0, 0, covs_buffered$bathy)
raw_bathyd2c <- raw_bathy * aleutians_dist
raw_slope <- terra::terrain(raw_bathy, v = "slope", unit = "degrees")
raw_slope <- terra::ifel(is.na(raw_slope), 0, raw_slope)

covs <- list(
  bathy    = scale(raw_bathy),
  d2coast  = scale(aleutians_dist),
  bathyd2c = scale(raw_bathyd2c),
  slope    = scale(raw_slope),
  barrier  = prepBarrier(maskBuff) 
)

wrappedcovs <- lapply(covs, terra::wrap)

leaks <- maskLeakage(pvDat_noNA,mask,level=1,tolerance=0, coord=c("x","y"))

## remove impossible error ellipse locations based on observed error
#makeNA <- leaks$leaked_data$obs_index[which(leaks$leaked_data$obs.type == "KF")]
#pvDat_noNA[makeNA, c("x","y","smaj","smin","eor")] <- NA

valid_ids <- pvDat_noNA %>%
  group_by(id) %>%
  summarize(n_valid = sum(!is.na(x) & !is.na(y))) %>%
  filter(n_valid >= 2) %>%
  pull(id)

pvDat_noNA <- pvDat_noNA %>%
  filter(id %in% valid_ids)

if (is.factor(pvDat_noNA$id)) {
  pvDat_noNA$id <- droplevels(pvDat_noNA$id)
}

pvDatEast_noNA <- pvDat_noNA %>% filter(region=="eastern")
parEastBest_noNA <- list(psi=1,tau=c(1,1),rho_o=0)

pvDatEast_noNA <- routeTracks(pvDatEast_noNA,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDatEast_noNA,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

source("code/splitEast.R")

pvDatEast_noNA <- pvDatEast_noNA[-c(115, 2182, 3242, 7136, 7378, 9274, 9915, 9916, 12484, 16007, 16169, 22299, 24967, 25119, 25176, 25219, 25242, 29968, 30170, 30175, 30572),]

fitEast0_noNA <- fitLangevin(pvDatEast_noNA, spatialCovs=covs, par = parEastBest_noNA, scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambdaEast_noNA <- suggestLambda(fitEast0_noNA, max_dt = median((pvDatEast_noNA)$dt))
fitEast_noNA <- fitLangevin(pvDatEast_noNA, spatialCovs=covs, par = getPar(fitEast0_noNA), scaleFactor = scaleFactor, barrier = "barrier", lambda = lambdaEast_noNA, silent=TRUE, initialInner=FALSE, polishOptim=TRUE,control=list(trace=1))
fitEastBest_noNA <- fitEast_noNA


for(i in 1:100){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2),
  #            rho_o = runif(1,-.2,.2))
  
  par <- getPar(fitEastBest_noNA)
  par$beta <- par$beta + rnorm(4,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDatEast_noNA$mu.x_pr,pvDatEast_noNA$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatEast_noNA, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner = FALSE, barrier = "barrier", lambda = lambdaEast_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitEastBest_noNA)) {
      fitEastBest_noNA <- fit
      parEastBest_noNA <- par
      print(fitEastBest_noNA)
      print(plot(fitEastBest_noNA,spatialCovs=covs,data=pvDatEast_noNA,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitEastBest_noNA,mask,level=1,tolerance = 1000)
      save(fitEastBest_noNA,parEastBest_noNA,lambdaEast_noNA,scaleFactor,pvDatEast_noNA, wrappedcovs, file="eastern_new.RData")
    }
  }
}

# coastal seals
pvDatEastCoast_noNA <- pvDatEast_noNA %>% filter(offshore==0)
parEastCoastBest_noNA <- list(psi=1,tau=c(1,1),rho_o=0)

fitEastCoast0_noNA <- fitLangevin(pvDatEastCoast_noNA, spatialCovs=covs, par = parEastCoastBest_noNA, scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambdaEastCoast_noNA <- suggestLambda(fitEastCoast0_noNA, max_dt = median((pvDatEastCoast_noNA)$dt))
fitEastCoast_noNA <- fitLangevin(pvDatEastCoast_noNA, spatialCovs=covs, par = parEastCoastBest_noNA, scaleFactor = scaleFactor, barrier = "barrier", lambda = lambdaEastCoast_noNA, silent=TRUE, control=list(trace=1))
fitEastCoastBest_noNA <- fitEastCoast_noNA


for(i in 1:100){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2),
  #            rho_o =runif(1,-0.25,0.25))
  
  par <- getPar(fitEastCoastBest_noNA)
  par$beta <- par$beta + rnorm(1,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDatEastCoast_noNA$mu.x_pr,pvDatEastCoast_noNA$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatEastCoast_noNA, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner = FALSE, barrier = "barrier", lambda = lambdaEastCoast_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitEastCoastBest_noNA)) {
      fitEastCoastBest_noNA <- fit
      parEastCoastBest_noNA <- par
      print(fitEastCoastBest_noNA)
      print(plot(fitEastCoastBest_noNA,spatialCovs=covs,data=pvDatEastCoast_noNA,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitEastCoastBest_noNA,mask,level=1,tolerance = 1000)
      save(fitEastCoastBest_noNA,parEastCoastBest_noNA,lambdaEastCoast_noNA,scaleFactor,pvDatEastCoast_noNA, wrappedcovs, file="easternCoastal_new.RData")
    }
  }
}


plot(fitEastBest_noNA,data=pvDatEast_noNA, spatialCovs=covs,maskRast=maskBuff)+labs(subtitle="Eastern Aleutians")

wrappedcovs <- lapply(covs,terra::wrap)
save(fitEastBest_noNA,parEastBest_noNA,lambdaEast_noNA,scaleFactor,pvDatEast_noNA, wrappedcovs, file="eastern.RData")

pvDatEast <- formatData(data = pf_clean %>% filter(region=="eastern"), predTimes=predTimes_interp  %>% filter(region=="eastern"))
pvDatEast$x <- pvDatEast$x * 1000
pvDatEast$y <- pvDatEast$y * 1000
pvDatEast$smaj <- pvDatEast$smaj * 1000
pvDatEast$smin <- pvDatEast$smin * 1000
fitEast_pred <- predLangevin(fitEastBest_noNA,data=pvDatEast ,spatialCovs=covs,silent=TRUE,inner.control=list(maxit=1000),max_iter=1000)
plot(fitEast_pred,data=pvDatEast, spatialCovs=covs,maskRast=maskBuff)+labs(subtitle="Eastern Aleutians")
leaksPred <- maskLeakage(fitEast_pred,mask,level=1,tolerance = 1000)

parPred <- getPar(fitEast_pred)
parPred$rho_o <- NULL 
fitPred <- fitLangevin(pvDatEast, spatialCovs=covs, par = parPred, scaleFactor = scaleFactor, control=list(trace=1),barrier = "barrier", lambda = lambdaEast_noNA, silent=TRUE)
fitPred

res <- residuals(fitEast_pred,data=pvDatEast,spatialCovs=covs)
