library(langevinSSM)
library(sf)
library(terra)
library(here)
library(dplyr)
library(ggplot2)
library(aniMotum)

source(here("code","getCovs.R"))

pv_locs_sf <- readRDS(here("data","processed","pv_locs_sf.rds"))

pf <- aniMotum::fit_ssm(pv_locs_sf %>% rename(x.sd=x.err,y.sd=y.err), pf=TRUE)

pf$region <- pv_locs_sf$region

# filter out locations with low quality
pf_clean <- pf %>% 
  filter(keep == TRUE & lc != "Z" & lc != "B" & lc != "A") %>% 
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
maskBuff <- maskBuffer(mask,bufferCells = 0)

scaleFactor <- 1000

covs <- list(bathy=covs_buffered$bathy / scaleFactor * mask, barrier = prepBarrier(maskBuff))
covs$d2coast <- scale(covs$barrier) * mask
covs$bathyd2c <- covs$bathy * covs$d2coast * mask
covs$slope <- terra::terrain(covs_buffered$bathy, v = "slope", unit = "degrees")
covs$slope <- scale(terra::ifel(is.na(covs$slope), 0, covs$slope)) * mask
wrappedcovs <- lapply(covs,terra::wrap)

leaks <- maskLeakage(pvDat_noNA,mask,level=1,tolerance=0, coord=c("x","y"))

# remove impossible error ellipse locations based on observed error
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

parBest_noNA <- list(psi=3,tau=c(1,1),rho_o=0)

pvDat_noNA <- routeTracks(pvDat_noNA,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDat_noNA,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

fit0_noNA <- fitLangevin(pvDat_noNA, spatialCovs=covs, par = parBest_noNA, scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambda_noNA <- suggestLambda(fit0_noNA, max_dt = median(pvDat_noNA$dt))
fit_noNA <- fitLangevin(pvDat_noNA, spatialCovs=covs, par = parBest_noNA, scaleFactor = scaleFactor, barrier = "barrier", lambda = lambda_noNA, silent=TRUE, control=list(trace=1))
fitBest_noNA <- fit_noNA


for(i in 1:100){
  message("Simulation ",i)
  par <- list(beta=rnorm(4,0,1),
              sigma = runif(1,500,1500),
              gamma = runif(1,0.5,4),
              psi = runif(1,1,5),
              tau = runif(2,0.5,2),
              rho_o = runif(1,-.2,.2))
  
  #par <- getPar(fitBest_noNA)
  #par$beta <- par$beta + rnorm(1,0,1)
  #par$sigma <- par$sigma + runif(1,-100,100)
  #par$gamma <- par$gamma + runif(1,-1,1)
  #par$psi <- max(par$psi + runif(1,-1,1),1)
  #par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDat_noNA$mu.x_pr,pvDat_noNA$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDat_noNA, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner = FALSE, barrier = "barrier", lambda = lambda_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitBest_noNA)) {
      fitBest_noNA <- fit
      parBest_noNA <- par
      print(fitBest_noNA)
      print(plot(fitBest_noNA,spatialCovs=covs,data=pvDat_noNA,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitBest_noNA,mask,level=1,tolerance = 1000)
      save(fitBest_noNA,parBest_noNA,lambda_noNA,scaleFactor,pvDat_noNA, wrappedcovs, file="aleutians.RData")
    }
  }
}

pvDat <- formatData(data = pf_clean, predTimes=predTimes_interp)
pvDat$x <- pvDat$x * 1000
pvDat$y <- pvDat$y * 1000
pvDat$smaj <- pvDat$smaj * 1000
pvDat$smin <- pvDat$smin * 1000

pvDat <- routeTracks(pvDat,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDat,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

fit_pred <- predLangevin(fitBest_noNA,data=pvDat ,spatialCovs=covs,silent=TRUE,inner.control=list(maxit=1000),max_iter=1000)
plot(fit_pred,data=pvDat, spatialCovs=covs,maskRast=maskBuff)
leaksPred <- maskLeakage(fit_pred,mask,level=1,tolerance = 1000)

parPred <- getPar(fitBest_noNA)
parPred$mu <- cbind(pvDat$mu.x_pr,pvDat$mu.y_pr)
parPred$vel <- NULL
fitPred <- fitLangevin(pvDat, spatialCovs=covs, par = parPred, control=list(trace=1), scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambda_noNA, silent=TRUE)
fitPred
plot(fitPred,data=pvDat, spatialCovs=covs,maskRast=maskBuff)
leaksfitPred <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)

for(i in 1:250){
  message("Simulation ",i)
  par <- list(beta=rnorm(4,0,1),
              sigma = runif(1,500,1500),
              gamma = runif(1,0.5,4),
              psi = runif(1,1,5),
              tau = runif(2,0.5,2),
              rho_o = runif(1,-.2,.2))
  
  #par <- getPar(fitPred)
  #par$beta <- par$beta + rnorm(1,0,1)
  #par$sigma <- par$sigma + runif(1,-100,100)
  #par$gamma <- par$gamma + runif(1,-1,1)
  #par$psi <- max(par$psi + runif(1,-1,1),1)
  #par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDat$mu.x_pr,pvDat$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDat, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambda_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitPred)) {
      fitPred <- fit
      parPred_noNA <- par
      print(fitPred)
      print(plot(fitPred,spatialCovs=covs,data=pvDat,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)
      save(fitPred,parPred_noNA,pvDat,fitBest_noNA,parBest_noNA,lambda_noNA,scaleFactor,pvDat_noNA,wrappedcovs, file="aleutians.RData")
    }
  }
}