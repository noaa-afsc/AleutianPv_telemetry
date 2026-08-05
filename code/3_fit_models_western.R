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
maskBuff <- maskBuffer(mask,bufferCells = 0)

scaleFactor <- 1000

covs <- list(barrier = prepBarrier(maskBuff))
covs$bathy <- scale(covs_buffered$bathy * maskBuff)
covs$d2coast <- scale(covs$barrier * maskBuff)
covs$bathyd2c <- scale(covs_buffered$bathy * covs$barrier * maskBuff)
raw_slope <- terra::terrain(covs_buffered$bathy, v = "slope", unit = "degrees")
covs$slope <- scale(terra::ifel(is.na(raw_slope), 0, raw_slope) * maskBuff)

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

pvDatWest_noNA <- pvDat_noNA %>% filter(region=="western")
parWestBest_noNA <- list(psi=3,tau=c(1,1),rho_o=0)

pvDatWest_noNA <- routeTracks(pvDatWest_noNA,maskBuffer(mask,bufferCells = 1))
prLeaks_noNA <- maskLeakage(pvDatWest_noNA,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

fitWest0_noNA <- fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = parWestBest_noNA, scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambdaWest_noNA <- suggestLambda(fitWest0_noNA, max_dt = median((pvDatWest_noNA)$dt))
fitWest_noNA <- fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = parWestBest_noNA, scaleFactor = scaleFactor, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE, control=list(trace=1))
fitWestBest_noNA <- fitWest_noNA


for(i in 1:250){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2))
  
  par <- getPar(fitWestBest_noNA)
  par$beta <- par$beta + rnorm(1,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDatWest_noNA$mu.x_pr,pvDatWest_noNA$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitWestBest_noNA)) {
      fitWestBest_noNA <- fit
      parWestBest_noNA <- par
      print(fitWestBest_noNA)
      print(plot(fitWestBest_noNA,spatialCovs=covs,data=pvDatWest_noNA,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitWestBest_noNA,mask,level=1,tolerance = 1000)
      save(fitWestBest_noNA,parWestBest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western.RData")
    }
  }
}


plot(fitWestBest_noNA,data=pvDatWest_noNA, spatialCovs=covs,maskRast=maskBuff)+labs(subtitle="Western Aleutians")

wrappedcovs <- lapply(covs,terra::wrap)
save(fitWestBest_noNA,parWestBest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western.RData")

pvDatWest <- formatData(data = pf_clean %>% filter(region=="western"), predTimes=predTimes_interp  %>% filter(region=="western"))
pvDatWest$x <- pvDatWest$x * 1000
pvDatWest$y <- pvDatWest$y * 1000
pvDatWest$smaj <- pvDatWest$smaj * 1000
pvDatWest$smin <- pvDatWest$smin * 1000

pvDatWest <- routeTracks(pvDatWest,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDatWest,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

fitWest_pred <- predLangevin(fitWestBest_noNA,data=pvDatWest ,spatialCovs=covs,silent=TRUE,inner.control=list(maxit=1000),max_iter=1000)
plot(fitWest_pred,data=pvDatWest, spatialCovs=covs,maskRast=maskBuff)+labs(subtitle="Western Aleutians")
leaksPred <- maskLeakage(fitWest_pred,mask,level=1,tolerance = 1000)

parPred <- getPar(fitWestBest_noNA)
parPred$mu <- cbind(pvDatWest$mu.x_pr,pvDatWest$mu.y_pr)
parPred$vel <- NULL
fitPred <- fitLangevin(pvDatWest, spatialCovs=covs, par = parPred, control=list(trace=1), scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE)
fitPred
plot(fitPred,data=pvDatWest, spatialCovs=covs,maskRast=maskBuff)+labs(subtitle="Western Aleutians")
leaksfitPred <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)

for(i in 1:250){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2))
  
  par <- getPar(fitPred)
  par$beta <- par$beta + rnorm(1,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDatWest$mu.x_pr,pvDatWest$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatWest, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitPred)) {
      fitPred <- fit
      parWestPred_noNA <- par
      print(fitPred)
      print(plot(fitPred,spatialCovs=covs,data=pvDatWest,maskRast=maskBuff))
      leaksBest <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)
      save(fitWest_pred,fitPred,parWestPred_noNA,pvDatWest,fitWestBest_noNA,parWestBest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western.RData")
    }
  }
}


par <- getPar(fitWestBest_noNA)
par$mu <- parPred$mu
par$vel <- parPred$vel

fit <- fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = parPred, control=list(trace=1), scaleFactor = scaleFactor, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE)

res <- residuals(fitWest_pred,data=pvDatWest,spatialCovs=covs)
