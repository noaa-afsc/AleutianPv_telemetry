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

pvDatWest_noNA <- pvDat_noNA %>% filter(region=="western")

pvDatWest_noNA <- routeTracks(pvDatWest_noNA,maskBuffer(mask,bufferCells = 1))
prLeaks_noNA <- maskLeakage(pvDatWest_noNA,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

# remove observations that have such large measurement error that they fall outsite the rasters
pvDatWest_noNA <- pvDatWest_noNA[-c(1008, 1403, 5856, 6235, 6672, 10054, 12111, 13168, 14606, 15501, 15585, 15983, 16054, 16231, 16677, 16790, 17709, 19944, 20542, 22634, 23109),]

parWest_noNA <- list(beta = c(1.22892937925977, -2.77628585481277, -1.04635650020659,0.489027487398642), 
                     sigma = 1573.29138267377, 
                     gamma = 0.535968188637778, 
                     psi = 3.49115364089658, 
                     tau = c(8.68727336669028, 8.69622939598962), 
                     rho_o = 0.127560860243594)

parWest_noNA$mu <- cbind(pvDatWest_noNA$mu.x_pr,pvDatWest_noNA$mu.y_pr)

fitWest0_noNA <- fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = list(psi=3,tau=c(1,1),rho_o=0), scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambdaWest_noNA <- suggestLambda(fitWest0_noNA, max_dt = median((pvDatWest_noNA)$dt))
fitWest_noNA <- fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = parWest_noNA, scaleFactor = scaleFactor, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE, initialInner=FALSE, control=list(trace=1))

for(i in 1:250){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2))
  
  par <- getPar(fitWest_noNA)
  par$beta <- par$beta + rnorm(4,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$mu <- cbind(pvDatWest_noNA$mu.x_pr,pvDatWest_noNA$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatWest_noNA, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    if(AIC(fit)<AIC(fitWest_noNA)) {
      fitWest_noNA <- fit
      parWest_noNA <- par
      print(fitWest_noNA)
      print(plot(fitWest_noNA,spatialCovs=covs,data=pvDatWest_noNA,maskRast=maskBuff,normalize=TRUE))
      leaksBest <- maskLeakage(fitWest_noNA,mask,level=1,tolerance = 1000)
      save(fitWest_noNA,parWest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western_new3.RData")
    }
  }
}


plot(fitWest_noNA,data=pvDatWest_noNA, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE)+labs(subtitle="Western Aleutians")
print(plot(fitWest_noNA,spatialCovs=covs,data=pvDatWest_noNA,maskRast=maskBuff))
leaksFit <- maskLeakage(fitWest_noNA,mask,level=1,tolerance = 1000)

pvDatWest <- formatData(data = pf_clean %>% filter(region=="western"), predTimes=predTimes_interp  %>% filter(region=="western"))
pvDatWest$x <- pvDatWest$x * 1000
pvDatWest$y <- pvDatWest$y * 1000
pvDatWest$smaj <- pvDatWest$smaj * 1000
pvDatWest$smin <- pvDatWest$smin * 1000

pvDatWest <- routeTracks(pvDatWest,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDatWest,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

pvDatWest <- pvDatWest[-c(3230, 4401, 19164, 20438, 21962, 34102, 43500, 46724, 52633, 55521, 55805, 58242, 58813, 60041, 64248, 64970, 68358, 76600, 80122, 95804, 97833),]

fitWest_pred <- predLangevin(fitWest_noNA,data=pvDatWest ,spatialCovs=covs, par=list(mu=cbind(pvDatWest$mu.x_pr,pvDatWest$mu.y_pr)), silent=TRUE,inner.control=list(maxit=10000))
plot(fitWest_pred,data=pvDatWest, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE)+labs(subtitle="Western Aleutians")
leaksPred <- maskLeakage(fitWest_pred,mask,level=1,tolerance = 1000)

parPred <- list(beta = c(2.62844394430441, -2.39796959510661, -2.52260375261615, -0.425147681391459), 
                sigma = 1602.43939696486, 
                gamma = 0.461956725729485, 
                psi = 1.95833455411724, 
                tau = c(7.83410936381921, 10.564678561683), 
                rho_o = 0.132474777068792)

parPred$mu <- cbind(pvDatWest$mu.x_pr,pvDatWest$mu.y_pr)

fitPred <- fitLangevin(pvDatWest, spatialCovs=covs, par = parPred, control=list(trace=1), scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE)
fitPred
plot(fitPred,data=pvDatWest, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE)+labs(subtitle="Western Aleutians")
leaksfitPred <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)

for(i in 1:100){
  message("Simulation ",i)
  #par <- list(beta=rnorm(4,0,1),
  #            sigma = runif(1,500,1500),
  #            gamma = runif(1,0.5,4),
  #            psi = runif(1,1,5),
  #            tau = runif(2,0.5,2))
  
  par <- getPar(fitPred)
  par$beta <- par$beta + rnorm(4,0,1)
  par$sigma <- par$sigma + runif(1,-100,100)
  par$gamma <- par$gamma + runif(1,-1,1)
  par$psi <- max(par$psi + runif(1,-1,1),1)
  par$tau <- pmax(par$tau + runif(2,-0.5,2),0.5)
  par$rho_o <- par$rho_o + runif(1,-.2,.2)
  par$mu <- cbind(pvDatWest$mu.x_pr,pvDatWest$mu.y_pr)
  par$vel <- NULL
  
  fit <- tryCatch(suppressWarnings(suppressMessages(fitLangevin(pvDatWest, spatialCovs=covs, par = par, scaleFactor = scaleFactor, initialInner=FALSE, barrier = "barrier", lambda = lambdaWest_noNA, silent=TRUE))),error=function(e) e)
  
  if(!inherits(fit,"error")){
    print(fit$objective)
    if(AIC(fit)<AIC(fitPred)) {
      fitPred <- fit
      parPred <- par
      print(fitPred)
      print(plot(fitPred,spatialCovs=covs,data=pvDatWest,maskRast=maskBuff,normalize=TRUE))
      leaksBest <- maskLeakage(fitPred,mask,level=1,tolerance = 1000)
      save(fitWest_pred,fitPred,parPred,pvDatWest,fitWest_noNA,parWest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western_new3.RData")
      
      rm(fit)
      
      par <- getPar(fitWest_noNA)
      par$mu <- getPar(fitPred)$mu
      par$vel <- getPar(fitPred)$vel
      
      fit <- predLangevin(fitWest_noNA,data=pvDatWest ,spatialCovs=covs, par=par, silent=TRUE,inner.control=list(maxit=10000))
      
      if(!inherits(fit,"error")){
        print(fit$objective)
        if(AIC(fit)<AIC(fitWest_pred)) {
          fitWest_pred <- fit
          parWest_pred <- par
          print(fitWest_pred)
          print(plot(fitWest_pred,spatialCovs=covs,data=pvDatWest,maskRast=maskBuff,normalize=TRUE))
          leaksBest <- maskLeakage(fitWest_pred,mask,level=1,tolerance = 1000)
          save(fitWest_pred,fitPred,parPred,pvDatWest,fitWest_noNA,parWest_noNA,lambdaWest_noNA,scaleFactor,pvDatWest_noNA,wrappedcovs, file="western_new3.RData")
        }
      }
      rm(fit)
    }
  }
}

res <- residuals(fitPred,data=pvDatWest,spatialCovs=covs)
plot(res)