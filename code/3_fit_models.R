# remotes::install_github('bmcclintock/langevnSSM') 
library(langevinSSM)
library(sf)
library(terra)
library(here)
library(dplyr)
library(ggplot2)
library(aniMotum)

source(here("code","getCovs.R"))

pv_locs_sf <- readRDS(here("data","processed","pv_locs_sf.rds"))

pf <- suppressMessages(aniMotum::fit_ssm(pv_locs_sf %>% rename(x.sd=x.err,y.sd=y.err), pf=TRUE))

pf$region <- pv_locs_sf$region
pf$sex <- pv_locs_sf$sex
pf$age_class <- pv_locs_sf$age_class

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

pvDat_noNA <- routeTracks(pvDat_noNA,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDat_noNA,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

# remove observations that have such large measurement error that they fall outsite the rasters
pvDat_noNA <- pvDat_noNA[-c(11862, 29022, 40237, 51171, 53234, 53692, 54296, 58171, 58413, 60305, 60941, 60942, 63500, 67015, 67177, 73287, 75941, 76094, 76151, 76193, 76216, 80919, 81121, 81126, 81524, 81699, 88151, 89067, 111124, 111520, 115957, 116335, 116765, 120139, 122190, 123247, 124675, 125570, 125654, 126053, 126122, 126298, 126743, 126855, 127769, 129997, 130594, 132673, 133144, 136227, 141233),]

fit0_noNA <- fitLangevin(pvDat_noNA, spatialCovs=covs, par = list(psi=1,tau=c(1,1),rho_o=0), scaleFactor = scaleFactor, lambda = 0, barrier = "barrier", silent = TRUE)
lambda_noNA <- suggestLambda(fit0_noNA, max_dt = median(pvDat_noNA$dt))

par_noNA <- list(beta=c(-0.7513685, -0.1047316,  0.5002575,  0.3002977),
                     sigma=1413.732,
                     gamma=2.000106,
                     psi=1.564376,
                     tau=c(7.378309, 8.279552),
                     rho_o=0.1513955)

par_noNA$mu <- cbind(pvDat_noNA$mu.x_pr,pvDat_noNA$mu.y_pr)

fit_noNA <- fitLangevin(pvDat_noNA, spatialCovs=covs, par = par_noNA, scaleFactor = scaleFactor, barrier = "barrier", lambda = lambda_noNA, silent=TRUE, initialInner=FALSE, control=list(trace=1))
pdf("results/UD.pdf")
plot(fit_noNA,spatialCovs=covs,data=pvDat_noNA,maskRast=maskBuff,normalize=TRUE)
dev.off()
leaksBest <- maskLeakage(fit_noNA,mask,level=1,tolerance = 1000)

pvDat <- formatData(data = pf_clean, predTimes=predTimes_interp)
pvDat$x <- pvDat$x * 1000
pvDat$y <- pvDat$y * 1000
pvDat$smaj <- pvDat$smaj * 1000
pvDat$smin <- pvDat$smin * 1000

pvDat <- routeTracks(pvDat,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDat,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

# remove massive measurment errors and add location type classification
pvDat_full <- pvDat[-c(66392, 191927, 278841, 361136, 387799, 391890, 396876, 430798, 433548, 455205, 462283, 462285, 491887, 526167, 527506, 582404, 610222, 611942, 612360, 612682, 612995, 656768, 659156, 659331, 664789, 668142, 735775, 745787, 904945, 907053, 931314, 933335, 935907, 955804, 972763, 978797, 988226, 992722, 993253, 997236, 998090, 1000357, 1006725, 1007907, 1014217, 1027142, 1031972, 1058298, 1062218, 1086833, 1122614),] %>%
  select(-any_of(c("region", "geometry"))) %>% 
  left_join(track_ranges %>% as.data.frame() %>% select(id, region), by = "id") %>%
  mutate(
    loc_type = case_when(
      !is.na(x) ~ "observed",
      paste(id, date) %in% paste(predTimes_clean$id, predTimes_clean$date) ~ "dive",
      TRUE ~ "interp"
    ),
    id = as.factor(id)
  )

pvDatWest <- pvDat_full %>% filter(region=="western")
westDive <- which(pvDatWest$loc_type=="dive")
fit_pred_west <- predLangevin(fit_noNA,data=pvDatWest,spatialCovs=covs,par=list(mu=as.matrix(pvDatWest %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))
pdf("results/UD_west.pdf")
plot(fit_pred_west,data=pvDatWest, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE) + labs(subtitle="Western Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_west$estimates$random$mu$est[westDive,])
dev.off()
leaks_west <- maskLeakage(fit_pred_west,mask,level=1,tolerance = 1000)

pvDatCent <- pvDat_full %>% filter(region=="central")
centDive <- which(pvDatCent$loc_type=="dive")
fit_pred_cent <- predLangevin(fit_noNA,data=pvDatCent,spatialCovs=covs,par=list(mu=as.matrix(pvDatCent %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))
pdf("results/UD_cent.pdf")
plot(fit_pred_cent,data=pvDatCent, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE) + labs(subtitle="Central Aleutians")+ geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_cent$estimates$random$mu$est[centDive,])
dev.off()
leaks_cent <- maskLeakage(fit_pred_cent,mask,level=1,tolerance = 1000)

pvDatEast <- pvDat_full %>% filter(region=="eastern")
eastDive <- which(pvDatEast$loc_type=="dive")
fit_pred_east <- predLangevin(fit_noNA,data=pvDatEast,spatialCovs=covs,par=list(mu=as.matrix(pvDatEast %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))
pdf("results/UD_east.pdf")
plot(fit_pred_east,data=pvDatEast, spatialCovs=covs,maskRast=maskBuff,normalize=TRUE) + labs(subtitle="Eastern Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_east$estimates$random$mu$est[eastDive,])
dev.off()
leaks_east <- maskLeakage(fit_pred_east,mask,level=1,tolerance = 1000)

save(fit_pred_west,fit_pred_cent,fit_pred_east,pvDat,pvDat_full,fit_noNA,par_noNA,lambda_noNA,fit0_noNA,scaleFactor,pvDat_noNA,wrappedcovs, file="results/aleutians.RData")

predLocs <- NULL
for(reg in c("west","cent","east")){
  mod <- get(paste0("fit_pred_",reg))
  regLocs <- mod$estimates$random$mu$est
  regLocs$se.mu.x <- mod$estimates$random$mu$se$mu.x
  regLocs$se.mu.y <- mod$estimates$random$mu$se$mu.y
  regLocs <- cbind(regLocs,confint(mod,"mu")[,c("mu.x_2.5%", "mu.x_97.5%", "mu.y_2.5%", "mu.y_97.5%")])
  regLocs$region <- reg
  regLocs$loc_type <- get(paste0("pvDat",sub("^([a-z])", "\\U\\1", reg, perl = TRUE)))$loc_type
  predLocs <- rbind(predLocs,regLocs)
}
attr(predLocs,"crs") <- st_crs(pv_locs_sf)
saveRDS(predLocs,file="results/predLocs.rds")
