# Location predictions at the mid-points of all dives, for each region
library(langevinSSM)
library(terra)
library(here)
library(dplyr)
library(ggplot2)

# UD plots: plot() sets the cells with log UD = -Inf (UD below double precision) to the smallest finite value and
# warns how many there are. print() is needed for the plots to be written to the pdf when the script is sourced.
# Run after 3_fit_models.R. spatialCovs is the habitat layers each fit was made with (covsUsed(res)); the barrier
# (and lambda, barrierOnset and formula) are taken from the fits, so they are not given here. 

pvDat <- formatData(data = pf_clean, predTimes=predTimes_interp)
pvDat$x <- pvDat$x * 1000
pvDat$y <- pvDat$y * 1000
pvDat$smaj <- pvDat$smaj * 1000
pvDat$smin <- pvDat$smin * 1000

pvDat <- routeTracks(pvDat,maskBuffer(mask,bufferCells = 1))
prLeaks <- maskLeakage(pvDat,mask,level=1,tolerance=0, coord=c("mu.x_pr","mu.y_pr"))

# remove massive measurment errors and add location type classification
pvDat_full <- pvDat %>%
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
fit_pred_west <- predLangevin(resWest$fit,data=pvDatWest,spatialCovs=covsUsed(resWest),par=list(mu=as.matrix(pvDatWest %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))

pdf("results/UD_west.pdf")
print(plot(fit_pred_west,data=pvDatWest, spatialCovs=covsUsed(resWest),maskRast=mask,normalize=TRUE) + labs(subtitle="Western Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_west$estimates$random$mu$est[westDive,]))
dev.off()
leaks_west <- maskLeakage(fit_pred_west,mask,level=1,tolerance = 500)

pvDatCent <- pvDat_full %>% filter(region=="central")
centDive <- which(pvDatCent$loc_type=="dive")
fit_pred_cent <- predLangevin(resCent$fit,data=pvDatCent,spatialCovs=covsUsed(resCent),par=list(mu=as.matrix(pvDatCent %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))

pdf("results/UD_cent.pdf")
print(plot(fit_pred_cent,data=pvDatCent, spatialCovs=covsUsed(resCent),maskRast=mask,normalize=TRUE) + labs(subtitle="Central Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_cent$estimates$random$mu$est[centDive,]))
dev.off()
leaks_cent <- maskLeakage(fit_pred_cent,mask,level=1,tolerance = 500)

pvDatEast <- pvDat_full %>% filter(region=="eastern")
eastDive <- which(pvDatEast$loc_type=="dive")
fit_pred_east <- predLangevin(resEast$fit,data=pvDatEast,spatialCovs=covsUsed(resEast),par=list(mu=as.matrix(pvDatEast %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))

pdf("results/UD_east.pdf")
ext <- terra::ext(sf::st_bbox(sf::st_as_sf(pvDatEast[!is.na(pvDatEast$x), ], coords = c("x","y"), crs = 3571)) + c(-50000, -75000, 50000, 75000))
print(plot(fit_pred_east,data=pvDatEast, spatialCovs=covsUsed(resEast),maskRast=mask,normalize=TRUE,extent=ext) + labs(subtitle="Eastern Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_east$estimates$random$mu$est[eastDive,]))
dev.off()
leaks_east <- maskLeakage(fit_pred_east,mask,level=1,tolerance = 500)

pvDatAll <- pvDat_full 
allDive <- which(pvDatAll$loc_type=="dive")
fit_pred_all <- predLangevin(resAll$fit,data=pvDatAll,spatialCovs=covsUsed(resAll),par=list(mu=as.matrix(pvDatAll %>% select(mu.x_pr,mu.y_pr))),silent=TRUE,inner.control=list(maxit=1000))

pdf("results/UD_all.pdf")
print(plot(fit_pred_all,data=pvDatAll, spatialCovs=covsUsed(resAll),maskRast=mask,normalize=TRUE) + labs(subtitle="Aleutians") + geom_point(aes(x=mu.x,y=mu.y),data=fit_pred_all$estimates$random$mu$est[allDive,]))
dev.off()
leaks_all <- maskLeakage(fit_pred_all,mask,level=1,tolerance = 500)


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

predLocs_all <- NULL
mod <- get(paste0("fit_pred_","all"))
regLocs <- mod$estimates$random$mu$est
regLocs$se.mu.x <- mod$estimates$random$mu$se$mu.x
regLocs$se.mu.y <- mod$estimates$random$mu$se$mu.y
regLocs <- cbind(regLocs,confint(mod,"mu")[,c("mu.x_2.5%", "mu.x_97.5%", "mu.y_2.5%", "mu.y_97.5%")])
regLocs$region <- "all"
regLocs$loc_type <- get(paste0("pvDat",sub("^([a-z])", "\\U\\1", "all", perl = TRUE)))$loc_type
predLocs_all <- rbind(predLocs_all,regLocs)

attr(predLocs_all,"crs") <- st_crs(pv_locs_sf)
saveRDS(predLocs_all,file="results/predLocs_all.rds")
