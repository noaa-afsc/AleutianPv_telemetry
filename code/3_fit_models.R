# remotes::install_github('bmcclintock/langevinSSM')
library(langevinSSM)
library(sf)
library(terra)
library(here)
library(dplyr)
library(ggplot2)
library(aniMotum)

source(here("code","getCovs.R"))
source(here("code","thinNearTimes.R"))

# ------------------------------------------- data --------------------------------------------
pv_locs_sf <- readRDS(here("data","processed","pv_locs_sf.rds"))

# aniMotum's speed/distance/angle prefilter (coordinates in km here)
pf <- suppressMessages(aniMotum::fit_ssm(pv_locs_sf %>% rename(x.sd = x.err, y.sd = y.err), pf = TRUE))
pf$region    <- pv_locs_sf$region
pf$sex       <- pv_locs_sf$sex
pf$age_class <- pv_locs_sf$age_class

# fixes kept by the prefilter, without Least-Squares fixes and Argos fixes with an error ellipse semi-major axis
# > 50 km; ellipse orientation from radians to degrees. Done before track_ranges: prediction times must lie within
# the first and last fix that is kept (formatData stops if a prediction time is before the first fix of its track)
pf_clean <- pf %>%
  filter(keep == TRUE) %>%
  rename(x.err = x.sd, y.err = y.sd) %>%
  mutate(eor = eor * 180 / pi) %>%
  filter(obs.type != "LS") %>%
  filter(is.na(smaj) | smaj <= 50)

# prediction times (not used by the fits below; for the prediction script): the times in predTimes.rds within
# each track, plus a regular 'interp'-min grid
predTimes <- readRDS(here("data","processed","predTimes.rds"))

track_ranges <- pf_clean %>%
  group_by(id, region) %>%
  summarise(min_date = min(date), max_date = max(date), .groups = "drop")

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

# tracks split at gaps > 4 h between fixes (id suffix _1, _2, ...): long gaps are poorly informed by the model.
# Time steps in minutes; coordinates and error ellipse axes from km to m
pvDat_noNA <- formatData(data = pf_clean, max_dt = "4 hours", time.unit = "mins")
for (v in c("x", "y", "smaj", "smin")) pvDat_noNA[[v]] <- pvDat_noNA[[v]] * 1000

# ---------------------------------------- covariates -----------------------------------------
pv_ext <- sf::st_bbox(sf::st_as_sf(pvDat_noNA, coords = c("x","y"), crs = 3571))

# NOAA ETOPO 1 arc-minute bathymetry (marmap::getNOAA.bathy, via getCovs) projected to EPSG:3571 with 500 m
# cells, over the bounding box of all fixes extended by 200 km on each side
covs_buffered <- getCovs(target_ext = pv_ext[c("xmin", "xmax", "ymin", "ymax")], buffer_meters = 200000, target_res = 500)

# Land: full-resolution GSHHG coastline polygons (level 1), version 2.3.7
gshhg_url <- "https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip"
gshhg <- here("data","GSHHS_shp","f","GSHHS_f_L1.shp")
if (!file.exists(gshhg)) {   # download once (150 MB zip) and keep only the full-resolution level-1 layer (~200 MB)
  zipfile <- tempfile(fileext = ".zip")
  options(timeout = max(3600, getOption("timeout")))
  download.file(gshhg_url, zipfile, mode = "wb")
  unzip(zipfile, files = paste0("GSHHS_shp/f/GSHHS_f_L1.", c("shp", "shx", "dbf", "prj")), exdir = here("data"))
  unlink(zipfile)
}
# the study area crosses the antimeridian, so the two sides are read separately and then projected
sf_use_s2(FALSE)
box <- st_segmentize(st_as_sfc(st_bbox(covs_buffered$bathy)), 10000)
ll  <- st_coordinates(st_transform(box, 4326))
lon <- ll[, 1]; lat <- ll[, 2]
w1 <- st_as_text(st_as_sfc(st_bbox(c(xmin = min(lon[lon > 0]), xmax = 180, ymin = min(lat), ymax = max(lat)), crs = st_crs(4326))))
w2 <- st_as_text(st_as_sfc(st_bbox(c(xmin = -180, xmax = max(lon[lon < 0]), ymin = min(lat), ymax = max(lat)), crs = st_crs(4326))))
land <- rbind(st_read(gshhg, wkt_filter = w1, quiet = TRUE), st_read(gshhg, wkt_filter = w2, quiet = TRUE))
land <- land[!duplicated(land$id), ]
land <- suppressWarnings(st_intersection(st_make_valid(st_transform(land, 3571)), box))
land <- st_collection_extract(land[!st_is_empty(land), ], "POLYGON")

# harbour seals haul out, so the barrier wall (barrier = 0) is moved 'haulout' m inland of the GSHHG shoreline by
# adding it to the exact signed distance (m) from each cell centre to the coastline (positive at sea, negative on
# land). barrier is then the distance to that wall: >= haulout in every water cell, 0 to haulout just inland.
# Arithmetic drops the "barLangevin" attribute that marks the signed distance field, so it is set again
haulout <- 500
barrier <- prepBarrier(land, template = covs_buffered$bathy, restricted = TRUE) + haulout
attr(barrier, "barLangevin") <- TRUE

# water mask on the covariate grid (1 = water, 0 = land; a cell is land if its centre is inside a GSHHG polygon,
# the same rule that gives the barrier its sign). Used to route the starting paths and for getUD/maskLeakage
mask <- terra::rasterize(terra::vect(land), terra::rast(covs_buffered$bathy), field = 0, background = 1)

# map of the fixes by region
plot(covs_buffered$bathy)
plot(st_geometry(land), add = TRUE, lwd = 0.3)
regionCol <- c(eastern = 2, central = 4, western = 5)
for (r in names(regionCol)) {
  i <- which(pvDat_noNA$region == r)
  points(pvDat_noNA$x[i], pvDat_noNA$y[i], col = regionCol[[r]], pch = ".")
}

# habitat layers (centred and scaled): depth, distance to the barrier wall, their product, and seafloor slope.
# spatialCovs holds the habitat layers only; the barrier is given separately with 'barrier'
raw_bathy <- covs_buffered$bathy
raw_slope <- terra::terrain(raw_bathy, v = "slope", unit = "degrees")
raw_slope <- ifel(is.na(raw_slope), 0, raw_slope)

spatialCovs <- list(
  bathy    = scale(raw_bathy),
  d2c      = scale(barrier),
  bathyd2c = scale(raw_bathy * barrier),
  slope    = scale(raw_slope)
)
for (n in names(spatialCovs)) names(spatialCovs[[n]]) <- n
wrappedSpatialCovs <- lapply(spatialCovs, terra::wrap)

# fixes < 1 min after the previous one get dt = 0: they share the previous fix's latent state (fitLangevin maps
# them together), so both observations inform the location. Segments with fewer than 2 observed locations cannot
# be fitted. The dplyr steps drop the class and the time unit, so both are put back
pvDatthin_noNA <- thinNearTimes(pvDat_noNA, mergeMin = 1, smajMax = NULL)   # large ellipses already removed above
pvDatthin_noNA <- pvDatthin_noNA %>%
  group_by(id) %>%
  filter(sum(!is.na(x) & !is.na(y)) >= 2) %>%
  ungroup() %>%
  data.frame()
if (is.factor(pvDatthin_noNA$id)) pvDatthin_noNA$id <- droplevels(pvDatthin_noNA$id)
class(pvDatthin_noNA) <- c("dataLangevin", class(pvDatthin_noNA))
attr(pvDatthin_noNA, "time.unit") <- "mins"

# ------------------------------------------ fitting ------------------------------------------
# For each region:
# 1. pilot fit without the barrier (lambda = 0): sigma, gamma and the observation error parameters. The start
#    values come from initialValues (measurement-error-corrected variogram)
# 2. trimTracks: fixes deep inside the barrier that the pilot's error model cannot put near the water are set to
#    missing (the time step stays)
# 3. chooseLambda: a fixed barrier strength, the largest value of a grid below the stability limit of the longest
#    time step (0.8, 0.4, ... x the limit) at which the objective and the path at the start values are not
#    sensitive to rounding (the same with the likelihood terms added in another order: f vs f_alt). lambda = "tied"
#    (the limit of every step) is not used: for the many short steps of these tracks it makes the wall so stiff
#    that segments keep folding (western: one fold left after 40 rounds)
# 4. fit with that lambda, fold guard on, beta from 0, then fixFolds: checkFit -> dropFixes -> refit until no
#    potential fold or jump is left. The likelihood is always summed in the same order, so the results do not
#    depend on 'ncores' (it only changes the time)
# the covariates are smoothed over all cells (Gaussian kernel sd 'smoothSD', see below), so near the coast the
# smoothed layers also carry how close the land is, and the betas are for the covariates averaged over the
# surrounding ~1 km, not at the location. waterOnly = TRUE smooths over water cells only (this fitted worse). With rawFirst = TRUE the raw layers are fitted first and the
# smoothed layers are used only if potential problems remain
obsPar        <- list(psi = 1, psi_maj = 1, b_min = 1, b_maj = 1, tau = c(1, 1), rho_o = 0)
scaleFactor   <- 1000
ncores        <- 5                          # threads; the results do not depend on it
minSupport    <- 0.01                       # a fix inside the barrier is "inside" if < 1% of its error distribution is within 1 cell of the water
innerControl  <- list(maxit = 5000, tol10 = 0)
smoothSD      <- 1000                       # perception scale (m) of the smoothed layers, a modelling choice
rawFirst      <- FALSE                      # TRUE: raw layers first, smoothed layers only if potential problems remain
smoothD2c     <- FALSE                      # TRUE: d2c also averaged over water (FALSE: d2c at the location, as the barrier)
waterOnly     <- FALSE                      # FALSE: smoothCovs over all cells, as in the first fits; TRUE: bathy and slope over water only
smooth_water <- function(r, sd, water) {
  k <- terra::focalMat(r, sd, "Gauss")
  num <- terra::focal(terra::mask(r, water, maskvalues = 0), k, fun = "sum", na.rm = TRUE)
  den <- terra::focal(water, k, fun = "sum", na.rm = TRUE)
  terra::ifel(den > 0, num / den, NA)
}
scale_water <- function(r, water) {
  w <- terra::mask(r, water, maskvalues = 0)
  s <- (r - terra::global(w, "mean", na.rm = TRUE)[1, 1]) / terra::global(w, "sd", na.rm = TRUE)[1, 1]
  terra::ifel(is.na(s), 0, s)                          # far inland (no water within the kernel): the water mean
}
bathy_s <- smooth_water(raw_bathy, smoothSD, mask)
slope_s <- smooth_water(raw_slope, smoothSD, mask)
spatialCovs_s <- list(
  bathy    = scale_water(bathy_s, mask),
  d2c      = if (smoothD2c) scale_water(smooth_water(barrier, smoothSD, mask), mask) else spatialCovs$d2c,
  bathyd2c = scale_water(bathy_s * barrier, mask),
  slope    = scale_water(slope_s, mask)
)
for (n in names(spatialCovs_s)) names(spatialCovs_s[[n]]) <- n
attr(spatialCovs_s, "smooth_sd") <- smoothSD
spatialCovs_water <- spatialCovs_s
# all-cell smoothing (as in the first fits): it fitted every region better than the water-only version (lower
# objective with fewer fixes removed). Near the coast the smoothed depth, slope and d2c take in land values, so
# they also describe how close a cell is to land
if (!waterOnly) spatialCovs_s <- smoothCovs(spatialCovs, sd = smoothSD)   # every layer of spatialCovs is a habitat layer

# starting path: each animal routed around land as one track, then the rows get their segment ids back. Routing
# each short segment on its own leaves more of the starting path on land, because pathroutr cannot route a
# segment that starts or ends on land
routeAnimals <- function(dat, maskRast) {
  seg <- as.character(dat$id)
  animal <- sub("_[0-9]+$", "", seg)                            # formatData's segment suffixes (_1, _2, ...)
  key <- paste(animal, as.numeric(dat$date))
  dat$id <- animal
  out <- routeTracks(dat, maskRast)
  out$id <- factor(seg[match(paste(out$id, as.numeric(out$date)), key)], levels = unique(seg))
  out <- out[order(match(out$id, unique(seg)), out$date), ]
  out$dt[!duplicated(out$id)] <- 0                                # each segment starts again
  out
}

# steps 1-4 with the habitat layers 'covs' and the barrier 'barrier'
fit_region <- function(dat, covs = spatialCovs) {
  # 1. pilot fit without the barrier force (lambda = 0). The barrier is still given: it is stored in the pilot,
  #    and chooseLambda needs a fit with a barrier
  par0 <- obsPar; par0$mu <- cbind(dat$mu.x_pr, dat$mu.y_pr)
  pilot <- fitLangevin(dat, spatialCovs = covs, barrier = barrier, lambda = 0, par = par0,
                       scaleFactor = scaleFactor, inner.control = innerControl, calcSE = FALSE, ncores = ncores,
                       control = list(iter.max = 150, eval.max = 300))
  # 2. fixes deep inside the barrier
  dat <- trimTracks(dat, barrier = barrier, minSupport = minSupport, obsError = pilot)
  # 3. lambda (the barrier is taken from the pilot)
  cl <- chooseLambda(pilot, dat, covs, ncores = ncores)
  # 4. fit (fold guard, beta from 0: the pilot's betas without the barrier are not a good start), then fixFolds
  par1 <- getPar(pilot); par1$beta[] <- 0
  par1$mu <- cbind(dat$mu.x_pr, dat$mu.y_pr); par1$vel <- NULL; par1$lambda <- NULL
  rm(pilot); invisible(gc())
  fit <- fitLangevin(dat, spatialCovs = covs, barrier = barrier, lambda = cl$lambda, par = par1,
                     scaleFactor = scaleFactor, inner.control = innerControl, ncores = ncores, foldGuard = TRUE,
                     control = list(iter.max = 1000, eval.max = 2000))
  res <- fixFolds(fit, dat, covs, maxRounds = 40, maxDropFrac = 0.02, ncores = ncores, minSupport = minSupport)
  rm(fit); invisible(gc())
  res$lambda      <- cl$lambda
  res$lambda_grid <- cl$grid
  res$inside      <- attr(dat, "inside")                          # fixes removed by trimTracks
  res$smooth_sd   <- if (is.null(attr(covs, "smooth_sd"))) 0 else attr(covs, "smooth_sd")   # 0: raw layers
  res
}

# smoothed layers (rawFirst = FALSE), or raw layers first and smoothed layers only if potential problems remain
fit_region_fallback <- function(dat) {
  if (rawFirst) {
    res <- fit_region(dat, spatialCovs)
    if (res$ok) return(res)
    cat(sprintf("Potential problems remain with the raw layers: refitting with smoothed layers (sd = %g m)\n", smoothSD))
  }
  resSmooth <- fit_region(dat, spatialCovs_s)
  if (rawFirst && !resSmooth$ok) {
    cat("The smoothed layers did not help: keeping the fit with the raw layers (see res$check)\n")
    return(res)
  }
  resSmooth
}

# the habitat covariates a result was fitted with (for getUD, plot, predLangevin; the barrier comes from the fit)
covsUsed <- function(res) if (res$smooth_sd > 0) spatialCovs_s else spatialCovs

# the data of a region (all regions: region = NULL), starting path routed around land
region_data <- function(region = NULL) {
  dat <- if (is.null(region)) pvDatthin_noNA else pvDatthin_noNA[pvDatthin_noNA$region == region, ]
  if (is.factor(dat$id)) dat$id <- droplevels(dat$id)
  routeAnimals(dat, mask)
}

# UD map with the fitted paths, and the fitted path locations on land. plot() sets the cells with log UD = -Inf
# (UD below double precision) to the smallest finite value and warns how many there are
map_region <- function(res, pad = c(-50000, -50000, 50000, 50000)) {
  fit <- res$fit
  ext <- terra::ext(sf::st_bbox(sf::st_as_sf(res$data[!is.na(res$data$x), ], coords = c("x","y"), crs = 3571)) + pad)
  p <- plot(fit, spatialCovs = covsUsed(res), maskRast = mask, extent = ext, normalize = TRUE)
  print(p)
  ud <- getUD(spatialCovs = covsUsed(res), fit = fit, normalize = TRUE, maskRast = mask, extent = ext, plot = FALSE)
  list(plot = p, ud = ud, leaks = maskLeakage(fit, mask, level = 1, tolerance = 500))
}


# In each result:
#   res$ok               TRUE: no potential problems found by checkFit
#   res$check            the checkFit report of the final fit (print(res$check))
#   res$lambda           the fixed lambda used (res$lambda_grid: the chooseLambda grid)
#   res$dropped          fixes / segments removed by fixFolds, with the cause
#   res$inside           fixes removed by trimTracks
#   res$check$outliers   fixes inside the barrier beyond their error that the path does not follow (kept)
#   res$smooth_sd        0: raw layers; > 0: smoothed layers, kernel sd in m
#   res$data             the data fitted (after the removals)

# ----------------------------------------- western -------------------------------------------
wdat <- region_data("western")
resWest <- fit_region_fallback(wdat)
saveRDS(resWest, here("results","west.rds"))
fitWest <- resWest$fit
fitWest
mapWest <- map_region(resWest)

# ----------------------------------------- central -------------------------------------------
cdat <- region_data("central")
resCent <- fit_region_fallback(cdat)
saveRDS(resCent, here("results","cent.rds"))
fitCent <- resCent$fit
fitCent
mapCent <- map_region(resCent, pad = c(-50000, -75000, 50000, 75000))

# ----------------------------------------- eastern -------------------------------------------
edat <- region_data("eastern")
resEast <- fit_region_fallback(edat)
saveRDS(resEast, here("results","east.rds"))
fitEast <- resEast$fit
fitEast
mapEast <- map_region(resEast)

# ------------------------------------------- all ---------------------------------------------
alldat <- region_data()
resAll <- fit_region_fallback(alldat)
saveRDS(resAll, here("results","all.rds"))
resAll$check
fitAll <- resAll$fit
fitAll
mapAll <- map_region(resAll)

# smoothed layers (needed again for getUD/predLangevin of the regions fitted with them) and the barrier (also in
# each fit, as res$fit$barrier; needed only to fit again)
saveRDS(lapply(spatialCovs_s, terra::wrap), here("results","spatialCovs_s.rds"))
saveRDS(terra::wrap(barrier), here("results","barrier.rds"))

# ----------------------------------------- summary -------------------------------------------
resComb <- list(western = resWest, central = resCent, eastern = resEast, all = resAll)
problemChecks <- c("converged", "finite_SE", "no_fold", "no_jump", "no_inside")
do.call(rbind, lapply(names(resComb), function(reg) {
  r <- resComb[[reg]]
  data.frame(region = reg, ok = r$ok, objective = r$fit$objective, code = r$fit$convergence,
             lambda = r$lambda, smooth_sd = r$smooth_sd, segments = length(unique(r$data$id)),
             trimmed_inside = NROW(r$inside), fixes_removed = NROW(r$dropped), outliers_kept = NROW(r$check$outliers),
             potential_problems = paste(names(r$check$checks)[r$check$checks %in% FALSE &
                                                                names(r$check$checks) %in% problemChecks],
                                        collapse = ", "))
}))
