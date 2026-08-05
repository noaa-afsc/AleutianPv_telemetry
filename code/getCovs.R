#' @param target_ext numeric vector of length 4 defining the target extent in the order: c(xmin, xmax, ymin, ymax).
#' @param buffer_meters distance (in meters) to expand the raster boundaries.
#' @param target_res cell resolution of the returned raster.
getCovs <- function(target_ext,   target_crs = "EPSG:3571", buffer_meters = 0, target_res = 821.408) {

  # 1. Base extent from original (IBCAO?) raster
  base_xmin <- target_ext["xmin"]
  base_xmax <- target_ext["xmax"]
  base_ymin <- target_ext["ymin"]
  base_ymax <- target_ext["ymax"]

  buf_xmin <- base_xmin - buffer_meters
  buf_xmax <- base_xmax + buffer_meters
  buf_ymin <- base_ymin - buffer_meters
  buf_ymax <- base_ymax + buffer_meters

  template <- terra::rast(
    xmin = buf_xmin, xmax = buf_xmax,
    ymin = buf_ymin, ymax = buf_ymax,
    resolution = c(target_res, target_res),
    crs = target_crs
  )

  template_poly <- terra::as.polygons(terra::ext(template), crs = terra::crs(template))
  template_poly_dense <- terra::densify(template_poly, interval = 10000)

  template_ll <- terra::project(template_poly_dense, "EPSG:4326")
  coords <- terra::geom(template_ll)[, c("x", "y")]

  lons <- coords[, "x"]
  lats <- coords[, "y"]
  lons_360 <- ifelse(lons < 0, lons + 360, lons)

  lon1_360 <- min(lons_360) - 0.5
  lon2_360 <- max(lons_360) + 0.5
  lat1 <- max(min(lats) - 0.5, -90)
  lat2 <- min(max(lats) + 0.5, 90)

  lon1 <- ifelse(lon1_360 > 180, lon1_360 - 360, lon1_360)
  lon2 <- ifelse(lon2_360 > 180, lon2_360 - 360, lon2_360)

  crosses_am <- lon1 > lon2

  message(sprintf("Querying NOAA ETOPO Database for bounding box:\n Lon: [%.2f, %.2f], Lat: [%.2f, %.2f]", lon1, lon2, lat1, lat2))

  noaa_raw <- marmap::getNOAA.bathy(lon1 = lon1, lon2 = lon2,
                                    lat1 = lat1, lat2 = lat2,
                                    resolution = 1, keep = FALSE,
                                    antimeridian = crosses_am)

  bathy_ll <- terra::rast(marmap::as.raster(noaa_raw))

  message("Projecting NOAA data to target UTM grid...")

  bathy_utm <- terra::project(bathy_ll, template, method = "bilinear")
  names(bathy_utm) <- "bathy"

  mask_utm <- terra::ifel(bathy_utm > 0, 1, 0)
  names(mask_utm) <- "land_mask"

  return(list(
    bathy = bathy_utm,
    mask = mask_utm
  ))
}
