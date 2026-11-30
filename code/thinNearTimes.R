#' Prepare a dataLangevin object for faster, better-conditioned fitting
#'
#' Two data problems made the Laplace approximation in fitLangevin() slow and unstable for the
#' harbour seal data (western region, 24,319 obs):
#'
#' 1. Near-simultaneous fixes (e.g. a GPS fix and an Argos fix ~1 s apart). Each gets its own latent
#'    state (mu, vel), and the transition between them has variance ~ sigma^2 dt^3 (position) and
#'    ~ sigma^2 dt (velocity). This makes the inner Hessian extremely ill-conditioned, so TMB's inner Newton never
#'    converges (max inner gradient stalls at ~0.08 instead of ~1e-7) and the Laplace nll is noisy.
#'    fitLangevin() only shares the state when dt < 1e-6 time units (0.0036 s for hours).
#'    Fix: set dt = 0 for fixes less than `mergeMin` minutes after the previous fix. fitLangevin()
#'    (mapDuplicatedTimes / skip_step) then gives them the SAME latent state, and both
#'    observations still enter the likelihood.
#'
#' 2. Huge Argos error ellipses (smaj up to 914 km). With t-distributed errors these locations carry
#'    no information, but they leave the latent state of long gaps nearly unidentified (one inner
#'    posterior variance was 3.5e6 working units^2, i.e. sd ~1,900 km), so the outer gradient was ~1e12
#'    and nlminb stopped with "false convergence (8)".
#'    Fix: drop locations with smaj > `smajMax` metres (939 of 24,319 in the western region at 50 km).
#'
#' @param data dataLangevin object (output of formatData), coordinates and smaj in metres
#' @param mergeMin fixes closer than this (minutes) to the previous fix share a latent state
#' @param smajMax drop Argos locations with semi-major axis larger than this (same units as data$smaj);
#'   NULL keeps all
#' @return the data with dt recomputed (in attr(data, "time.unit")), attributes preserved
thinNearTimes <- function(data, mergeMin = 1, smajMax = 50000) {
  att <- attributes(data)
  if (!is.null(smajMax)) {
    drop <- !is.na(data$smaj) & data$smaj > smajMax
    message(sum(drop), " locations with smaj > ", smajMax, " removed")
    data <- data[!drop, , drop = FALSE]
  }
  tu <- if (is.null(att$time.unit)) "hours" else att$time.unit
  first <- !duplicated(data$id)
  # interpolation points (NA coordinates) are kept; dt is recomputed in the data's time unit
  dt <- c(0, as.numeric(diff(data$date), units = tu)); dt[first] <- 0
  thr <- as.numeric(as.difftime(mergeMin, units = "mins"), units = tu)
  near <- !first & dt > 0 & dt < thr
  message(sum(near), " fixes < ", mergeMin, " min after the previous fix now share its latent state (dt = 0)")
  dt[near] <- 0
  data$dt <- dt
  for (a in setdiff(names(att), c("names", "row.names"))) attr(data, a) <- att[[a]]
  data
}
