# upscale_daylength.R
#
# Astronomical day length (sunrise to sunset, hours), shared by the CH4
# upscaling notebooks. Chamber fluxes were measured in daytime only, and the
# upscaling takes nighttime CH4 flux as 0, so a daily flux is
# hourly flux × day length.
#
# CBM model (Forsythe et al. 1995, Ecological Modelling 80:87-95), with
# p = 0.8333°: the sun's upper limb on the horizon, with standard refraction.
# This is the usual sunrise/sunset definition. Accurate to a few minutes at NY
# latitudes.

daylength_h <- function(lat_deg, doy) {
  theta <- 0.2163108 + 2 * atan(0.9671396 * tan(0.00860 * (doy - 186)))
  phi <- asin(0.39795 * cos(theta))                                   # solar declination
  p <- 0.8333 * pi / 180
  lat <- lat_deg * pi / 180
  x <- (sin(p) + sin(lat) * sin(phi)) / (cos(lat) * cos(phi))
  24 - (24 / pi) * acos(pmin(1, pmax(-1, x)))
}
