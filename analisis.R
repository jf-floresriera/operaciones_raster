#!/usr/bin/env Rscript
# Caracterización del piso térmico nival en el PNN Los Nevados
# Script en R
# Autores: Valentina Ramírez, Jesús Flores, Santiago Gallego, Viviana Peña

library(terra)

# --------------------------------------------------------------------
# 1. Parámetros generales
# --------------------------------------------------------------------

workdir <- "/home/rstudio/work"
datadir <- file.path(workdir, "data")
figdir <- file.path(workdir, "figs")

dir.create(datadir, showWarnings = FALSE, recursive = TRUE)
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

srtm_wgs84   <- file.path(datadir, "srtm_nevado_wgs84.tif")
srtm_9377    <- file.path(datadir, "srtm_nevado_epsg9377_r.tif")
srtm_9377_clip <- file.path(datadir, "srtm_nevado_clip_epsg9377_r.tif")
hs_9377_clip <- file.path(datadir, "hillshade_nevado_clip_epsg9377_r.tif")

src_crs <- "EPSG:4326"
target_crs <- "EPSG:9377"

# --------------------------------------------------------------------
# 2. Lectura y reproyección
# --------------------------------------------------------------------

if (!file.exists(srtm_wgs84)) {
  stop("No se encuentra el archivo SRTM en WGS84. Ejecute primero el flujo en Python.")
}

dem_wgs84 <- rast(srtm_wgs84)

if (!crs(dem_wgs84, proj = TRUE) %in% c(src_crs, "epsg:4326")) {
  crs(dem_wgs84) <- src_crs
}

if (!file.exists(srtm_9377)) {
  dem_9377 <- project(dem_wgs84, target_crs, method = "bilinear")
  writeRaster(dem_9377, srtm_9377, overwrite = TRUE)
} else {
  dem_9377 <- rast(srtm_9377)
}

# --------------------------------------------------------------------
# 3. Recorte al edificio volcánico
# --------------------------------------------------------------------
# IMPORTANTE: Ajustar estos valores al volcán en EPSG:9377

xmin <- 880000.0
ymin <- 1180000.0
xmax <- 895000.0
ymax <- 1195000.0

bb <- ext(xmin, xmax, ymin, ymax)

dem_clip <- crop(dem_9377, bb)
writeRaster(dem_clip, srtm_9377_clip, overwrite = TRUE)

# --------------------------------------------------------------------
# 4. Cálculo de hillshade
# --------------------------------------------------------------------

slope  <- terrain(dem_clip, "slope",  unit = "radians")
aspect <- terrain(dem_clip, "aspect", unit = "radians")

# Azimut 315°, altitud 45°
hs <- shade(slope, aspect, angle = 45, direction = 315)
writeRaster(hs, hs_9377_clip, overwrite = TRUE)

# --------------------------------------------------------------------
# 5. Visualización básica
# --------------------------------------------------------------------

png(file.path(figdir, "mde_nevado_9377_clip_r.png"), width = 800, height = 800)
plot(dem_clip, col = terrain.colors(50), main = "MDE Nevado del Ruiz (R, EPSG:9377)")
dev.off()

png(file.path(figdir, "hillshade_nevado_9377_clip_r.png"), width = 800, height = 800)
plot(hs, col = grey(0:100/100), legend = FALSE, main = "Hillshade Nevado del Ruiz (R)")
plot(dem_clip, col = terrain.colors(25, alpha = 0.5), add = TRUE)
dev.off()
