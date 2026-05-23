#!/usr/bin/env julia
# Caracterización del piso térmico nival en el PNN Los Nevados
# Script en Julia
# Autores: Valentina Ramírez, Jesús Flores, Santiago Gallego, Viviana Peña

using ArchGDAL
using Statistics
using Printf

# --------------------------------------------------------------------
# 1. Parámetros
# --------------------------------------------------------------------

workdir = "/home/rstudio/work"
datadir = joinpath(workdir, "data")
figdir  = joinpath(workdir, "figs")

isdir(datadir) || mkpath(datadir)
isdir(figdir)  || mkpath(figdir)

srtm_wgs84 = joinpath(datadir, "srtm_nevado_wgs84.tif")
srtm_9377  = joinpath(datadir, "srtm_nevado_epsg9377_jl.tif")
srtm_clip  = joinpath(datadir, "srtm_nevado_clip_epsg9377_jl.tif")
hs_tif     = joinpath(datadir, "hillshade_nevado_clip_epsg9377_jl.tif")

src_crs    = "EPSG:4326"
target_crs = "EPSG:9377"

# Bounding box ejemplo en EPSG:9377 (ajustar al volcán)
xmin = 880000.0
ymin = 1180000.0
xmax = 895000.0
ymax = 1195000.0

# --------------------------------------------------------------------
# 2. Funciones auxiliares
# --------------------------------------------------------------------

function reproject_with_gdalwarp(src::String, dst::String, target_crs::String)
    cmd = `gdalwarp -t_srs $target_crs -r bilinear $src $dst`
    println("Ejecutando: ", cmd)
    run(cmd)
end

function clip_with_gdalwarp(src::String, dst::String, xmin, ymin, xmax, ymax)
    # -te xmin ymin xmax ymax
    cmd = `gdalwarp -te $xmin $ymin $xmax $ymax $src $dst`
    println("Ejecutando: ", cmd)
    run(cmd)
end

function compute_hillshade(in_tif::String, out_tif::String; azimuth=315.0, altitude=45.0)
    ArchGDAL.read(in_tif) do ds
        band = ArchGDAL.getband(ds, 1)
        arr  = ArchGDAL.read(band)

        nrows, ncols = size(arr)

        # Gradiente simple en x y
        dzdx = zeros(Float64, nrows, ncols)
        dzdy = zeros(Float64, nrows, ncols)

        for i in 2:(nrows-1), j in 2:(ncols-1)
            dzdx[i, j] = ((arr[i, j+1] - arr[i, j-1]) / 2.0)
            dzdy[i, j] = ((arr[i+1, j] - arr[i-1, j]) / 2.0)
        end

        az_rad = deg2rad(azimuth)
        alt_rad = deg2rad(altitude)

        hs = zeros(Float64, nrows, ncols)
        for i in 1:nrows, j in 1:ncols
            slope_rad = atan(1.0 * hypot(dzdx[i, j], dzdy[i, j]))
            aspect_rad = atan(-dzdx[i, j], dzdy[i, j])
            hs[i, j] = 255.0 * (
                cos(alt_rad) * cos(slope_rad) +
                sin(alt_rad) * sin(slope_rad) * cos(az_rad - aspect_rad)
            )
        end

        # Recortar valores a [0, 255]
        hs .= max.(hs, 0.0)
        hs .= min.(hs, 255.0)

        driver = ArchGDAL.getdriver("GTiff")
        geotransform = ArchGDAL.getgeotransform(ds)
        proj = ArchGDAL.getproj(ds)

        ArchGDAL.create(driver, out_tif, ncols, nrows, 1, ArchGDAL.GDT_Byte) do ds_out
            ArchGDAL.setgeotransform!(ds_out, geotransform)
            ArchGDAL.setproj!(ds_out, proj)
            band_out = ArchGDAL.getband(ds_out, 1)
            ArchGDAL.write!(band_out, convert.(UInt8, hs))
        end
    end
end

# --------------------------------------------------------------------
# 3. Flujo principal
# --------------------------------------------------------------------

if !isfile(srtm_wgs84)
    error("No se encuentra el archivo SRTM en WGS84. Ejecute primero el flujo en Python.")
end

if !isfile(srtm_9377)
    println("Reproyectando a EPSG:9377 con gdalwarp...")
    reproject_with_gdalwarp(srtm_wgs84, srtm_9377, target_crs)
else
    println("Archivo reproyectado ya existe.")
end

if !isfile(srtm_clip)
    println("Recortando al bounding box del edificio volcánico...")
    clip_with_gdalwarp(srtm_9377, srtm_clip, xmin, ymin, xmax, ymax)
else
    println("Archivo recortado ya existe.")
end

if !isfile(hs_tif)
    println("Calculando hillshade en Julia...")
    compute_hillshade(srtm_clip, hs_tif; azimuth=315.0, altitude=45.0)
else
    println("Hillshade ya existe.")
end

println("Flujo de trabajo en Julia completado.")
