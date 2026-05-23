#!/usr/bin/env python3
"""
Caracterización del piso térmico nival en el PNN Los Nevados
Script en Python
Autores: Valentina Ramírez, Jesús Flores, Santiago Gallego, Viviana Peña
"""

import os
import ee
import geemap
import rioxarray as rxr
import xarray as xr
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource

# --------------------------------------------------------------------
# 1. Parámetros generales
# --------------------------------------------------------------------

# Carpeta de trabajo local
WORKDIR = "/home/rstudio/work"
DATADIR = os.path.join(WORKDIR, "data")
FIGDIR = os.path.join(WORKDIR, "figs")

os.makedirs(DATADIR, exist_ok=True)
os.makedirs(FIGDIR, exist_ok=True)

# Centro del área de estudio (cráter Arenas, Nevado del Ruiz)
lon_center = -75.319
lat_center = 4.892

# Tamaño del área cuadrada (15 km x 15 km, en metros aproximados)
half_size_m = 7500  # 7.5 km de radio

# CRS de origen (SRTM en GEE) y CRS objetivo (MAGNA-SIRGAS Origen Nacional)
SRC_CRS = "EPSG:4326"
TARGET_CRS = "EPSG:9377"

# Archivo local del MDE
SRTM_TIF_WGS84 = os.path.join(DATADIR, "srtm_nevado_wgs84.tif")
SRTM_TIF_9377 = os.path.join(DATADIR, "srtm_nevado_epsg9377.tif")
SRTM_TIF_CLIP = os.path.join(DATADIR, "srtm_nevado_clip_epsg9377.tif")
HILLSHADE_TIF = os.path.join(DATADIR, "hillshade_nevado_clip_epsg9377.tif")

# --------------------------------------------------------------------
# 2. Funciones auxiliares
# --------------------------------------------------------------------

def init_ee():
    """Inicializa la sesión de Earth Engine."""
    try:
        ee.Initialize(project='wide-origin-466923-d8')
    except Exception:
        ee.Authenticate()
        ee.Initialize(project='wide-origin-466923-d8')
        

def get_srtm_image():
    """Obtiene la imagen SRTM desde GEE."""
    dem = ee.Image("USGS/SRTMGL1_003").select("elevation")
    return dem


def get_aoi_square_meters():
    """
    Construye un cuadrado de 15x15 km alrededor del punto central,
    aproximando grados a partir de metros (solo para recorte inicial).
    """
    # Conversión aproximada metros -> grados (solo válida cerca del ecuador)
    meters_per_degree_lat = 111_320
    meters_per_degree_lon = 111_320 * np.cos(np.deg2rad(lat_center))

    delta_lat = half_size_m / meters_per_degree_lat
    delta_lon = half_size_m / meters_per_degree_lon

    min_lon = lon_center - delta_lon
    max_lon = lon_center + delta_lon
    min_lat = lat_center - delta_lat
    max_lat = lat_center + delta_lat

    coords = [
        [min_lon, min_lat],
        [min_lon, max_lat],
        [max_lon, max_lat],
        [max_lon, min_lat],
        [min_lon, min_lat],
    ]
    aoi = ee.Geometry.Polygon(coords)
    return aoi


def download_srtm(aoi, out_tif):
    """Exporta el MDE SRTM desde GEE a GeoTIFF local."""
    dem = get_srtm_image().clip(aoi)

    # Resolución nativa de SRTM: ~30 m
    geemap.ee_export_image(
        dem,
        filename=out_tif,
        scale=30,
        region=aoi,
        file_per_band=False,
    )


def reproject_to_9377(src_tif, dst_tif):
    """Reproyecta el ráster desde WGS84 a MAGNA-SIRGAS Origen Nacional."""
    dem = rxr.open_rasterio(src_tif, masked=True)
    dem = dem.squeeze(drop=True)

    # Asegurarse de que tiene CRS
    if dem.rio.crs is None:
        dem = dem.rio.write_crs(SRC_CRS, inplace=False)

    dem_9377 = dem.rio.reproject(TARGET_CRS)
    dem_9377.rio.to_raster(dst_tif)
    return dst_tif


def clip_to_volcano_bbox(src_tif, dst_tif):
    """
    Recorta el ráster al edificio volcánico usando un bounding box
    que esté contenido dentro de los bounds reales del MDE reproyectado.
    """
    dem = rxr.open_rasterio(src_tif, masked=True).squeeze(drop=True)

    # Bounds reales en EPSG:9377 (tomados de rio info)
    minx, miny, maxx, maxy = dem.rio.bounds()
    print("Bounds EPSG:9377:", minx, miny, maxx, maxy)

    # Definimos un recorte central (ajusta factores si quieres más zoom)
    # Aquí tomamos el 60% central del raster
    xmin = minx + 0.2 * (maxx - minx)
    xmax = maxx - 0.2 * (maxx - minx)
    ymin = miny + 0.2 * (maxy - miny)
    ymax = maxy - 0.2 * (maxy - miny)

    print("Usando bounding box:", xmin, ymin, xmax, ymax)

    dem_clip = dem.rio.clip_box(minx=xmin, miny=ymin, maxx=xmax, maxy=ymax)
    dem_clip.rio.to_raster(dst_tif)
    return dst_tif


def compute_hillshade(dem_tif, out_tif, azimuth=315, altitude=45):
    """Genera un hillshade a partir de un MDE reproyectado y recortado."""
    dem = rxr.open_rasterio(dem_tif, masked=True).squeeze(drop=True)

    data = dem.values
    ls = LightSource(azdeg=azimuth, altdeg=altitude)
    hs = ls.hillshade(data, vert_exag=1, dx=1, dy=1)

    hs_da = xr.DataArray(
        hs,
        coords=dem.coords,
        dims=dem.dims,
        name="hillshade",
    )
    hs_da = hs_da.rio.write_crs(dem.rio.crs)
    hs_da.rio.to_raster(out_tif)
    return out_tif


def plot_maps(dem_tif, hs_tif, figdir):
    """Genera PNGs de MDE y hillshade."""
    dem = rxr.open_rasterio(dem_tif, masked=True).squeeze(drop=True)
    hs = rxr.open_rasterio(hs_tif, masked=True).squeeze(drop=True)

    # MDE
    fig, ax = plt.subplots(figsize=(6, 6))
    dem.plot(ax=ax, cmap="terrain")
    ax.set_title("MDE Nevado del Ruiz (EPSG:9377, recorte volcánico)")
    plt.tight_layout()
    mde_png = os.path.join(figdir, "mde_nevado_9377_clip.png")
    plt.savefig(mde_png, dpi=300)
    plt.close(fig)

    # Hillshade
    fig, ax = plt.subplots(figsize=(6, 6))
    hs.plot(ax=ax, cmap="Greys", add_colorbar=False)
    ax.set_title("Hillshade Nevado del Ruiz (EPSG:9377, recorte volcánico)")
    plt.tight_layout()
    hs_png = os.path.join(figdir, "hillshade_nevado_9377_clip.png")
    plt.savefig(hs_png, dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------
# 3. Flujo principal
# --------------------------------------------------------------------

def main():
    init_ee()
    aoi = get_aoi_square_meters()

    if not os.path.exists(SRTM_TIF_WGS84):
        print("Descargando SRTM desde GEE...")
        download_srtm(aoi, SRTM_TIF_WGS84)
    else:
        print("SRTM ya descargado.")

    if not os.path.exists(SRTM_TIF_9377):
        print("Reproyectando a EPSG:9377...")
        reproject_to_9377(SRTM_TIF_WGS84, SRTM_TIF_9377)
    else:
        print("MDE reproyectado ya existe.")

    if not os.path.exists(SRTM_TIF_CLIP):
        print("Recortando al edificio volcánico (bounding box)...")
        clip_to_volcano_bbox(SRTM_TIF_9377, SRTM_TIF_CLIP)
    else:
        print("MDE recortado ya existe.")

    if not os.path.exists(HILLSHADE_TIF):
        print("Generando hillshade...")
        compute_hillshade(SRTM_TIF_CLIP, HILLSHADE_TIF)
    else:
        print("Hillshade ya existe.")

    print("Generando mapas PNG...")
    plot_maps(SRTM_TIF_CLIP, HILLSHADE_TIF, FIGDIR)
    print("Flujo de trabajo completado.")


if __name__ == "__main__":
    main()
    