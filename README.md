# Operaciones ráster - Piso térmico nival PNN Los Nevados

Este repositorio contiene la evaluación de programación SIG para la **caracterización del piso térmico nival en el Parque Nacional Natural Los Nevados (Volcán Nevado del Ruiz)**.

## Contenido

- `analisis.py`: flujo principal en Python (GEE + rioxarray) para:
  - Descargar SRTM (USGS/SRTMGL1_003) desde Google Earth Engine.
  - Reproyectar a MAGNA-SIRGAS Origen Nacional (EPSG:9377).
  - Recortar el edificio volcánico y generar el hillshade.
- `analisis.R`: geoprocesamiento local con **terra** (reproyección, clip y hillshade).
- `analisis.jl`: reproyección y clip con **ArchGDAL.jl** y cálculo de hillshade en Julia.
- `analisis.qmd`: documento analítico en Quarto (HTML/PDF) con código comentado y reflexión teórica.
- Carpeta `data/`: ráster intermedios (MDE reproyectado y hillshade recortado).
- Carpeta `figs/`: figuras PNG incluidas en el documento Quarto.
- Carpeta `renders/`: versiones finales `analisis.html` y `analisis.pdf`.

## Reproducir

1. Crear y activar el entorno de trabajo (Python con `earthengine-api`, `geemap`, `rioxarray`, etc.).
2. Ejecutar:

   ```bash
   python3 analisis.py
   ```

3. Renderizar el documento Quarto:

   ```bash
   quarto render analisis.qmd --output-dir renders
   ```

## Autores

- Valentina Ramírez
- Jesús Flores
- Santiago Gallego
- Viviana Peña
