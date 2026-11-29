# Datos espaciales

- `dem/TDM_cut_UTM18.tif` contiene el recorte TanDEM-X de 12 m en EPSG:32718. Se distribuye con Git LFS. La referencia vertical del recorte está pendiente de confirmación.
- `outlets/rios_outlets.shp` contiene las 18 líneas de cauce principal. `outlets/outlets_20261005.csv` registra los puntos de cierre originales.
- `geology/Geologia_unidades.shp` contiene 464 polígonos de las cartas publicadas de Jorquera et al. (2023) y Gajardo (1981). Véanse los créditos, alcances y estilos en ese directorio. Cargue el conjunto de archivos auxiliares con el SHP.

`data_manifest_20261012.json` registra los tamaños y sumas SHA-256 de la distribución espacial. El manifiesto conserva el nombre histórico y registra la actualización cartográfica del 29 de noviembre de 2026. La reproducción numérica parte de los perfiles derivados en [memoria/datos](../memoria/datos/README.md).
