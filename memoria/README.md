# Reproducción de la memoria FCFM

La reproducción parte de los 18 perfiles de cauce derivados del TanDEM-X. Para la extracción topográfica original, la memoria identifica TopoAnalysis y la procedencia del DEM. La reconstrucción del drenaje desde el ráster queda fuera de este paquete.

## Ejecutar desde la raíz del repositorio

```sh
python -m pip install -r memoria/requirements.txt
python -m memoria.src.comparar_quiebres
python -m memoria.src.calcular_adoptados
python -m memoria.src.graficos_informe
python -m pytest memoria/tests
```

Los productos calculados se guardan en `memoria/resultados/`. Para volver a buscar las posiciones de uno a tres quiebres, agrega `--reajustar` a `comparar_quiebres`. La ejecución convencional verifica los modelos guardados sobre el vector exacto de cada ajuste y vuelve a calcular sus métricas y los tiempos.

## Cuadernos de la Tabla 6

| Cuaderno | Función |
| --- | --- |
| [01_perfiles_y_quiebres.ipynb](notebooks/01_perfiles_y_quiebres.ipynb) | Controla los perfiles y compara uno, dos y tres quiebres. |
| [02_calibracion_y_tiempos.ipynb](notebooks/02_calibracion_y_tiempos.ipynb) | Comprueba las calibraciones, C2 en Reloca, los tiempos, el alzamiento y las transferencias. |
| [03_tablas_y_figuras.ipynb](notebooks/03_tablas_y_figuras.ipynb) | Consulta los CSV numerados y exporta las figuras. |
| [04_visores.ipynb](notebooks/04_visores.ipynb) | Crea los HTML de consulta del catálogo, los ajustes y los puntos B. |

## Alcance

El ajuste continuo se realiza en χ por mínimos cuadrados, con intercepto libre y con el número de quiebres fijado en cada ensayo. Cada tramo conserva al menos 20 nodos y 1 km longitudinal. Se usa θ = 0,40 y A₀ = 10⁶ m². La referencia geomorfológica permite comparar candidatos y el catálogo registra la selección revisada. Buchupureo conserva el KP manual potencial. Chovellén y Colmuyado también se conservan como potenciales. Huenchullamí tiene un KP reconocido sin K adoptado. Los resultados de Chanco quedan como exploratorios.

La calibración de K se realiza entre B y Pₜ. El tiempo hasta el KP parte del origen del tramo c. Los 27 escenarios conservan la calibración por MIS y el dominio compuesto C2 de Reloca. Curepto y RS-3 se transfieren a los mismos perfiles con fines de comparación. RS-3 se trata como referencia exploratoria. Curanilahue utiliza la cuenca completa, de 119,19 km².

[MANIFEST_SHA256.json](MANIFEST_SHA256.json) registra los archivos de la reproducción. [VERIFICACION.json](VERIFICACION.json) documenta las pruebas y los valores de control. Las [30 tablas en CSV](tablas_memoria/README.md) reproducen los valores y las filas del Word.

## Figuras y visores

El inventario asocia los números 1–73 con el origen de cada figura. El módulo exporta 63 figuras con los archivos distribuidos. Los mapas, la lámina reproducida de Jara-Muñoz et al. (2015) y la Figura 26 completa necesitan los insumos locales descritos en [el catálogo de figuras](docs/GRAFICOS_DEL_INFORME.md).

```sh
python -m memoria.src.visores --dem data/dem/TDM_cut_UTM18.tif
```

Descarga el DEM con Git LFS antes de ese comando. Con el argumento `--dem` omitido, el visor B reproduce el cauce en 3D y sus marcadores. Los HTML autocontenidos quedan en `memoria/resultados/visores/`.

Las asociaciones de terrazas se distribuyen por río y MIS. Los datos crudos de terceros y las capas inéditas se gestionan fuera del repositorio público.
