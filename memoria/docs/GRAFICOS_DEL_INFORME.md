# Inventario de figuras

El [inventario](../datos/graficos/inventario_figuras.json) mantiene la numeración de la memoria y el origen de cada lámina. Los gráficos regenerables se exportan a SVG, PDF y PNG. Las láminas de referencia se incluyen en el formato utilizado por Word.

El comando `python -m memoria.src.graficos_informe` exporta 63 figuras con el material distribuido. Con `--tasas-costeras RUTA.csv`, la Figura 26 añade las tasas de MIS 5e de Jara-Muñoz et al. (2015). El CSV autorizado debe contener `mis_asignado`, `latitud_wgs84`, `tasa_alzamiento_m_ka` y `error_tasa_alzamiento_m_ka`.

Las Figuras 1, 2, 3, 12, 14, 17, 24, 29 y 51 se incorporan con `--figuras-locales DIRECTORIO` cuando se dispone de sus láminas autorizadas. Usa nombres como `Figura_03.png`.

La Figura 53 representa B y las intersecciones Pₜ sobre los perfiles fluviales. El Anexo F genera las Figuras 56–73 a partir de los mismos nodos y ajustes usados para calcular R², RMSE y pendientes de la Tabla 30. La numeración 23 y 31 corresponde respectivamente al perfil de Rahue y al diagnóstico de concavidad de la memoria de entrega.
