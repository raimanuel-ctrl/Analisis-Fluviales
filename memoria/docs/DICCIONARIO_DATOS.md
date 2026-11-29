# Convenciones de los datos

| Campo | Definición |
| --- | --- |
| `rid`, `id_rio` | Identificador de cauce R01–R18. |
| `distancia_m`, `chi_m`, `elevacion_m` | Coordenadas del perfil derivado en metros. |
| `corte_ajuste_s_min_m` | Distancia longitudinal del límite inferior del ajuste, con tolerancia de 10⁻⁶ m al seleccionar nodos. |
| `s_origen_m`, `chi_origen_m`, `z_origen_m` | Distancia, χ y elevación del origen temporal c. |
| `id_pt` | Identificador de una intersección física de la cota del marcador con el cauce. |
| `K_G`, `K_P` | Erodabilidad de propagación y de pendiente en m⁰·²/año. |
| `tau_G_ka`, `tau_P_ka` | Tiempos modelados a partir de c, en ka. |
| `U_G_mm_anio` | Tasa de tramo con K de propagación, en mm/año. |
| `R2`, `RMSE_m` | Coeficiente de determinación y raíz del error cuadrático medio sobre el tramo ajustado. |
| `M_chi_inf`, `M_chi_sup` | Pendientes del ajuste inmediatamente aguas abajo y aguas arriba del quiebre elegido. |

Las coordenadas planas de los cauces y KP están en WGS 84 / UTM 18S (EPSG:32718).
