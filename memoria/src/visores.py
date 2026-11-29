"""Genera dos visores de consulta con perfiles, ajustes y catálogos vigentes."""

import argparse
from contextlib import nullcontext
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
import rasterio
from rasterio.enums import Resampling

from . import analisis as analysis
from . import comparar_quiebres as comparison

COLORS = ("#4e9baf", "#177862", "#104e76")


def selector(fig, identifiers, title):
    steps = []
    for identifier in dict.fromkeys(identifiers):
        steps.append(dict(label=identifier, method="update",
                          args=[{"visible": [p == identifier for p in identifiers]},
                                {"title": f"{title} · {identifier}"}]))
    first = identifiers[0]
    for trace, identifier in zip(fig.data, identifiers):
        trace.visible = identifier == first
    fig.update_layout(template="plotly_white", title=f"{title} · {first}",
                      updatemenus=[dict(buttons=steps, direction="down", x=0, y=1.18)],
                      margin={"t": 125, "b": 35, "r": 25})


def explorador():
    fig = go.Figure()
    identifiers = []
    adopted = analysis.leer("catalogo_kp.csv").set_index("rid")
    for rid, item in comparison.cargar_modelos().items():
        name = f"R{rid:02d} {item['river']}"
        profile, selected = item["raw"], item["q"]
        fig.add_trace(go.Scatter(x=profile.chi_m, y=profile.elevacion_m, mode="lines",
                                 name="DEM", line={"color": "#889ba4", "width": 1.4}))
        identifiers.append(name)
        cut = selected.chi_m.iat[0]
        fig.add_trace(go.Scatter(x=[cut, cut], y=[profile.elevacion_m.min(), profile.elevacion_m.max()],
                                 mode="lines", name="Inicio del ajuste", line={"dash": "dot", "color": "#888"}))
        identifiers.append(name)
        for model, color in zip(item["models"], COLORS):
            x = np.linspace(cut, selected.chi_m.iat[-1], 600)
            q = model["n_quiebres"]
            metric = f"R² {model['R2']:.3f} · RMSE {model['RMSE_m']:.2f} m".replace(".", ",")
            n = "quiebre" if q == 1 else "quiebres"
            fig.add_trace(go.Scatter(x=x, y=comparison.prediction(x, model), mode="lines",
                                     name=f"{q} {n} · {metric}", line={"color": color, "dash": "dash"}))
            identifiers.append(name)
        if rid in adopted.index:
            point = adopted.loc[rid]
            potential = point.estado_kp == "potencial"
            fig.add_trace(go.Scatter(x=[point.chi_m], y=[point.z_m], mode="markers",
                                     name=f"KP {point.estado_kp}",
                                     marker={"symbol": "star-open" if potential else "star",
                                             "size": 14, "color": "#a4514e" if potential else "#187d65"}))
            identifiers.append(name)
    selector(fig, identifiers, "Perfiles χ y ajustes continuos")
    fig.update_layout(xaxis_title="χ (m)", yaxis_title="Elevación del DEM (m)")
    return fig


def entorno_dem(source, x, y):
    requested = source.window(x - 1400, y - 1400, x + 1400, y + 1400)
    window = requested.round_offsets().round_lengths()
    cols = rows = 105
    z = source.read(1, window=window, out_shape=(rows, cols), masked=True,
                    boundless=True, resampling=Resampling.average)
    transform = source.window_transform(window)
    east = transform.c + (np.arange(cols) + .5) * transform.a * window.width / cols
    north = transform.f + (np.arange(rows) + .5) * transform.e * window.height / rows
    return east, north, z.filled(np.nan)


def posiciones_b(dem=None):
    cal = analysis.leer("calibraciones_k_por_pt.csv").drop_duplicates(["rid", "mis"])
    catalog = analysis.leer("catalogo_kp.csv").set_index("rid")
    fig = go.Figure()
    identifiers = []
    with (rasterio.open(dem) if dem else nullcontext()) as raster:
        if raster and raster.crs.to_epsg() != 32718:
            raise ValueError("El DEM debe estar en WGS 84 / UTM 18S (EPSG:32718).")
        for row in cal.itertuples():
            identifier = f"R{row.rid:02d} {row.rio} · MIS {row.mis}"
            if raster:
                east, north, z = entorno_dem(raster, row.x_b_m, row.y_b_m)
                fig.add_trace(go.Surface(x=east, y=north, z=z, colorscale="Earth",
                                         showscale=False, opacity=.88, name="TanDEM-X"))
                identifiers.append(identifier)
            profile = analysis.perfil(row.rid)
            fig.add_trace(go.Scatter3d(x=profile.x_utm, y=profile.y_utm, z=profile.elevacion_m,
                                       mode="lines", line={"color": "#205f92", "width": 4}, name="Cauce"))
            identifiers.append(identifier)
            fig.add_trace(go.Scatter3d(x=[row.x_b_m], y=[row.y_b_m], z=[row.z_b_m],
                                       mode="markers", marker={"size": 6, "color": "#187d65"}, name="Punto B"))
            identifiers.append(identifier)
            if row.rid in catalog.index:
                kp = catalog.loc[row.rid]
                fig.add_trace(go.Scatter3d(x=[kp.x_utm_m], y=[kp.y_utm_m], z=[kp.z_m],
                                           mode="markers", marker={"size": 5, "color": "#a4514e"},
                                           name=f"KP {kp.estado_kp}"))
                identifiers.append(identifier)
    selector(fig, identifiers, "Puntos B sobre el cauce")
    fig.update_layout(scene={"xaxis_title": "Este UTM (m)", "yaxis_title": "Norte UTM (m)",
                             "zaxis_title": "Elevación del DEM (m)", "aspectmode": "data"})
    return fig


def exportar(output, dem=None):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for name, fig in [("Explorador_KP", explorador()), ("Visor_B_3D", posiciones_b(dem))]:
        fig.write_html(output / f"{name}.html", include_plotlyjs=True, full_html=True,
                       config={"responsive": True, "displaylogo": False}, div_id=name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--salida", type=Path, default=analysis.BASE / "resultados/visores")
    parser.add_argument("--dem", type=Path, help="Recorte TanDEM-X de 12 m descargado con Git LFS")
    args = parser.parse_args()
    exportar(args.salida, args.dem)
