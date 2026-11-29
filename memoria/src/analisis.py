"""Reproduce the final thesis calculations from the distributed derived inputs.

No DEM routing, spatial terrace matching or automatic KP acceptance is performed.
"""
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / 'datos'
THETA, A0_M2 = 0.40, 1_000_000.0
FACTOR = A0_M2 ** THETA
SOUTH = [10, 12, 13, 15, 16, 18]


def leer(nombre):
    return pd.read_csv(DATA / nombre, float_precision='round_trip')


def perfil(rid):
    return pd.read_csv(DATA / 'perfiles' / f'R{int(rid):02d}_perfil.csv', float_precision='round_trip')


def calibraciones_centrales():
    """Count distinct physical PTs once; average K before computing time."""
    cal = leer('calibraciones_k_por_pt.csv')
    physical = cal.drop_duplicates(['rid', 'mis', 'id_pt'])
    return physical.groupby(['rid', 'mis'], as_index=False).agg(
        K_G_m02_anio=('K_G_m02_anio', 'mean'),
        K_P_m02_anio=('K_P_m02_anio', 'mean'),
        n_pt_fisicos=('id_pt', 'nunique'))


def tiempo(chi, origen, k_inferior, k_superior=None, frontera=None):
    """ka; chi and origin in the same exported profile coordinate system."""
    values = np.asarray(chi, dtype=float)
    if not np.isfinite(k_inferior) or k_inferior <= 0:
        raise ValueError('K inferior debe ser positivo y finito.')
    if k_superior is None or not np.isfinite(k_superior):
        return (values - origen) / (k_inferior * FACTOR * 1000)
    if k_superior <= 0 or frontera is None or not np.isfinite(frontera):
        raise ValueError('El modelo compuesto requiere K superior positivo y frontera finita.')
    def primitive(x):
        return (np.minimum(x, frontera) / k_inferior + np.maximum(x - frontera, 0) / k_superior) / (FACTOR * 1000)
    return primitive(values) - primitive(origen)


def tiempos_finales():
    """Recompute saved choices, with C2 only for Reloca."""
    reference = leer('Tiempos_y_alzamiento_adoptados.csv')
    origins = leer('origenes_temporales.csv').set_index('rid')
    catalog = leer('catalogo_kp.csv').set_index('rid')
    t = reference.drop(columns=['tau_G_ka', 'tau_P_ka', 'desnivel_m', 'U_G_mm_anio', 'U_P_mm_anio']).copy()
    for col in ['chi_origen_m', 'z_origen_m']:
        t[col] = t.rid.map(origins[col])
    t['chi_kp_m'] = t.rid.map(catalog.chi_m)
    t['z_kp_m'] = t.rid.map(catalog.z_m)
    border = float(leer('reloca_fronteras.csv').query("frontera == 'C2'").chi_m.iloc[0])
    t['desnivel_m'] = t.z_kp_m - t.z_origen_m
    for method in ['G', 'P']:
        t[f'tau_{method}_ka'] = [float(tiempo(r.chi_kp_m, r.chi_origen_m,
            getattr(r, f'K_{method}_inferior_m02_anio'), getattr(r, f'K_{method}_superior_m02_anio'),
            border if r.rid == 6 else None)) for r in t.itertuples()]
        t[f'U_{method}_mm_anio'] = t.desnivel_m / t[f'tau_{method}_ka']
    return t


def alzamiento_tramo(t=None):
    """Conditional mean-uplift upper bounds; metres/ka = millimetres/year."""
    t = tiempos_finales() if t is None else t
    output = []
    for r in t.itertuples():
        for method in ['G', 'P']:
            tau = getattr(r, f'tau_{method}_ka')
            output.append(dict(rid=r.rid, id_kp=r.id_kp, mis=r.mis, metodo=method,
                estado_kp=r.estado_kp, latitud_sur=r.latitud_sur,
                z_kp_m=r.z_kp_m, z_origen_m=r.z_origen_m,
                desnivel_m=r.z_kp_m-r.z_origen_m, tau_ka=tau,
                U_KP_mm_anio=(r.z_kp_m-r.z_origen_m)/tau))
    return pd.DataFrame(output)


def resumen_sur(t=None):
    t = tiempos_finales() if t is None else t
    output = []
    for mis in ['5c', '5e']:
        for method in ['G', 'P']:
            a = t[t.rid.isin(SOUTH) & t.mis.eq(mis)][f'tau_{method}_ka']
            output.append(dict(mis=mis, metodo=method, n=len(a), minimo_ka=a.min(),
                maximo_ka=a.max(), promedio_ka=a.mean(), mediana_ka=a.median()))
    return pd.DataFrame(output)


def calibrar_reloca():
    """Recompute the individual positive C1-C4 lower-domain K values and residuals."""
    cal = leer('calibraciones_k_por_pt.csv').query('rid == 6').drop_duplicates('id_pt')
    means = calibraciones_centrales().query('rid == 9').set_index('mis')
    kp = leer('catalogo_kp.csv').query('rid == 6').iloc[0]
    origin = leer('origenes_temporales.csv').query('rid == 6').chi_origen_m.iloc[0]
    output = []
    for c in leer('reloca_fronteras.csv').itertuples():
        for mis in ['5c', '5e']:
            upper = means.loc[mis, 'K_G_m02_anio']
            ks = []
            for p in cal.itertuples():
                lower_delta = max(min(p.chi_pt_m, c.chi_m)-p.chi_b_m, 0.0)
                upper_delta = max(p.chi_pt_m-max(p.chi_b_m, c.chi_m), 0.0)
                remaining = p.edad_mis_ka*1000 - upper_delta/(upper*FACTOR)
                ks.append(lower_delta/(FACTOR*remaining) if remaining > 0 and lower_delta > 0 else np.nan)
            valid = bool(np.isfinite(ks).all() and np.all(np.asarray(ks) > 0))
            lower = float(np.mean(ks)) if valid else np.nan
            residuals = [float(tiempo(p.chi_pt_m, p.chi_b_m, lower, upper, c.chi_m))-p.edad_mis_ka for p in cal.itertuples()] if valid else []
            output.append(dict(frontera=c.frontera, mis_donante=mis, admisible=valid,
                K_inferior_m02_anio=lower, K_superior_m02_anio=upper,
                tau_kp_ka=float(tiempo(kp.chi_m, origin, lower, upper, c.chi_m)) if valid else np.nan,
                RMSE_geometrico_ka=float(np.sqrt(np.mean(np.square(residuals)))) if valid else np.nan))
    return pd.DataFrame(output)
