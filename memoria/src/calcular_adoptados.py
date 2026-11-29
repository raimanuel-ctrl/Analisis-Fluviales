"""Recalcula los tiempos, tasas de tramo y transferencias del catálogo adoptado."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import analisis as a


def limites_k(calibration, donor, mis):
    values = calibration.loc[calibration.rid.eq(donor) & calibration.mis.eq(mis)]
    k = values.K_G_m02_anio
    age, err = values.edad_mis_ka, values.error_edad_ka
    return (k * age / (age + err)).min(), (k * age / (age - err)).max()


def limites_tiempo(row, calibration, border):
    donor = 9 if row.rid == 6 else row.rid_donante
    lo, hi = limites_k(calibration, donor, row.mis)
    chi = row.chi_kp_m
    origin = row.chi_origen_m
    if row.rid != 6:
        return float(a.tiempo(chi, origin, hi)), float(a.tiempo(chi, origin, lo))
    local = calibration.loc[calibration.rid.eq(6)]
    lower_reach = (local.chi_pt_m.clip(upper=border) - local.chi_b_m).clip(lower=0)
    upper_reach = (local.chi_pt_m - local.chi_b_m.clip(lower=border)).clip(lower=0)
    candidates = []
    for upper in (lo, row.K_G_superior_m02_anio, hi):
        for age_delta in (-5, 0, 5):
            remaining = (local.edad_mis_ka + age_delta) * 1000 - upper_reach / (upper * a.FACTOR)
            if (remaining <= 0).any() or (lower_reach <= 0).any():
                continue
            k_lower = lower_reach / (a.FACTOR * remaining)
            for lower in (*k_lower, k_lower.mean()):
                candidates.append(float(a.tiempo(chi, origin, lower, upper, border)))
    return min(candidates), max(candidates)


def tiempos():
    result = a.tiempos_finales()
    cal = a.leer('calibraciones_k_por_pt.csv').drop_duplicates(['rid', 'mis', 'id_pt'])
    border = a.leer('reloca_fronteras.csv').query("frontera == 'C2'").chi_m.iat[0]
    limits = [limites_tiempo(row, cal, border) for row in result.itertuples()]
    result['tau_G_min_sens_ka'], result['tau_G_max_sens_ka'] = np.asarray(limits).T
    result['U_G_min_sens_mm_anio'] = result.desnivel_m / result.tau_G_max_sens_ka
    result['U_G_max_sens_mm_anio'] = result.desnivel_m / result.tau_G_min_sens_ka
    return result


def transferencias(result=None):
    result = tiempos() if result is None else result
    target = result.loc[result.mis.eq('5e') & result.rid.ne(6)]
    external = a.leer('Referencias_Grant.csv')
    rows = []
    for river in target.itertuples():
        delta = river.chi_kp_m - river.chi_origen_m
        for ref in external.itertuples():
            nominal, early, late = [float(a.tiempo(delta, 0, k)) for k in (ref.K, ref.K_max, ref.K_min)]
            rows.append(dict(
                rid=river.rid, estado_kp=river.estado_kp, referencia=ref.referencia, id_referencia=ref.id,
                K=ref.K, tau_ka=nominal, tau_min_ka=early, tau_max_ka=late,
                U_KP_mm_anio=river.desnivel_m/nominal, U_min=river.desnivel_m/late, U_max=river.desnivel_m/early,
                latitud_sur=river.latitud_sur, uso_principal=river.rid >= 9,
            ))
    return pd.DataFrame(rows)


def verificar():
    reference = a.leer('Tiempos_y_alzamiento_adoptados.csv')
    computed = tiempos()
    numeric = ['chi_kp_m', 'z_kp_m', 'chi_origen_m', 'z_origen_m', 'tau_G_ka', 'tau_P_ka', 'desnivel_m',
               'U_G_mm_anio', 'U_P_mm_anio', 'tau_G_min_sens_ka', 'tau_G_max_sens_ka',
               'U_G_min_sens_mm_anio', 'U_G_max_sens_mm_anio']
    np.testing.assert_allclose(computed[numeric], reference[numeric], rtol=1e-10, atol=1e-7)
    c2 = a.calibrar_reloca().query("frontera == 'C2'").set_index('mis_donante')
    for row in computed.query('rid == 6').itertuples():
        np.testing.assert_allclose(c2.loc[row.mis, 'tau_kp_ka'], row.tau_G_ka, rtol=1e-10)
    cal = a.leer('calibraciones_k_por_pt.csv')
    np.testing.assert_allclose(
        a.tiempo(cal.chi_pt_m, cal.chi_b_m, 1) / cal.K_G_m02_anio, cal.edad_mis_ka, atol=1e-8,
    )
    np.testing.assert_allclose(cal.U_terraza_mm_anio / (1000 * cal.ksn_B_PT_m08), cal.K_P_m02_anio, rtol=1e-10)
    means = a.calibraciones_centrales().set_index(['rid', 'mis'])
    for row in computed.query('rid != 6').itertuples():
        expected = means.loc[row.rid_donante, row.mis]
        np.testing.assert_allclose(
            [row.K_G_inferior_m02_anio, row.K_P_inferior_m02_anio],
            [expected.K_G_m02_anio, expected.K_P_m02_anio], rtol=1e-10,
        )
    rows = computed.query("mis == '5e'").set_index('rid')
    assert round(rows.loc[5, 'tau_G_ka'], 2) == 98.14
    assert round(rows.loc[5, 'U_G_mm_anio'], 3) == 0.499
    assert round(rows.loc[10, 'tau_G_ka'], 2) == 706.58
    return {'escenarios': len(computed), 'calibraciones': len(a.calibraciones_centrales()),
            'pt_fisicos': int(a.calibraciones_centrales().n_pt_fisicos.sum()),
            'Pinotalca_ka': rows.loc[5, 'tau_G_ka'], 'Pinotalca_U_mm_anio': rows.loc[5, 'U_G_mm_anio'],
            'Curanipe_ka': rows.loc[10, 'tau_G_ka']}


def exportar(out):
    out.mkdir(parents=True, exist_ok=True)
    result = tiempos()
    for name, table in {
        'Tiempos_y_alzamiento_adoptados': result,
        'Alzamiento_transferencias_Grant': transferencias(result),
        'Resumen_sur': a.resumen_sur(result),
        'Calibracion_Reloca': a.calibrar_reloca(),
    }.items():
        table.to_csv(out / f'{name}.csv', index=False, lineterminator='\n')
    return verificar()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--salida', type=Path, default=a.BASE / 'resultados')
    args = parser.parse_args()
    print(json.dumps(exportar(args.salida), ensure_ascii=False, indent=2))
