import json

import numpy as np
import pandas as pd

from memoria.src import analisis as a
from memoria.src import calcular_adoptados as r
from memoria.src import comparar_quiebres as q


def test_tiempos_y_alzamiento():
    report = r.verificar()
    assert report['escenarios'] == 27
    assert report['calibraciones'] == 8
    assert report['pt_fisicos'] == 18
    south = a.resumen_sur().query("mis == '5e' and metodo == 'G'").iloc[0]
    assert south.n == 6
    assert round(south.promedio_ka, 2) == 775.75


def test_pinotalca_y_curanilahue():
    origin = a.leer('origenes_temporales.csv').set_index('rid')
    assert round(origin.loc[5, 's_origen_m'], 2) == 4042.53
    assert origin.loc[5, 's_origen_m'] == origin.loc[5, 'corte_ajuste_s_min_m']
    area = a.leer('catalogo_rios.csv').set_index('rid').loc[9, 'area_maxima_perfil_km2']
    assert round(area, 2) == 119.19


def test_transferencias():
    transferred = r.transferencias()
    assert set(transferred.id_referencia) == {'Curepto_CT3', 'RS3_Rapel'}
    assert 6 not in set(transferred.rid)
    assert (transferred.tau_min_ka <= transferred.tau_ka).all()
    assert (transferred.tau_ka <= transferred.tau_max_ka).all()
    assert (transferred.U_min <= transferred.U_KP_mm_anio).all()
    assert (transferred.U_KP_mm_anio <= transferred.U_max).all()
    means = transferred.loc[transferred.rid.isin(a.SOUTH)].groupby('id_referencia').U_KP_mm_anio.mean()
    assert round(means.loc['Curepto_CT3'], 3) == .070
    assert round(means.loc['RS3_Rapel'], 3) == .160


def test_ajustes_sobre_nodos_exactos():
    items = q.cargar_modelos()
    assert len(items) == 18
    assert all(model['n_nodos'] == 1660 for model in items[15]['models'])
    assert all(item['models'][2]['R2'] > .98 for item in items.values())
    for item in items.values():
        for model in item['models']:
            assert model['n_nodos'] == len(item['q'])
            assert sum(model['nodos_por_tramo']) == len(item['q'])
            assert min(model['longitud_por_tramo_m']) >= 1000 - 1e-5
    met = q.coordenadas_metricas(items).set_index('rid')
    chosen = met.dropna(subset=['M_chi_inf'])
    assert len(chosen) == 16
    assert (chosen.M_chi_inf > chosen.M_chi_sup).all()
    assert np.isnan(met.loc[7, 'x_utm_m'])
    assert np.isnan(met.loc[14, 'M_chi_inf'])
    pos, ages, _ = q.calculate(items)
    assert len(pos) == 108
    case = ages.query("rid == 5 and mis == '5e' and metodo == 'K_G' and n_quiebres == 3 and comparable")
    assert round(case.tau_ka.iat[0], 2) == 98.14


def test_buscador_en_perfil_sintetico():
    s = np.linspace(0, 8000, 241)
    chi = .33 * s
    z = 11 + .19 * chi - .13 * np.maximum(chi - 1023, 0)
    fits = q.fit_models(chi, z, s, rid=5, n_random=3)
    np.testing.assert_allclose(fits[0]['quiebres_chi_m'][0], 1023, atol=1e-3)
    assert fits[0]['R2'] > .9999999


def test_tablas_y_cuadernos_coinciden():
    root = a.BASE / 'tablas_memoria'
    table_index = json.loads((root / 'indice.json').read_text(encoding='utf8'))
    assert [ent['numero'] for ent in table_index] == list(range(1, 31))
    assert {p.name for p in root.glob('*.csv')} == {ent['archivo'] for ent in table_index}
    table6 = pd.read_csv(root / 'Tabla_06.csv', sep=';')
    for row in table6.itertuples(index=False):
        for filename in row[0].split(' y '):
            path = a.BASE / ('notebooks' if filename.endswith('.ipynb') else '') / filename
            assert path.is_file(), path
    for notebook in (a.BASE / 'notebooks').glob('*.ipynb'):
        doc = json.loads(notebook.read_text(encoding='utf8'))
        for cell in doc['cells']:
            if cell['cell_type'] == 'code':
                assert cell['outputs'] == []
                compile(''.join(cell['source']), notebook.name, 'exec')
    private_cols = {'x_pt_m', 'y_pt_m', 'id_medicion_original'}
    assert set(a.leer('calibraciones_k_por_pt.csv')).isdisjoint(private_cols)
    generic = a.leer('referencias_mis.csv')
    assert len(generic) == 8 and set(generic.ubicacion) == {'No distribuida'}
