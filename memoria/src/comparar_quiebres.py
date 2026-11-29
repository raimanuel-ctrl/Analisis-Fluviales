"""Compare 1, 2 and 3 continuous breakpoints without changing final thesis inputs.

Adaptation of the supplied search routines: a free intercept is added and each
segment must span >= 1 km and contain >= 20 nodes. The number of breaks is
prescribed, not selected by an F test. Multiple-start search is not a proof of
the global optimum for two or three breaks. All observed nodes are retained.
"""
from pathlib import Path
import argparse
import json
import time
import numpy as np
import pandas as pd

from . import piecewise_origin_ftest as original
from . import analisis as a

BASE = Path(__file__).resolve().parents[1]
MIN_POINTS, MIN_LENGTH, SEED = 20, 1000.0, 20261110
CUT_TOLERANCE_M = 1e-6


def design(x,t):
    # The original received file is preserved verbatim. Only the imported
    # namespace is adapted; the search then profiles a free constant too.
    return np.column_stack([np.ones(len(x)),x,original._hinge_cols(x,t)])


class FreeProblem(original._Problem):
    matrix = staticmethod(design)
    def __init__(self,x,y,s,min_length=MIN_LENGTH,min_points=MIN_POINTS):
        super().__init__(np.asarray(x),np.asarray(y),np.ones(len(x)),min_points,20000)
        self.s=np.asarray(s)[self.order]
        self.min_length=float(min_length)

    def feasible(self,t):
        if not super().feasible(t):return False
        edges=np.r_[self.s[0],np.interp(t,self.x,self.s),self.s[-1]]
        return bool(np.all(np.diff(edges)>=self.min_length-1e-7))

    def admissible(self,left,right):
        iv=super().admissible(left,right)
        if iv is None:return None
        lo,hi=iv
        sl=self.s[0] if left is None else np.interp(left,self.x,self.s)
        sr=self.s[-1] if right is None else np.interp(right,self.x,self.s)
        if sr-sl<2*self.min_length-1e-7:return None
        lo=max(lo,float(np.interp(sl+self.min_length,self.s,self.x)))
        hi=min(hi,float(np.interp(sr-self.min_length,self.s,self.x)))
        return (lo,hi) if lo<hi else None

    def deep_refine(self,t,cur,max_rounds=8):
        return super().deep_refine(t,cur,max_rounds)


def fit_models(chi,y,s,rid,n_random=16):
    offset=float(chi[0]);span=float(chi[-1]-chi[0]);u=(chi-offset)/span
    problem=FreeProblem(u,y,s);rng=np.random.default_rng(SEED+rid)
    previous=np.empty(0);models=[]
    for n_breaks in [1,2,3]:
        started=time.monotonic()
        result=original._fit_n(problem,n_breaks+1,previous,rng,n_random,4,n_deep=3,dp=None)
        if result is None:raise ValueError(f'R{rid:02d}: {n_breaks} quiebres no admisibles')
        breaks,rss=result
        assert problem.feasible(breaks)
        beta,rss_direct=problem.solve(breaks)
        np.testing.assert_allclose(rss,rss_direct,rtol=1e-9,atol=1e-6)
        if models:assert rss<=models[-1]['rss_m2']+1e-5
        physical=breaks*span+offset
        counts=np.diff(np.r_[0,problem.count_le(breaks),len(y)])
        lengths=np.diff(np.r_[s[0],np.interp(physical,chi,s),s[-1]])
        assert counts.min()>=MIN_POINTS and lengths.min()>=MIN_LENGTH-1e-5
        models.append(dict(R2=coeficiente_determinacion(y, rss), n_quiebres=n_breaks,n_tramos=n_breaks+1,chi_offset_m=offset,
            chi_span_m=span,quiebres_u=breaks.tolist(),quiebres_chi_m=physical.tolist(),
            beta_normalizada=beta.tolist(),rss_m2=float(rss),RMSE_m=float(np.sqrt(rss/len(y))),
            n_nodos=len(y),nodos_por_tramo=counts.tolist(),longitud_por_tramo_m=lengths.tolist(),
            pendiente_por_tramo=(np.r_[beta[1],beta[1]+np.cumsum(beta[2:])]/span).tolist(),
            segundos=round(time.monotonic()-started,2)))
        previous=breaks
        print(f'R{rid:02d} · {n_breaks} quiebres · RMSE {np.sqrt(rss/len(y)):.3f} m · {time.monotonic()-started:.1f} s',flush=True)
    return models


def prediction(chi,model):
    u=(np.asarray(chi)-model['chi_offset_m'])/model['chi_span_m']
    return design(u,np.asarray(model['quiebres_u']))@np.asarray(model['beta_normalizada'])


def scenarios():
    t=a.tiempos_finales().copy();t['alcance_escenario']='Escenario final, cambiando solo el candidato'
    # Chanco has terrace K calibrations and a saved origin but no accepted KP.
    # Its times are an additional exploratory scenario, never a final KP age.
    origin=a.leer('origenes_temporales.csv').query('rid==7').iloc[0]
    extra=[]
    for v in a.calibraciones_centrales().query('rid==7').itertuples():
        extra.append(dict(rid=7,rio='Chanco',mis=v.mis,chi_origen_m=origin.chi_origen_m,
            K_G_inferior_m02_anio=v.K_G_m02_anio,K_P_inferior_m02_anio=v.K_P_m02_anio,
            K_G_superior_m02_anio=np.nan,K_P_superior_m02_anio=np.nan,
            tau_G_ka=np.nan,tau_P_ka=np.nan,alcance_escenario='R07 exploratorio: K local de terraza, sin KP aceptado'))
    return pd.concat([t,pd.DataFrame(extra)],ignore_index=True)


def calculate(items):
    cat=a.leer('catalogo_kp.csv').set_index('rid');origins=a.leer('origenes_temporales.csv').set_index('rid')
    references=a.leer('referencias_ajuste.csv').set_index('rid')
    scen=scenarios();border=float(a.leer('reloca_fronteras.csv').query("frontera=='C2'").chi_m.iloc[0])
    positions=[];ages=[];summary=[]
    for rid,item in items.items():
        raw=item['raw'];models=item['models'];r=item['river'];reference=float(references.loc[rid,'s_referencia_m'])
        reference_type=references.loc[rid,'referencia']
        is_potential=rid in [11,14,17]
        for model in models:
            physical=np.asarray(model['quiebres_chi_m']);dist=np.interp(physical,raw.chi_m,raw.distancia_m)
            # Comparison is geometric proximity, not an asserted identity.
            selected=int(np.argmin(np.abs(dist-reference)))
            model['indice_comparable']=selected
            for j,(chi,s) in enumerate(zip(physical,dist)):
                row=dict(rid=rid,rio=r,n_quiebres=model['n_quiebres'],candidato=j+1,
                    comparable=j==selected,chi_m=float(chi),s_m=float(s),z_observada_m=float(np.interp(chi,raw.chi_m,raw.elevacion_m)),
                    z_ajuste_m=float(prediction([chi],model)[0]),s_referencia_m=reference,
                    separacion_referencia_km=abs(float(s)-reference)/1000,referencia=reference_type,
                    estado_catalogo='potencial' if is_potential else 'sin KP aceptado' if rid==7 else 'reconocido',
                    RMSE_m=model['RMSE_m'], R2=model['R2'], n_nodos=model['n_nodos'],
                    M_chi_inferior=model['pendiente_por_tramo'][j],
                    M_chi_superior=model['pendiente_por_tramo'][j+1])
                positions.append(row)
                for v in scen[scen.rid.eq(rid)].itertuples():
                    for method in ['G','P']:
                        lower=getattr(v,f'K_{method}_inferior_m02_anio');upper=getattr(v,f'K_{method}_superior_m02_anio')
                        tau=float(a.tiempo(chi,v.chi_origen_m,lower,upper,border if rid==6 else None))
                        valid=tau>0
                        ages.append(dict(**row,mis=v.mis,metodo='K_'+method,tau_ka=tau if valid else np.nan,
                            chi_origen_m=v.chi_origen_m,K_inferior_m02_anio=lower,K_superior_m02_anio=upper,
                            tau_catalogo_ka=getattr(v,f'tau_{method}_ka'),estado_edad='calculable' if valid else 'Antes del origen temporal',alcance_escenario=v.alcance_escenario))
        selected_rows=[v for v in positions if v['rid']==rid and v['comparable']]
        chi_values=np.array([v['chi_m'] for v in selected_rows])
        ref_chi=float(cat.loc[rid].chi_m) if rid in cat.index else chi_values[0]
        summary.append(dict(rid=rid,rio=r,estado='potencial' if is_potential else 'exploratorio sin KP aceptado' if rid==7 else 'sin K adoptado' if rid==1 else 'reconocido',
            referencia=reference_type,origen_temporal_chi_m=float(origins.loc[rid].chi_origen_m),
            referencia_fuera_margen_minimo=bool(reference-item['q'].distancia_m.iloc[0]<MIN_LENGTH or item['q'].distancia_m.iloc[-1]-reference<MIN_LENGTH),
            variacion_chi_pct=float(100*(chi_values.max()-chi_values.min())/chi_values[0]),
            max_separacion_referencia_km=max(v['separacion_referencia_km'] for v in selected_rows),
            chi_referencia_m=ref_chi,**{f'candidato_comparable_{j+1}':v['candidato'] for j,v in enumerate(selected_rows)}))
    positions=pd.DataFrame(positions);ages=pd.DataFrame(ages);summary=pd.DataFrame(summary)
    ages['tau_informe_ka']=ages.tau_catalogo_ka
    ages['cambio_vs_informe_pct']=100*(ages.tau_ka/ages.tau_informe_ka-1)
    main=ages[ages.comparable & ages.mis.eq('5e') & ages.metodo.eq('K_G')]
    for i,row in summary.iterrows():
        q=main[main.rid.eq(row.rid)].set_index('n_quiebres')
        if len(q)==3 and q.tau_ka.notna().all():
            values=q.loc[[1,2,3],'tau_ka'].to_numpy()
            for k,v in enumerate(values,1):summary.loc[i,f'tau_{k}_ka']=v
            summary.loc[i,'cambio_2_vs_1_pct']=100*(values[1]/values[0]-1)
            summary.loc[i,'cambio_3_vs_1_pct']=100*(values[2]/values[0]-1)
            summary.loc[i,'variacion_edad_pct']=100*np.ptp(values)/values[0]
            ref=float(q.tau_catalogo_ka.iloc[0]);summary.loc[i,'tau_catalogo_ka']=ref
            summary.loc[i,'tau_informe_ka']=ref
            for j,v in enumerate(values,1):summary.loc[i,f'cambio_{j}_vs_informe_pct']=100*(v/ref-1) if np.isfinite(ref) and ref>0 else np.nan
            summary.loc[i,'max_cambio_vs_catalogo_pct']=100*np.max(np.abs(values/ref-1)) if np.isfinite(ref) and ref>0 else np.nan
    summary=summary.sort_values('variacion_edad_pct',ascending=False,na_position='last').reset_index(drop=True)
    summary['orden_variacion']=np.where(summary.variacion_edad_pct.notna(),np.arange(1,len(summary)+1),np.nan)
    return positions,ages,summary


def coeficiente_determinacion(y, rss):
    sst = np.sum((y - np.mean(y)) ** 2)
    return float(1 - rss / sst) if sst > 0 else None


def tramo_ajuste(profile, cut):
    return profile.loc[profile.distancia_m >= cut - CUT_TOLERANCE_M]


def cargar_modelos(reajustar=False):
    origins = a.leer('origenes_temporales.csv').set_index('rid')
    rivers = a.leer('catalogo_rios.csv').set_index('rid')
    items = {}
    for rid, origin in origins.iterrows():
        profile = a.perfil(rid)
        selected = tramo_ajuste(profile, origin.corte_ajuste_s_min_m)
        x = selected.chi_m.to_numpy()
        y = selected.elevacion_m.to_numpy()
        s = selected.distancia_m.to_numpy()
        if reajustar:
            models = fit_models(x, y, s, rid)
        else:
            models = json.loads((a.DATA / 'ajustes_por_rio' / f'R{rid:02d}.json').read_text(encoding='utf8'))
        for model in models:
            if len(y) != model['n_nodos']:
                raise ValueError(f'R{rid:02d}: el recorte conserva {len(y)} nodos, se esperaban {model["n_nodos"]}.')
            np.testing.assert_allclose(x[[0, -1]], [model['chi_offset_m'], model['chi_offset_m'] + model['chi_span_m']], atol=1e-7, rtol=0)
            rss = float(np.sum((y - prediction(x, model)) ** 2))
            np.testing.assert_allclose(rss, model['rss_m2'], rtol=1e-8, atol=1e-6)
            model['R2'] = coeficiente_determinacion(y, rss)
            model['RMSE_m'] = float(np.sqrt(rss / len(y)))
        items[rid] = {'raw': profile, 'q': selected, 'models': models, 'river': rivers.loc[rid, 'rio']}
    return items


def coordenadas_metricas(items):
    adopted = a.leer('catalogo_kp.csv').set_index('rid')
    rows = []
    for rid, item in items.items():
        model = item['models'][2]
        kp = adopted.loc[rid] if rid in adopted.index else None
        row = dict(rid=rid, rio=item['river'], estado='sin KP aceptado', x_utm_m=None,
                   y_utm_m=None, R2=model['R2'], RMSE_m=model['RMSE_m'],
                   n_nodos=model['n_nodos'], M_chi_inf=None, M_chi_sup=None)
        if kp is not None:
            row.update(estado=kp.estado_kp, x_utm_m=kp.x_utm_m, y_utm_m=kp.y_utm_m)
            if not pd.isna(kp.candidato_q3):
                j = int(kp.candidato_q3) - 1
                row['M_chi_inf'], row['M_chi_sup'] = model['pendiente_por_tramo'][j:j+2]
        rows.append(row)
    return pd.DataFrame(rows)


def exportar(out, reajustar=False):
    out.mkdir(parents=True, exist_ok=True)
    by_river = out / 'ajustes_por_rio'
    by_river.mkdir(exist_ok=True)
    items = cargar_modelos(reajustar)
    positions, ages, summary = calculate(items)
    for rid, item in items.items():
        (by_river / f'R{rid:02d}.json').write_text(
            json.dumps(item['models'], ensure_ascii=False, indent=2) + '\n', encoding='utf8',
        )
    for name, values in {
        'Todos_los_quiebres': positions,
        'Edades_todos_los_candidatos': ages,
        'Edades_candidato_comparable': ages.loc[ages.comparable],
        'Resumen_variacion_por_rio': summary,
        'Coordenadas_y_metricas_KP': coordenadas_metricas(items),
    }.items():
        values.to_csv(out / f'{name}.csv', index=False, lineterminator='\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--salida', type=Path, default=BASE / 'resultados' / 'quiebres')
    parser.add_argument('--reajustar', action='store_true', help='Ejecuta la búsqueda numérica desde los perfiles.')
    options = parser.parse_args()
    exportar(options.salida, options.reajustar)
