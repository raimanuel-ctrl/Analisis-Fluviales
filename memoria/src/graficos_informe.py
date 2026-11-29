"""Exporta las figuras vigentes de la memoria a PNG, PDF y SVG.

Los mapas con insumos de acceso restringido se ensamblan desde los archivos
autorizados para la memoria cuando se dispone de ellos.
"""
import argparse
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
from pyproj import Transformer

from . import analisis as analysis
from . import calcular_adoptados as adopted
from . import comparar_quiebres as comparison


DATA = analysis.DATA
MANIFEST = DATA / "graficos/inventario_figuras.json"
BLUE, TEAL, CYAN, POT = "#205f92", "#187d65", "#65a8b7", "#a4514e"
COL = [plt.colormaps["winter"](.1 + .75 * i / 17) for i in range(18)]
PLOT_STYLE = {
    "font.family": ["Arial", "DejaVu Sans"], "font.size": 9, "axes.titlesize": 10,
    "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "svg.fonttype": "none", "svg.hashsalt": "Memoria-FCFM-2026",
    "pdf.fonttype": 42, "text.color": "black", "axes.labelcolor": "black",
    "xtick.color": "black", "ytick.color": "black",
}


def decimal(value, _):
    return f"{value:g}".replace(".", ",")


def tidy(ax):
    ax.grid(alpha=.15)
    ax.spines[["top", "right"]].set_visible(False)
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(decimal))


def mark(ax, rid, x, y, label=None):
    potential = rid in (11, 14, 17)
    ax.scatter(x, y, s=55, marker="*", fc="white" if potential else TEAL,
               ec=POT if potential else "white", lw=.8, zorder=6, label=label)


def anotar_kps(ax, rows):
    """Coloca las etiquetas en el espacio del gráfico, con líneas guía cortas."""
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    labels = []
    points = [ax.transData.transform((v.tau_G_ka, v.z_kp_m)) for v in rows]
    offsets = [(8, 8), (8, -10), (-8, 8), (-8, -10), (0, 16), (0, -16),
               (18, 12), (-18, 12), (18, -16), (-18, -16), (22, 23), (-22, -23)]
    for i, row in enumerate(rows):
        ann = ax.annotate(f"R{row.rid:02d}", (row.tau_G_ka, row.z_kp_m),
                          xytext=offsets[0], textcoords="offset points", va="center",
                          fontsize=7, zorder=8, bbox={"fc":"white", "ec":"none", "alpha":.88, "pad":.25},
                          arrowprops={"arrowstyle":"-", "color":"#839299", "lw":.45, "shrinkB":3})
        best = (float("inf"), offsets[0])
        for ox, oy in offsets:
            ann.set_position((ox, oy))
            ann.set_ha("right" if ox < 0 else "left" if ox > 0 else "center")
            ann.update_positions(renderer)
            box = plt.Text.get_window_extent(ann, renderer).expanded(1.14, 1.25)
            cost = 8 * sum(box.overlaps(old) for old in labels)
            cost += 4 * sum(box.contains(*point) for j, point in enumerate(points) if j != i)
            cost += 12 * (not ax.bbox.contains(*box.min) or not ax.bbox.contains(*box.max))
            cost += (abs(ox) + abs(oy)) / 40
            if cost < best[0]:
                best = (cost, (ox, oy))
        ox, oy = best[1]
        ann.set_position((ox, oy))
        ann.set_ha("right" if ox < 0 else "left" if ox > 0 else "center")
        ann.update_positions(renderer)
        labels.append(plt.Text.get_window_extent(ann, renderer).expanded(1.14, 1.25))


def generar(output, tasas_costeras=None, figuras_locales=None):
    """Produce láminas con la numeración de la copia de entrega."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(PLOT_STYLE)
    K = analysis.leer("catalogo_kp.csv").set_index("rid")
    T = adopted.tiempos()
    C = analysis.leer("calibraciones_k_por_pt.csv")
    OR = analysis.leer("origenes_temporales.csv").set_index("rid")
    P = {i: analysis.perfil(i) for i in range(1, 19)}
    ME = analysis.leer("K_medios_sin_recalibrar.csv")
    EX = adopted.transferencias(T)
    BR = analysis.leer("reloca_fronteras.csv")
    C2 = BR.loc[BR.frontera.eq("C2"), "chi_m"].iat[0]
    models = comparison.cargar_modelos()
    cands, ages, _ = comparison.calculate(models)
    ages = ages.loc[ages.comparable]
    generated = set()

    def save(fig, number):
        for ext in ("png", "svg", "pdf"):
            metadata = {"CreationDate": None} if ext == "pdf" else {"Date": None} if ext == "svg" else None
            fig.savefig(output / f"Figura_{number:02d}.{ext}", dpi=300, facecolor="white", metadata=metadata)
        plt.close(fig)
        generated.add(number)

    def tau(x, row, met="G"):
        return analysis.tiempo(x, row.chi_origen_m, row[f"K_{met}_inferior_m02_anio"],
                               row[f"K_{met}_superior_m02_anio"], C2)

    # Flowchart describing the method actually adopted.
    fig,ax=plt.subplots(figsize=(6.5,6));ax.set_axis_off()
    texts=['DEM y perfiles longitudinales y χ','Exclusión geomorfológica de planicies inferiores','Referencia inicial sobre los perfiles','Ajustes continuos de uno a tres quiebres','Cercanía al KP de referencia y revisión geomorfológica','Calibración K con terrazas · tiempos · alzamiento']
    for i,s in enumerate(texts):
     y=.91-i*.16;ax.text(.5,y,s,ha='center',va='center',bbox={'fc':'#f1f7f5','ec':BLUE,'boxstyle':'square,pad=.7'},fontsize=10)
     if i<5:ax.annotate('',(.5,y-.105),(.5,y-.045),arrowprops={'arrowstyle':'->','color':TEAL})
    save(fig,7)

    fig,axs=plt.subplots(2,2,figsize=(7.2,6.5),layout='constrained')
    for ax,(mis,met) in zip(axs.flat,[('5c','G'),('5e','G'),('5c','P'),('5e','P')]):
     for v in T[T.mis.eq(mis)].itertuples():
      y=getattr(v,f'tau_{met}_ka');mark(ax,v.rid,v.latitud_sur,y);ax.annotate(f'R{v.rid:02d}',(v.latitud_sur,y),xytext=({8:(-6,-7),16:(-6,-13)}.get(v.rid,(3,3)) if mis=='5e' else (3,3)),textcoords='offset points',ha='right' if mis=='5e' and v.rid in [8,16] else 'left',fontsize=6.5)
     ax.set(title=f'$K_{met}$ · MIS {mis}',xlabel='Latitud (°S)',ylabel='Tiempo desde c (ka)');tidy(ax)

    for ax in axs.flat: ax.set_xlim(T.latitud_sur.min()-.035,T.latitud_sur.max()+.045); ax.set_ylim(bottom=0)
    axs[0,0].legend(handles=[Line2D([],[],marker='*',color=TEAL,ls='',label='KP reconocido'),Line2D([],[],marker='*',markerfacecolor='white',markeredgecolor=POT,ls='',label='KP potencial')],fontsize=7,frameon=False,loc='upper left')
    save(fig,19)
    fig,axs=plt.subplots(1,2,figsize=(7.2,3.7),layout='constrained');sub=T[T.mis.eq('5e')]
    for rid,v in K.iterrows():
     lon=rid # use latitudes stored with time; R01 has no time
     if rid in sub.rid.values:r=sub[sub.rid.eq(rid)].iloc[0];x=r.latitud_sur;mark(axs[0],rid,x,v.z_m);mark(axs[1],rid,r.tau_G_ka,v.z_m)
     else:
      from pyproj import Transformer
      x=-Transformer.from_crs(32718,4326,always_xy=True).transform(v.x_utm_m,v.y_utm_m)[1];mark(axs[0],rid,x,v.z_m)
     for ax,xx in [(axs[0],x)]+([(axs[1],r.tau_G_ka)] if rid in sub.rid.values else []):
      offset={8:(-6,8),15:(5,-13),14:(-6,-12),18:(5,8)}.get(rid,(3,3)) if ax is axs[1] else (3,3)
      ax.annotate(f'R{rid:02d}',(xx,v.z_m),xytext=offset,textcoords='offset points',ha='right' if offset[0]<0 else 'left',fontsize=6.5)
    axs[0].set(xlabel='Latitud (°S)',ylabel='Elevación del KP (m)');axs[1].set(xlabel='τ con $K_G$–5e (ka)',ylabel='Elevación del KP (m)');[tidy(a) for a in axs]
    axs[0].legend(handles=[Line2D([],[],marker='*',color=TEAL,ls='',label='KP reconocido'),Line2D([],[],marker='*',markerfacecolor='white',markeredgecolor=POT,ls='',label='KP potencial')],fontsize=7,frameon=False,loc='upper left')
    save(fig,20)

    def uplift(figkey,coast=False):
     fig,axs=plt.subplots(2 if coast else 1,1,figsize=(7.2,7.2 if coast else 4.5),layout='constrained');axs=np.atleast_1d(axs)
     for j,ax in enumerate(axs):
      q=T[T.mis.eq('5e')]
      if not coast:q=q[q.rid>=9]
      for v in q.itertuples():
       pot=v.estado_kp=='potencial';ax.errorbar(v.latitud_sur,v.U_G_mm_anio,yerr=[[v.U_G_mm_anio-v.U_G_min_sens_mm_anio],[v.U_G_max_sens_mm_anio-v.U_G_mm_anio]],fmt='o',mfc='white' if pot else BLUE,mec=BLUE,c=BLUE,capsize=2,ms=4,zorder=5)
       if not coast or j==0 or v.U_G_mm_anio<=1.1:
        offset=({9:(-12,15),10:(8,-9),11:(-15,5),14:(4,15),17:(-12,10),18:(12,9)} if coast else {9:(-6,8),10:(5,6),11:(-9,-6),17:(-13,11),18:(6,-13)}).get(v.rid,(3,5))
        ax.annotate(f'R{v.rid:02d}',(v.latitud_sur,v.U_G_mm_anio),xytext=offset,textcoords='offset points',ha='right' if offset[0]<0 else 'left',fontsize=6.5,arrowprops={'arrowstyle':'-','lw':.35,'color':'#777','shrinkA':1,'shrinkB':4},bbox={'fc':'white','ec':'none','alpha':.85,'pad':.3})
      for eid,co,offset in [('Curepto_CT3',TEAL,-.004),('RS3_Rapel',CYAN,.004)]:
       q=EX[EX.uso_principal.eq(True)&EX.id_referencia.eq(eid)]
       for v in q.itertuples():ax.errorbar(v.latitud_sur+offset,v.U_KP_mm_anio,yerr=[[v.U_KP_mm_anio-v.U_min],[v.U_max-v.U_KP_mm_anio]],fmt='s' if eid=='Curepto_CT3' else '^',mfc='white' if v.estado_kp=='potencial' else co,mec=co,c=co,capsize=2,ms=3.5,zorder=4)
      if coast:
       jm=pd.read_csv(tasas_costeras);jm=jm[jm.mis_asignado.eq('MIS 5e')&(-jm.latitud_wgs84).between(35,36.5)]
       ax.errorbar(-jm.latitud_wgs84,jm.tasa_alzamiento_m_ka,yerr=jm.error_tasa_alzamiento_m_ka,fmt='.',c='#777',alpha=.55,ms=3,elinewidth=.55,capsize=1)
       if j==1:ax.set_ylim(0,1.1);ax.set_title('b  Detalle entre 0 y 1,1 mm/año',loc='left')
       else:ax.set_title('a  Intervalo completo, incluido R03',loc='left')
      ax.set(xlabel='Latitud (°S) · norte → sur',ylabel='$U_{KP}$ = Δz / τ (mm/año)');tidy(ax)
     handles=[Line2D([],[],c=BLUE,marker='o',ls='',label='K de terrazas · MIS 5e'),Line2D([],[],c=TEAL,marker='s',ls='',label='K Curepto · referencia ¹⁰Be CT-3'),Line2D([],[],c=CYAN,marker='^',ls='',label='K RS-3 · Rapel')]
     if coast:handles.append(Line2D([],[],c='#777',marker='.',ls='',label='Tasas costeras de Jara-Muñoz'))
     axs[-1].legend(handles=handles,fontsize=7.5,frameon=False,loc='upper right',ncol=1 if coast else 2);save(fig,figkey)
    uplift(25)
    if tasas_costeras is not None:
     uplift(26,True)


    # This block runs with the common plotting helpers in graficos.py.
    coast=DATA/'graficos'
    fig,axs=plt.subplots(2,2,figsize=(7.2,6.5),layout='constrained')
    for ax,rid,letter in zip(axs.flat,[1,4,11,14],'abcd'):
     p=P[rid];v=K.loc[rid];c=pd.read_csv(coast/f'R{rid:02d}_perfil_costa.csv')
     q=c[np.isclose(c.x_utm,p.x_utm.iloc[0],atol=1e-4,rtol=0)&np.isclose(c.y_utm,p.y_utm.iloc[0],atol=1e-4,rtol=0)]
     assert len(q)==1, rid
     s=q.distancia_costa_m.iloc[0]
     ax.axvspan(0,s/1000,color='#e7edf2');ax.plot(c.distancia_costa_m/1000,c.elevacion_m,c=BLUE,lw=1)
     ax.axvline(s/1000,c=BLUE,ls='--',lw=.8);ax.scatter(s/1000,p.elevacion_m.iloc[0],c=BLUE,marker='s',s=28,zorder=5)
     mark(ax,rid,(s+v.s_m-p.distancia_m.iloc[0])/1000,v.z_m)
     ax.set(title=f'{letter}   R{rid:02d} · {v.rio}',xlabel='Distancia desde la costa (km)',ylabel='Elevación del DEM (m)');tidy(ax)
    fig.legend(handles=[Line2D([],[],c=BLUE,marker='s',ls='--',label='Cierre adoptado'),Line2D([],[],c=TEAL,marker='*',ls='',label='KP reconocido'),Line2D([],[],marker='*',mfc='white',mec=POT,ls='',label='KP potencial')],loc='outside lower center',ncol=3,fontsize=8,frameon=False)
    save(fig,8)

    fig,axs=plt.subplots(1,2,figsize=(7.2,3.5),layout='constrained',sharex=True)
    geo=Transformer.from_crs(32718,4326,always_xy=True)
    for ax,m in zip(axs,['G','P']):
     for v in ME.itertuples():
      p=P[v.rid]; b=C[C.rid.eq(v.rid)&C.mis.eq(v.mis)].s_b_m.iloc[0]
      x,y=(np.interp(b,p.distancia_m,p[col]) for col in ['x_utm','y_utm'])
      lat=-geo.transform(x,y)[1]; kval=getattr(v,'K_'+m)*1e5
      ax.scatter(lat,kval,c=BLUE if v.mis=='5e' else TEAL,marker='o' if v.mis=='5e' else 's',s=32)
      off={8:(-7,8),9:((10,8) if v.mis=='5c' else (12,16)) if m=='G' else ((13,16) if v.mis=='5c' else (13,-3)),6:(-6,7)}.get(v.rid,(4,5))
      ax.annotate(f'R{v.rid:02d}',(lat,kval),xytext=off,textcoords='offset points',ha='right' if off[0]<0 else 'left',fontsize=7)
     ax.set(xlabel='Latitud (°S)',ylabel=f'$K_{m}$ × 10⁵ (m⁰,²/año)',xlim=(35.38,36.03));tidy(ax)
    axs[0].legend(handles=[Line2D([],[],c=BLUE,marker='o',ls='',label='MIS 5e'),Line2D([],[],c=TEAL,marker='s',ls='',label='MIS 5c')],frameon=False,fontsize=8)
    save(fig,15)

    fig,axs=plt.subplots(2,2,figsize=(7.2,6.25),layout='constrained')
    for ax,(mis,sur,letter) in zip(axs.flat,[('5c',False,'a'),('5c',True,'b'),('5e',False,'c'),('5e',True,'d')]):
     tab=T[T.mis.eq(mis)&(T.rid.ge(10) if sur else T.rid.le(9))]
     for v in tab.itertuples():
      p=P[v.rid];row=T.loc[v.Index];x=tau(p.chi_m,row);keep=x>=-1e-8
      ax.plot(x[keep],p.loc[keep,'elevacion_m'],c=COL[v.rid-1],lw=.95)
      mark(ax,v.rid,v.tau_G_ka,v.z_kp_m)
     ax.set(title=f'{letter}   MIS {mis} · '+('R10–R18' if sur else 'R01–R09'),
            xlabel='Tiempo desde c (ka)',ylabel='Elevación del DEM (m)')
     ax.set_xlim(left=0);tidy(ax)
     anotar_kps(ax,list(tab.sort_values('z_kp_m',ascending=False).itertuples()))
    save(fig,30)

    fig,axs=plt.subplots(2,2,figsize=(7.2,5.55),layout='constrained')
    for ax,rid in zip(axs.flat,[5,6,7,8]):
     p=P[rid]; c=C[C.rid.eq(rid)]; names={5:'Pinotalca',6:'Reloca',7:'Chanco',8:'Rahue'}
     lo=max(0,c.s_b_m.min()-500);hi=c.merge(p[['chi_m','distancia_m']],left_on='chi_pt_m',right_on='chi_m',how='left').distancia_m.max()
     if not np.isfinite(hi):hi=float(np.interp(c.chi_pt_m.max(),p.chi_m,p.distancia_m))
     hi+=650
     sub=p[p.distancia_m.between(lo,hi)];ax.plot(sub.distancia_m/1000,sub.elevacion_m,c='#637d8c',lw=1)
     for mis,group in c.groupby('mis'):
      co=TEAL if mis=='5e' else BLUE;b=group.iloc[0]
      ax.scatter(b.s_b_m/1000,b.z_b_m,c=co,marker='v',s=44,zorder=5)
      x=np.interp(group.chi_pt_m,p.chi_m,p.distancia_m)/1000
      ax.hlines(b.H_dem_m,b.s_b_m/1000,max(x),colors=co,linestyle=':',lw=.75)
      ax.scatter(x,group.H_dem_m,c=co,marker='o',s=24,ec='white',lw=.45,zorder=5)
     ax.set(title=f'R{rid:02d} · {names[rid]}',xlabel='Distancia longitudinal (km)',ylabel='Elevación del DEM (m)');tidy(ax)
    fig.legend(handles=[Line2D([],[],ls='',marker='v',c='#333',label='B'),Line2D([],[],ls='',marker='o',c='#333',label='Intersección Pₜ'),Line2D([],[],ls=':',c=TEAL,label='Altura MIS 5e'),Line2D([],[],ls=':',c=BLUE,label='Altura MIS 5c')],loc='outside lower center',frameon=False,ncol=4,fontsize=8)
    save(fig,53)

    # Four panels per river, using the saved models without fitting them again.
    for rid in range(1,19):
     p=P[rid];pc=models[rid]['q'];fig,axs=plt.subplots(2,2,figsize=(7.2,6.6));fig.subplots_adjust(left=.105,right=.98,top=.875,bottom=.12,hspace=.38,wspace=.32)
     for ax,m in zip(axs.flat[:3],models[rid]['models']):
      xx=np.linspace(pc.chi_m.min(),pc.chi_m.max(),1200);u=(xx-m['chi_offset_m'])/m['chi_span_m'];b=np.asarray(m['beta_normalizada']);zz=b[0]+b[1]*u+sum(c*np.maximum(u-t,0) for c,t in zip(b[2:],m['quiebres_u']))
      ax.plot(p.chi_m,p.elevacion_m,c='#bdc7ca',lw=.6);ax.plot(pc.chi_m,pc.elevacion_m,c=BLUE,lw=.85);ax.plot(xx,zz,c=TEAL,lw=1,ls='--')
      qq=cands[cands.rid.eq(rid)&cands.n_quiebres.eq(m['n_quiebres'])]
      for v in qq.itertuples():ax.scatter(v.chi_m,v.z_observada_m,marker='D',s=25,fc=TEAL if v.comparable else 'white',ec=TEAL,zorder=5);ax.annotate(str(v.candidato),(v.chi_m,v.z_observada_m),xytext=(3,4),textcoords='offset points',fontsize=7)
      if rid==14:ax.scatter(K.loc[rid].chi_m,K.loc[rid].z_m,fc='white',ec=POT,marker='*',s=55,zorder=6)
      r2=m['R2']; n=m['n_quiebres']; word='quiebre' if n==1 else 'quiebres'
      ax.set(title=f'{n} {word} · R² {r2:.3f} · RMSE {m["RMSE_m"]:.1f} m'.replace('.',','),xlabel='χ (m)',ylabel='Elevación DEM (m)');tidy(ax)
     ax=axs.flat[3];a=ages[ages.rid.eq(rid)&ages.metodo.eq('K_G')&ages.mis.eq('5e')].sort_values('n_quiebres')
     if len(a):ax.plot(a.n_quiebres,a.tau_ka,c=TEAL,marker='D',ms=4)
     selected_times=T[T.rid.eq(rid)&T.mis.eq('5e')]
     if len(selected_times):ax.axhline(selected_times.tau_G_ka.iloc[0],c=POT,ls='--',lw=.9,label='Selección del estudio');ax.legend(fontsize=7,frameon=False)
     if rid==1:ax.text(.5,.5,'Sin K adoptado',ha='center',transform=ax.transAxes)
     ax.set(xticks=[1,2,3],xlabel='Número de quiebres',ylabel='τ del candidato comparable (ka)');tidy(ax)
     fig.suptitle(f'R{rid:02d} · '+('Chanco · sin KP aceptado' if rid==7 else K.loc[rid].rio),fontsize=12,fontweight='bold')
     fig.text(.105,.035,'Rombos llenos: candidatos comparables. Rombos vacíos: otros quiebres.'+('  Estrella: KP manual potencial de R14.' if rid==14 else ''),fontsize=7.2)
     save(fig,55+rid)


    # Anexo A. Se conserva el diagnóstico exploratorio de la geometría histórica.
    d = analysis.leer("graficos/concavidad_exploratoria.csv")
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 5.4), layout="constrained")
    for rid, group in d.groupby("ID"):
        co = BLUE if rid <= 9 else TEAL
        axs[0].plot(group.theta, group.R2, color=co, alpha=.44, lw=.9)
    opt = d.loc[d.groupby("ID").R2.idxmax()].sort_values("ID")
    axs[0].set(title="a  Linealidad por concavidad ensayada", xlabel="Concavidad θ", ylabel="R² del ajuste global")
    axs[0].legend(handles=[Line2D([], [], color=BLUE, label="R01–R09"),
                           Line2D([], [], color=TEAL, label="R10–R18")], loc="lower right", frameon=False)
    axs[1].scatter(opt.ID, opt.theta, c=[BLUE if rid <= 9 else TEAL for rid in opt.ID], s=24, zorder=4)
    for ax in axs:
        tidy(ax)
    axs[0].axvline(.4, color="#576e77", ls="--", lw=.8)
    axs[1].axhline(.4, color="#576e77", ls="--", lw=.8, label="θ de referencia = 0,40")
    axs[1].set(title="b  Concavidad de máximo R² por río", xlabel="Identificador del cauce", ylabel="Concavidad θ",
               xticks=range(1, 19), xticklabels=[f"R{i:02d}" for i in range(1, 19)])
    axs[1].tick_params(axis="x", labelrotation=45)
    axs[1].legend(frameon=False, loc="upper left")
    save(fig, 31)

    # Anexo B. Mismo estilo, origen y marcas en los 18 perfiles.
    rivers = analysis.leer("catalogo_rios.csv").set_index("rid")
    for rid, profile in P.items():
        origin = OR.loc[rid]
        kp = K.loc[rid] if rid in K.index else None
        fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.35), layout="constrained")
        for ax, col, axis_label, start, point in (
            (axs[0], "distancia_m", "Distancia longitudinal (km)", origin.s_origen_m, kp.s_m if kp is not None else None),
            (axs[1], "chi_m", "χ (km)", origin.chi_origen_m, kp.chi_m if kp is not None else None),
        ):
            x = profile[col] / 1000
            include = profile.distancia_m >= origin.s_origen_m - comparison.CUT_TOLERANCE_M
            ax.plot(x, profile.elevacion_m, c="#aebdc4", lw=1.0)
            ax.plot(x[include], profile.elevacion_m[include], c=BLUE, lw=1.1)
            if start > 0:
                ax.axvline(start / 1000, c="#687982", ls=":", lw=.85)
            if kp is not None:
                mark(ax, rid, point / 1000, kp.z_m)
            ax.set(xlabel=axis_label, ylabel="Elevación del DEM (m)")
            tidy(ax)
        fig.suptitle(f"R{rid:02d} · {rivers.loc[rid,'rio']}", fontsize=11, fontweight="bold")
        save(fig, 31 + rid)

    inventory = json.loads(MANIFEST.read_text(encoding="utf8"))["figuras"]
    for item in inventory:
        n = item["numero"]
        if n in generated:
            continue
        base = DATA / "graficos/laminas" if item["origen"] == "lamina" else figuras_locales
        if base is not None:
            for f in Path(base).glob(f"Figura_{n:02d}.*"):
                if f.resolve() != (output / f.name).resolve():
                    shutil.copyfile(f, output / f.name)
                generated.add(n)
    return {"figuras_exportadas": sorted(generated),
            "requieren_insumos_locales": sorted(set(range(1, 74)) - generated)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--salida", type=Path, default=analysis.BASE / "resultados" / "figuras")
    parser.add_argument("--tasas-costeras", type=Path, help="CSV de tasas de Jara-Muñoz con permiso de uso")
    parser.add_argument("--figuras-locales", type=Path, help="Directorio de láminas autorizadas para la memoria")
    args = parser.parse_args()
    print(json.dumps(generar(args.salida, args.tasas_costeras, args.figuras_locales), ensure_ascii=False))
