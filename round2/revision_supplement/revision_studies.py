"""Research variants of the reduced simulator. Run from the project with the original numerical environment."""
from pathlib import Path
import sys
from dataclasses import replace
from itertools import product
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
import os
BASE = Path(os.environ.get('EVBMS_PACKAGE', HERE.parents[2]))
K = BASE / 'yeni_calisma' / 'kod'
sys.path[:0] = [str(K), str(K/'v3')]
from evbms import Controller, Params, Scenario, simulate
from faz3c_pareto import TRAIN, TEST, short_phys, ref
from objective import terms, vec_to_ctrl, LB, UB, NOMINAL
from algos import ALGOS
from importlib.util import module_from_spec, spec_from_file_location
import tempfile

def variant():
    # Only the controller's discharge floor and discharge cap selection change.
    src = (K/'evbms.py').read_text(encoding='utf8')
    src = src.replace('ROOT = Path(__file__).resolve().parents[1]', 'ROOT = Path('+repr(str(K.parent))+')')
    src = src.replace('class Controller:', 'class Controller:\n    margin: float = 0.0\n    threshold: float = 1e9\n    high_cap: float = 4.0')
    src = src.replace('ctrl.Ki, ctrl.u_max]', 'ctrl.Ki, ctrl.u_max, ctrl.margin, ctrl.threshold, ctrl.high_cap]')
    src = src.replace('(Voc - Ns * Vmin) / R_est', '(Voc - Ns * (Vmin + C[8])) / R_est')
    marker = '        # akım:'
    assert src.count(marker)==1
    src = src.replace(marker, '''        if mode == 3 and P_term > 0 and soc > socmin:
            iv = min(Idis_V, Voc/(2*R_est))
            feasible = iv*(Voc-iv*R_est)
            if P_term/max(feasible, 1e-9) >= C[9]:
                Idis_max = min(C[10]*Qp_nom*sS*dT, Idis_V)
''' + marker)
    tmp = Path(tempfile.mkdtemp())/'revision_kernel.py'
    tmp.write_text(src, encoding='utf8')
    spec=spec_from_file_location('revision_kernel',tmp)
    mod=module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod

def write(name,rows):
    pd.DataFrame(rows).to_csv(HERE/(name+'.csv'),index=False)

def controls(**kw):
    return dict(T_set=25., Kp=.05, Ki=.005, **kw)

def studies():
    mod=variant()
    base=BASE/'reference_results' if (BASE/'reference_results').is_dir() else K.parent/'sonuclar'
    grid=pd.read_csv(base/'faz3d_grid.csv')
    eq=[]
    for name,sc,p in TRAIN+TEST:
        b=grid[(grid.scenario==name)&(grid['mode']=='aware_S')&(grid.short_ind<=2)].sort_values('loss_rel',kind='stable').iloc[0]
        fac=max(0.0, 1-b.g*(1-sc.SoH0))
        a=Controller(**controls(mode='aware_S',c_dis=b.c_dis,c_ch=b.c_ch,g_soh=b.g,T_der=b.T_der))
        u=replace(a,mode='unaware',g_soh=0.,c_dis=b.c_dis*fac,c_ch=b.c_ch*fac)
        ia,iu=[simulate(c,sc,p,True)['trace']['I'] for c in (a,u)]
        eq.append(dict(scenario=name,max_abs_A=np.max(abs(ia-iu))))
    write('current_trace_equivalence',eq)
    rows=[]
    cfg=pd.read_csv(base/'v3/rev_direnc_orani.csv')
    for name,sc,p in TRAIN+TEST:
        for b in cfg[cfg.scenario==name].itertuples():
            for margin in (0,.01,.025,.05,.1):
                c=mod.Controller(**controls(mode='aware_RS',c_dis=b.c_dis,c_ch=b.c_ch,g_soh=b.g,T_der=b.T_der,margin=margin))
                r=mod.simulate(c,replace(sc,kR_nom=b.kR_nom),p)
                if margin==0: assert r['n_violations']==b.window_s
                rows.append(dict(scenario=name,rho=b.ratio,margin_V=margin,window_s=r['n_violations'],minimum_V=r['Vcell_min_V'],shortfall=100*max(0,r['shortfall_frac']-short_phys(name,sc,p))))
    write('margin_sweep',rows)
    candidates=[]
    for low,high,threshold in product((.8,1.2,1.6,2.,3.),(2.,3.,4.),(.35,.65,.95)):
        if high<low: continue
        c=mod.Controller(**controls(mode='aware_RS', c_dis=low,c_ch=.6,g_soh=0.,T_der=38.,threshold=threshold,high_cap=high))
        def evaluate(suite):
            out=[]
            for n,s,p in suite:
                r=mod.simulate(c,s,p)
                out.append(dict(scenario=n,loss=r['loss_pct']/ref(n,s,p)['loss_pct'],win=r['n_violations'],short=100*max(0,r['shortfall_frac']-short_phys(n,s,p))))
            return out
        train=evaluate(TRAIN)
        rank=(max(x['win'] for x in train),max(0,max(x['short'] for x in train)-2),np.mean([x['loss'] for x in train]))
        candidates.append((rank,c))
    rank,c=min(candidates,key=lambda x:x[0])
    write('power_ratio_transfer',[dict(**row,low=c.c_dis,high=c.high_cap,threshold=c.threshold) for row in evaluate(TEST)])
    rows=[]
    for cyc in ('WLTP','UDDS','US06'):
        cases=[]
        for h in (1,.9,.8,.7,.6):
            s=Scenario(cycle=cyc,T_amb_C=25.,SoH0=h,soc0=.9)
            p=Params(gamma_C=.30*(1+5*(1-h)))
            cases.append((s,p,simulate(NOMINAL,s,p)['loss_pct'],simulate(Controller(mode='fixed',c_dis=50,c_ch=50),s,p)['shortfall_frac']))
        best={}
        for cd,cc,g in product(np.arange(.2,4.01,.1),(.1,.3,.6,1.),np.arange(0,2.01,.25)):
            vals=[]
            for s,p,f,sp in cases:
                a=Controller(**controls(c_dis=cd,c_ch=cc,g_soh=g,mode='aware_S',T_der=38.))
                r=simulate(a,s,p)
                if 100*(r['shortfall_frac']-sp)>2: break
                vals.append(r['loss_pct']/f)
            if len(vals)==len(cases):
                for tag in (['free','zero'] if g==0 else ['free']):
                    if tag not in best or np.mean(vals)<best[tag][0]-1e-12:
                        best[tag]=(np.mean(vals),cd,cc,g)
        for tag,(loss,cd,cc,g) in best.items(): rows.append(dict(cycle=cyc,fit=tag,loss=loss,cd=cd,cc=cc,g=g))
    write('alternative_aging',rows)

def benchmark():
    rows=[]
    for cycle,T,h,soc in [('WLTP',25,.8,.9),('US06',0,.7,.25)]:
        s=Scenario(cycle=cycle,T_amb_C=T,SoH0=h,soc0=soc)
        f=simulate(NOMINAL,s)
        for weights in [(.2,.25,.35,.2),(.15,.15,.55,.15),(.15,.15,.2,.5)]:
            def score(x):
                return np.dot(weights,terms(simulate(vec_to_ctrl(x),s),f,T))
            for method,fn in ALGOS.items():
                for seed in range(1000,1030):
                    X,F,_=fn(score,LB,UB,24,40 if method=='Hybrid SFO-GOA' else 41,np.random.default_rng(seed))
                    rows.append(dict(cycle=cycle,weights='/'.join(map(str,weights)),method=method,seed=seed,J=min(F)))
                write('weight_benchmark',rows)
if __name__=='__main__':
    (benchmark if '--bench' in sys.argv else studies)()

