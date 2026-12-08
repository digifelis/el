"""Run with the revised package root and the revision supplement as arguments."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

base, supplement = map(Path, sys.argv[1:3])
k = base.resolve() / 'yeni_calisma/kod'
sys.path[:0] = [str(k), str(k/'v3')]
from evbms import simulate, Scenario, Controller
from objective import NOMINAL, terms, vec_to_ctrl
from faz3d_cephe import SUITE, run_one

expected_dir = base/'reference_results'
if not expected_dir.is_dir():
    expected_dir = k.parent/'sonuclar'
old = pd.read_csv(expected_dir/'faz3d_grid.csv')
new = pd.DataFrame(row for i in range(len(SUITE)) for row in run_one(i))
keys = ['scenario','mode','c_dis','c_ch','g','T_der','split']
paired = old.merge(new,on=keys,validate='one_to_one',suffixes=('_old','_new'))
assert len(old)==len(new)==len(paired)
for col in ('loss_rel','kWh_rel','short_ind','outwindow_s','Tmax','t_derate'):
    delta = np.max(np.abs(paired[col+'_old']-paired[col+'_new']))
    print(col, delta)
    assert delta < 1e-9
print('Grid configurations:',len(paired),'scenarios:',len(SUITE))
w=pd.read_csv(supplement/'weight_components.csv')
err=[]
for (cycle,weights),group in w.groupby(['cycle','weights']):
    sc=Scenario(cycle=cycle,T_amb_C=25 if cycle=='WLTP' else 0,SoH0=.8 if cycle=='WLTP' else .7,soc0=.9 if cycle=='WLTP' else .25)
    ref=simulate(NOMINAL,sc)
    for r in group.itertuples():
        ctrl=vec_to_ctrl([r.c_dis,r.c_ch,r.g_soh,r.T_der,r.T_set,r.Kp,r.log10Ki])
        values=terms(simulate(ctrl,sc),ref,sc.T_amb_C)
        err.append(abs(np.dot(list(map(float,weights.split('/'))),values)-r.J))
assert len(err)==1080 and max(err)<1e-9
print('Winning-vector replays:',len(err),'maximum absolute J difference:',max(err))
for mode in ('aware_S','aware_RS'):
    for health in (.4,.5,.6):
        tr=simulate(Controller(mode=mode,g_soh=2),Scenario(cycle='US06',SoH0=health,soc0=.6),trace=True)['trace']
        peak=max(abs(tr['I']))
        assert (peak==0 if health<=.5 else peak>0)
        print(mode,health,peak)
