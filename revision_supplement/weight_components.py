"""Recompute the two-scenario benchmark and retain every winning vector and objective component."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from revision_studies import *

def fit(group):
    (cycle,T,h,soc),weights,(method,algorithm)=group
    scenario=Scenario(cycle=cycle,T_amb_C=T,SoH0=h,soc0=soc)
    ref_result=simulate(NOMINAL,scenario)
    def components(x):
        return terms(simulate(vec_to_ctrl(x),scenario),ref_result,T)
    def score(x):
        return np.dot(weights,components(x))
    rows=[]
    for seed in range(1000,1030):
        n_iter=40 if method=='Hybrid SFO-GOA' else 41
        vectors,values,_=algorithm(score,LB,UB,24,n_iter,np.random.default_rng(seed))
        i=np.argmin(values); x=vectors[i]; ts=components(x)
        assert np.isclose(np.dot(weights,ts),values[i],rtol=0,atol=1e-10)
        rows.append(dict(cycle=cycle,weights='/'.join(map(str,weights)),method=method,seed=seed,
                         J=values[i],nfe=967 if method=='GA' else 1008,
                         **dict(zip(('fT','fE','fAge','fPerf'),ts)),
                         **dict(zip(('c_dis','c_ch','g_soh','T_der','T_set','Kp','log10Ki'),x))))
    return rows

if __name__=='__main__':
    cases=[('WLTP',25,.8,.9),('US06',0,.7,.25)]
    weights=[(.2,.25,.35,.2),(.15,.15,.55,.15),(.15,.15,.2,.5)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        groups=pool.map(fit,product(cases,weights,ALGOS.items()))
        write('weight_components',[r for group in groups for r in group])
