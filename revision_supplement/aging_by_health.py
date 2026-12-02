"""Per-state optimal grid points under the original and health-interacting aging models."""
from revision_studies import *
rows=[]
for cycle,h,model in product(('WLTP','UDDS','US06'),(1.,.9,.8,.7,.6),('original','health_interaction')):
    s=Scenario(cycle=cycle,T_amb_C=25.,SoH0=h,soc0=.9)
    p=Params(gamma_C=.3 if model=='original' else .3*(1+5*(1-h)))
    f=simulate(NOMINAL,s,p)['loss_pct']
    sp=simulate(Controller(mode='fixed',c_dis=50,c_ch=50),s,p)['shortfall_frac']
    best=None
    for cd,cc in product(np.round(np.arange(.2,4.01,.1),2),(.1,.3,.6,1.)):
        c=Controller(**controls(mode='unaware',c_dis=cd,c_ch=cc,g_soh=0.,T_der=38.))
        r=simulate(c,s,p)
        short=100*max(0,r['shortfall_frac']-sp)
        if short<=2:
            candidate=(r['loss_pct']/f,cd,cc,short)
            if best is None or candidate<best:best=candidate
    rows.append(dict(cycle=cycle,SoH=h,model=model,loss=best[0],cd=best[1],cc=best[2],shortfall=best[3]))
write('aging_by_health',rows)
