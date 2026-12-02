"""Draw the paired static-plant current and voltage traces from pt_revision.m."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
trace_dir=here if (here/'US06_cold_aware_S.mat').exists() else here.parent
runs={m:loadmat(trace_dir/f'US06_cold_{m}.mat',simplify_cells=True)['R'] for m in ('unaware','aware_S','aware_RS')}
base=runs['unaware']['BattVolt']
t0=base['t'][np.argmin(base['y'])]
fig,axes=plt.subplots(2,1,figsize=(7.1,4.1),sharex=True,layout='constrained')
for mode,color,ls in zip(runs,['#3e454d','#167872','#7c3e92'],['-','--','-.']):
    r=runs[mode]
    for ax,signal,factor in zip(axes,['BattCurr','BattVolt'],[1,r['Ns']]):
        a=r[signal]
        ax.plot(a['t'],a['y']/factor,color=color,ls=ls,lw=1.5,label=mode)
axes[1].axhline(3.2,color='#555555',linestyle=':',label='3.2 V floor')
axes[0].legend(frameon=False,ncol=3,fontsize=9)
axes[0].set_ylabel('Pack current (A)')
axes[1].set_ylabel('Cell voltage (V)')
axes[1].set_xlabel('US06 cycle time (s)')
axes[1].set_xlim(max(0,t0-16),min(600,t0+16))
for a in axes:a.grid(axis='y',color='0.9');a.spines[['top','right']].set_visible(False)
fig.savefig(here/'cold_traces.png',dpi=230)
