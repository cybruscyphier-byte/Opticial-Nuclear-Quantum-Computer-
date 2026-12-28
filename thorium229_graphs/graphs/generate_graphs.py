import zipfile,json,pandas as pd,numpy as np,matplotlib.pyplot as plt
from pathlib import Path
p=Path('/mnt/data/graphs'); z=zipfile.ZipFile('/mnt/data/EXP-002-add-on.zip'); d=pd.read_csv(z.open('results/EXP-002/hyperfine_levels.csv')); groups=list(d.groupby('manifold',sort=False)); labels=['Ground (measured constants)','Isomer (ratio-derived constants)']; plt.rcParams.update({'figure.dpi':150,'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
def save(name):
 plt.tight_layout(); plt.savefig(p/(name+'.png'),dpi=240,bbox_inches='tight'); plt.savefig(p/(name+'.svg'),bbox_inches='tight'); plt.close()
fig,ax=plt.subplots(figsize=(8,6));
for i,(_,g) in enumerate(groups):
 for _,r in g.iterrows():
  ax.hlines(r.shift_MHz,i-.25,i+.25,color='C'+str(i),lw=2.5); ax.text(i+.28,r.shift_MHz,f'F={int(r.F)}  {r.shift_MHz:+.1f}',va='center',fontsize=9)
ax.axhline(0,color='gray',ls='--',lw=1); ax.set(xlim=(-.5,1.85),xticks=[0,1],xticklabels=['Ground','Isomer (estimated)'],ylabel='Hyperfine shift relative to own centroid (MHz)',title='EXP-002 | Hyperfine energy-level structure'); save('01_energy_levels')
for name,col,ylabel,title in [('02_shifts','shift_MHz','Hyperfine shift (MHz)','Hyperfine shift versus F'),('03_uncertainties','sigma_shift_MHz','Propagated uncertainty (MHz)','Level-shift uncertainties'),('04_degeneracy','degeneracy_2F_plus_1','Degeneracy (2F+1)','Hyperfine degeneracy')]:
 fig,ax=plt.subplots(figsize=(8,4.8));
 for i,(_,g) in enumerate(groups):
  if col=='shift_MHz': ax.errorbar(g.F,g[col],yerr=g.sigma_shift_MHz,fmt='o-',capsize=4,label=labels[i]); ax.axhline(0,color='gray',lw=.7)
  else: ax.bar(g.F+(i-.5)*.34,g[col],width=.34,label=labels[i]);
 ax.set(xlabel='Total angular momentum F',ylabel=ylabel,title='EXP-002 | '+title,xticks=range(6)); ax.legend(fontsize=9); save(name)
fig,ax=plt.subplots(figsize=(8,4.8));
for i,(_,g) in enumerate(groups):
 r=g.iloc[0]; ax.bar(np.arange(2)+(i-.5)*.34,[r.A_MHz,r.B_MHz],yerr=[r.sigma_A_MHz,r.sigma_B_MHz],width=.34,capsize=4,label=labels[i]);
ax.set(xticks=[0,1],xticklabels=['A: magnetic dipole','B: electric quadrupole'],ylabel='Hyperfine constant (MHz)',title='EXP-002 | Hyperfine coupling constants'); ax.legend(fontsize=9); save('05_constants')
fig,ax=plt.subplots(figsize=(8,4.8)); t=np.linspace(0,7200,500)/60; ax.plot(t,2**(-t*60/1400),label='Central half-life: 1400 s'); ax.fill_between(t,2**(-t*60/1100),2**(-t*60/2000),alpha=.2,label='Half-life range: 1100–2000 s'); ax.axhline(.5,ls='--',color='gray',lw=.8); ax.set(xlabel='Time (minutes)',ylabel='Remaining population fraction',title='EXP-001 | Derived isomer population decay',ylim=(0,1.03)); ax.legend(); save('06_population_decay')
fig,ax=plt.subplots(figsize=(8,4.8));
for i,(_,g) in enumerate(groups):
 g=g.sort_values('F'); x=g.F.iloc[:-1].to_numpy(); y=np.abs(np.diff(g.shift_MHz)); ax.bar(x+(i-.5)*.34,y,width=.34,label=labels[i]);
ax.set(xticks=range(5),xticklabels=[f'{i}–{i+1}' for i in range(5)],xlabel='Adjacent F pair',ylabel='Absolute separation (MHz)',title='EXP-002 | Derived adjacent-F level separations'); ax.legend(fontsize=9); save('07_level_separations')
