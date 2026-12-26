import numpy as np, pandas as pd, arviz as az, matplotlib.pyplot as plt
from scipy.special import ndtr
rng=np.random.default_rng(202614)
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4])
def calc(z):
 t=np.exp(z); w=1/(v+t*t); A=.25+w.sum(); B=w@y
 return -.5*(np.log(v+t*t).sum()+np.log(A)+w@(y*y)-B*B/A)-t*t/8+z,B/A,1/A
rows=[]; sets={}
for name,step in [('Regular',.9),('Sticky',.025)]:
 chains=[]
 for start in [-3,-1,0,2]:
  z=start; a=[]; acc=0
  for i in range(6000):
   p=z+rng.normal(0,step)
   ok=abs(p)<40 and np.log(rng.random())<calc(p)[0]-calc(z)[0]
   if ok:z=p
   if i>=1000:
    _,m,s=calc(z); a.append([np.exp(z),rng.normal(m,np.sqrt(s)),ndtr((-3-m)/np.sqrt(s))]); acc+=ok
  chains.append(a)
 a=np.array(chains); sets[name]=a
 for j,param in enumerate(['tau','mu','benefit_probability']):
  x=a[:,:,j]; rows.append([name,param,x.mean(),float(az.rhat(x)),float(az.ess(x,method='bulk')),float(az.ess(x,method='tail',prob=(.05,.95))),float(az.mcse(x,method='mean'))])
pd.DataFrame(rows,columns=['sampler','parameter','mean','rhat','bulk_ess','tail_ess','mcse']).to_csv('diagnostics-results.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
fig,ax=plt.subplots(2,1,figsize=(6,4.5),sharex=True)
for a,(name,x) in zip(ax,sets.items()):
 for c in x:a.plot(c[:1000,0],lw=.6,alpha=.8)
 a.set(title=name,ylabel='tau (mmHg)')
ax[-1].set_xlabel('Retained iteration');fig.tight_layout();fig.savefig('diagnostics-traces.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,3))
for name,x in sets.items():
 ac=[]
 for c in x[:,:,0]:
  c=c-c.mean(); ac.append([np.dot(c[:len(c)-k],c[k:])/np.dot(c,c) for k in range(101)])
 ax.plot(np.mean(ac,axis=0),label=name)
ax.set(xlabel='Lag',ylabel='Mean within-chain ACF');ax.legend();fig.tight_layout();fig.savefig('diagnostics-acf.png',dpi=180)
