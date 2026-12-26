import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.special import ndtr
from pathlib import Path
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4])
def calc(t):
 t=np.asarray(t); w=1/(v+t[...,None]**2); A=.25+w.sum(-1); B=(w*y).sum(-1); C=(w*y*y).sum(-1); M=B/A; V=1/A
 l=-.5*(np.log(v+t[...,None]**2).sum(-1)+np.log(A)+C-B*B/A)
 return l,M,V
def g(t): return np.exp(calc(t)[0]-np.asarray(t)**2/8)
def h(t):
 _,m,v=calc(t); return ndtr((-3-m)/np.sqrt(v))
Z=quad(g,0,np.inf)[0]; ref=quad(lambda t:t*g(t),0,np.inf)[0]/Z; prob=quad(lambda t:h(t)*g(t),0,np.inf)[0]/Z
rows=[]
for T,J in [(4,40),(12,12),(12,120),(12,1200),(24,2400)]:
 t=np.linspace(0,T,J+1); w=g(t); w[[0,-1]]*=.5; w/=w.sum(); rows.append((f'Grid T={T}, J={J}',w@t,w@h(t)))
rows.append(('Adaptive quadrature',ref,prob))
rng=np.random.default_rng(202611); t=np.abs(rng.normal(0,2,10000)); w=np.exp(calc(t)[0]); w/=w.sum(); rows.append(('Importance N=10000',w@t,w@h(t))); ess=1/(w@w)
pd.DataFrame(rows,columns=['method','mean_tau','probability']).to_csv('integration-results.csv',index=False)
with open('chapter-11.qmd','a') as f:
 f.write('| Method | Mean heterogeneity | Probability of meaningful benefit |\n|---|---:|---:|\n'+''.join(f'| {n} | {a:.6f} | {b:.6f} |\n' for n,a,b in rows)+f'\nThe importance-weight diagnostic is {ess:.0f} out of 10,000 draws (Python seed 202611). The coarse or truncated grid illustrates why both resolution and tail coverage matter. The adaptive quadrature reference is a numerical benchmark, not an exact symbolic answer.\n')
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
x=np.linspace(0,9,500); plt.figure(figsize=(6,3)); plt.plot(x,g(x)/Z,label='Adaptive reference'); x=np.arange(0,10); plt.plot(x,g(x)/Z,'o--',label='Grid spacing 1'); plt.xlabel('Heterogeneity SD (mmHg)'); plt.ylabel('Posterior density'); plt.legend(frameon=False); plt.tight_layout(); plt.savefig('integration-grid.png',dpi=180); plt.close()
n=np.array([100,400,1600,6400,25600]); plt.figure(figsize=(6,3)); plt.loglog(n,np.sqrt(prob*(1-prob)/n),'o-'); plt.xlabel('Independent posterior draws'); plt.ylabel('Theoretical probability MCSE'); plt.grid(alpha=.2); plt.tight_layout(); plt.savefig('integration-mc.png',dpi=180); plt.close()
print(rows,ess)
