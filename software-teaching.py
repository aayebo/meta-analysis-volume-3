import numpy as np, pandas as pd
from scipy.stats import norm
from scipy.integrate import trapezoid
from scipy.special import expit
import matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
D=pd.read_csv(p/'bayesmeta-clinical.csv'); y=D.y.to_numpy(); v=D.se.to_numpy()**2
rows=[]
def fit(a,step=.001,limit=20):
 t=np.arange(0,limit+step/2,step); d=v[None,:]+t[:,None]**2; A=.25+(1/d).sum(1); B=(y/d).sum(1); C=(y*y/d).sum(1); V=1/A; m=B/A
 l=-.5*(np.log(d).sum(1)+np.log(4*A)+C-B*B/A+(t/a)**2); w=np.exp(l-l.max()); w/=trapezoid(w,t)
 return t,w,m,V
for a in [.5,1,2,4]:
 t,w,m,V=fit(a); rows.append(('19',a,trapezoid(w*m,t),trapezoid(w*t,t),trapezoid(w*norm.cdf((-3-m)/np.sqrt(V)),t)))
plt.plot([r[1] for r in rows],[r[4] for r in rows],marker='o'); plt.xlabel('Half-normal prior scale');plt.ylabel('Posterior probability of meaningful benefit');plt.tight_layout();plt.savefig(p/'teaching-software-19.png',dpi=180);plt.close()
t,w,m,V=fit(2); rng=np.random.default_rng(202623); weights=w.copy();weights[[0,-1]]*=.5;weights/=weights.sum(); idx=rng.choice(len(t),200000,p=weights); mu=rng.normal(m[idx],np.sqrt(V[idx])); tau=t[idx]; future=mu[:,None]+tau[:,None]*rng.normal(size=(len(mu),2)); observed=future+rng.normal(0,2,size=future.shape)
for name,z in [('true',future),('observed',observed)]:
 q=(z<=-3);rows.append(('20-'+name,2,q[:,0].mean(),q.all(1).mean(),q[:,0].mean()**2))
plt.scatter(future[::100,0],future[::100,1],s=4,alpha=.25);plt.axvline(-3,ls='--');plt.axhline(-3,ls='--');plt.xlabel('Future true effect 1');plt.ylabel('Future true effect 2');plt.tight_layout();plt.savefig(p/'teaching-software-20.png',dpi=180);plt.close()
for prior in [.1,.25,.5,.75,.9]:
 odds=prior/(1-prior); post=4*odds/(1+4*odds);rows.append(('21',prior,post,4,np.nan))
x=np.linspace(.01,.99,200);plt.plot(x,4*x/(1+3*x));plt.plot(x,x,ls='--');plt.xlabel('Prior inclusion probability');plt.ylabel('Posterior inclusion probability');plt.tight_layout();plt.savefig(p/'teaching-software-21.png',dpi=180);plt.close()
l=rng.normal(-.6,.5,200000)
for b in [.05,.1,.2,.4]:
 risk=expit(np.log(b/(1-b))+l); benefit=1000*(b-risk); rows.append(('22',b,benefit.mean(),(benefit>=50).mean(),(benefit>0).mean()))
r=[r for r in rows if r[0]=='22'];plt.plot([z[1] for z in r],[z[2] for z in r],marker='o');plt.xlabel('Baseline risk');plt.ylabel('Expected events prevented per 1,000');plt.tight_layout();plt.savefig(p/'teaching-software-22.png',dpi=180);plt.close()
pd.DataFrame(rows,columns=['module','input','result_1','result_2','result_3']).to_csv(p/'software-teaching-results.csv',index=False)
