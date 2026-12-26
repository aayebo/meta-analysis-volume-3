import numpy as np
from scipy.special import expit,logit,ndtr
from scipy.stats import norm
import matplotlib.pyplot as plt
import csv
rng=np.random.default_rng(202623)
d=np.genfromtxt('bayesmeta-clinical.csv',delimiter=',',names=True,dtype=None,encoding='utf8'); print(d.dtype.names)
y=d['y']; se=d['se']; t=np.linspace(0,24,24001); w=1/(se**2+t[:,None]**2); A=.25+w.sum(1); B=w@y; C=w@(y*y); M=B/A; V=1/A
l=.5*(np.log(w).sum(1)-np.log(A)-C+B*B/A)+norm.logpdf(t,scale=2); p=np.exp(l-l.max()); p[[0,-1]]*=.5;p/=p.sum()
rows=[]
def save(x,ys,labels,xlab,ylab,name):
 fig,ax=plt.subplots(figsize=(6,3));
 for a,b in zip(ys,labels): ax.plot(x,a,label=b)
 ax.set(xlabel=xlab,ylabel=ylab);ax.legend();fig.tight_layout();fig.savefig(name,dpi=170);plt.close(fig)
# Unit transformation: rescale both data and prior.
for c in [1,10,.1]:
 rows.append(('unit_scale',c,c*np.sum(p*M),c*np.sum(p*t),np.sum(p*ndtr((-3-M)/np.sqrt(V)))))
x=np.linspace(-10,5,300); save(x,[np.array([np.sum(p*norm.pdf(z,M,np.sqrt(V))) for z in x]),np.array([np.sum(p*norm.pdf(z,M,np.sqrt(V+t*t))) for z in x])],['Population mean','Future true effect'],'Effect (mmHg)','Density','software-extended-prediction.png')
idx=rng.choice(len(t),200000,p=p); mu=rng.normal(M[idx],np.sqrt(V[idx])); future=mu+t[idx]*rng.normal(size=len(idx)); observed=future+2*rng.normal(size=len(idx));
for label,a in [('mean',mu),('future',future),('observed',observed)]: rows.append((label,0,a.mean(),a.std(),np.mean(a<=-3)))
q=np.linspace(.01,.99,99);save(q,[q,4*q/(1-q+4*q),.25*q/(1-q+.25*q)],['BF = 1','BF = 4','BF = 0.25'],'Prior inclusion probability','Posterior inclusion probability','software-extended-inclusion.png')
L=rng.normal(-.6,.5,200000); b=rng.beta(20,80,len(L));
for label,base in [('fixed',np.full(len(L),.2)),('uncertain',b)]:
 benefit=1000*(base-expit(logit(base)+L)); rows.append((label,0,benefit.mean(),benefit.std(),np.mean(benefit>0))); print(label,np.quantile(benefit,[.025,.975]))
fig,ax=plt.subplots(figsize=(6,3));ax.hist(1000*(b-expit(logit(b)+L)),bins=90,density=True);ax.set(xlabel='Events prevented per 1000',ylabel='Density');fig.tight_layout();fig.savefig('software-extended-risk.png',dpi=170);plt.close(fig)
with open('software-extended-results.csv','w') as f:
 a=csv.writer(f);a.writerow(['case','scale','mean','sd_or_mean_tau','probability']);a.writerows(rows)
print(rows)
