import numpy as np
from scipy.stats import norm
from scipy.special import ndtr
from scipy.optimize import brentq
import matplotlib.pyplot as plt
import csv
from pathlib import Path
p=Path(__file__).parent
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4]); t=np.linspace(0,24,24001)
def fit(y,v,a=2):
 d=v[None,:]+t[:,None]**2; w=1/d; A=.25+w.sum(1); V=1/A; M=V*(w@y); log=-.5*(np.log(d).sum(1)+np.log(A)+(w@y**2)-M*M*A+t*t/a**2); q=np.exp(log-log.max()); q[[0,-1]]*=.5; q/=q.sum(); return M,V,q
M,V,q=fit(y,v)
def fig(name,x,ys,labels,xlabel,ylabel):
 plt.figure(figsize=(6,3.2));
 for z,l in zip(ys,labels): plt.plot(x,z,label=l)
 plt.xlabel(xlabel);plt.ylabel(ylabel);plt.legend();plt.tight_layout();plt.savefig(p/name,dpi=170);plt.close()
se=np.linspace(.2,5,150); A=.25+sum(1/v); T=sum(y/v); fig('extended-design.png',se,[(T+z/se**2)/(A+1/se**2) for z in [-6,0,3]],['New effect -6','New effect 0','New effect 3'],'New study SE','Updated posterior mean')
rows=[]
for i in range(4):
 m,s,w=fit(np.delete(y,i),np.delete(v,i)); sd=np.sqrt(s+t*t+v[i]); F=lambda x: np.dot(w,ndtr((x-m)/sd)); rows.append([i+1,np.dot(w,m),F(y[i]),brentq(lambda x:F(x)-.025,-100,100),brentq(lambda x:F(x)-.975,-100,100)])
fig('extended-loo.png',np.arange(1,5),[np.array(rows)[:,2]],['Held-out predictive CDF'],'Study number','Predictive CDF at observation')
B=t[:,None]**2/(v+t[:,None]**2); h=B*y+(1-B)*M[:,None]; C=np.einsum('ni,nj,n->ij',1-B,1-B,q*V)+np.diag(q@(B*v)); hm=q@h; C+=(h-hm).T@(q[:,None]*(h-hm)); corr=C/np.sqrt(np.outer(C.diagonal(),C.diagonal())); plt.figure(figsize=(4,3.5));plt.imshow(corr,vmin=-1,vmax=1,cmap='coolwarm');plt.colorbar();plt.xticks(range(4),list('ABCD'));plt.yticks(range(4),list('ABCD'));plt.tight_layout();plt.savefig(p/'extended-correlation.png',dpi=170);plt.close()
# Prior predictive difference of A and B: integrate half-normal by grid
scales=[.5,1,2,5]; xx=np.linspace(0,15,150); tails=[]
for a in scales:
 w=np.exp(-t*t/(2*a*a));w[[0,-1]]*=.5;w/=w.sum();tails.append([w@(2*ndtr(-x/np.sqrt(5+2*t*t))) for x in xx])
fig('extended-prior-difference.png',xx,tails,[str(a) for a in scales],'Absolute study difference','Prior predictive tail probability')
# Joint future outcomes share mu and tau; correlation from moments
varmu=q@(V+(M-q@M)**2); et2=q@(t*t); future=np.linspace(0,5,100); fig('extended-future-correlation.png',future,[varmu/(varmu+et2+future**2)],['Equal future SEs'],'Future study SE','Predictive correlation')
with open(p/'models-extended-results.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['study','loo_mean','loo_cdf','lower','upper']);wr.writerows(rows)
print(rows);print(corr);print(varmu,et2,varmu/(varmu+et2+4));print([np.interp(5,xx,z) for z in tails])
