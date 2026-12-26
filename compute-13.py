import numpy as np, matplotlib.pyplot as plt, csv
from scipy.integrate import quad
rng=np.random.default_rng(202613)
y=np.array([-4.,-7,-2,-5]); v=np.array([1.,4,2.25,4])
def loggrad(q):
 m,z=q; t=np.exp(2*z); d=v+t; r=y-m
 return -.5*(np.log(d)+r*r/d).sum()-m*m/8-t/8+z, np.array([(r/d).sum()-m/4,1-t/4+(t*(r*r/d**2-1/d)).sum()])
def conditional(z):
 w=1/(v+np.exp(2*z)); V=1/(.25+w.sum()); return V*(w@y),V
out={}; rows=[]
for method in ['Metropolis','Metropolis-within-Gibbs','HMC']:
 q=np.array([-3.,0.]); a=[]; accepted=0
 for i in range(12000):
  if method=='Metropolis-within-Gibbs':
   m,V=conditional(q[1]); q[0]=rng.normal(m,np.sqrt(V)); p=q+np.array([0,rng.normal(0,.8)]); ratio=loggrad(p)[0]-loggrad(q)[0]
  elif method=='Metropolis':
   p=q+rng.normal(0,[.9,.8]); ratio=loggrad(p)[0]-loggrad(q)[0]
  else:
   mom=rng.normal(size=2); r=mom.copy(); p=q.copy(); r+=.5*.12*loggrad(p)[1]
   for j in range(10):
    p+=.12*r; r+=(.5 if j==9 else 1)*.12*loggrad(p)[1]
   ratio=loggrad(p)[0]-loggrad(q)[0]+.5*(mom@mom-r@r)
  ok=np.log(rng.random())<min(0,ratio)
  if ok:q=p
  if i>=2000:a.append([q[0],np.exp(q[1])]); accepted+=ok
 a=np.array(a);out[method]=a; rows.append([method,accepted/10000,*a.mean(0),np.mean(a[:,0]<=-3)])
with open('sampler-results.csv','w') as f:
 w=csv.writer(f);w.writerow(['method','acceptance','mean_mu','mean_tau','prob_mu_le_minus3']);w.writerows(rows)
print(rows)
fig,ax=plt.subplots(3,1,figsize=(7,5),sharex=True)
for a,(name,d) in zip(ax,out.items()):a.plot(d[:400,1],lw=.8,color='#397EAB');a.set_ylabel('tau');a.set_title(name,loc='left',fontsize=10)
ax[-1].set_xlabel('Retained iteration');fig.tight_layout();fig.savefig('sampler-traces.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3.2));
for name,d in out.items():ax.hist(d[:,1],bins=np.linspace(0,8,65),density=True,histtype='step',label=name)
ax.set(xlabel='Heterogeneity (mmHg)',ylabel='Density');ax.legend(fontsize=8);fig.tight_layout();fig.savefig('sampler-density.png',dpi=180)
