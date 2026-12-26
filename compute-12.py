import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.special import ndtr
from scipy.integrate import quad
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4])
def calc(t):
 w=1/(v+t*t); A=.25+w.sum(); B=w@y
 return -.5*(np.log(v+t*t).sum()+np.log(A)+w@(y*y)-B*B/A)-t*t/8,B/A,1/A
def target(z):
 if abs(z)>40:return -np.inf
 return calc(np.exp(z))[0]+z
rng=np.random.default_rng(202612); rows=[]; chains=[]
for j,start in enumerate([-3,-1,0,2]):
 z=start; out=[]; accepted=0
 for i in range(12000):
  p=z+rng.normal(0,.9); accept=np.log(rng.random())<target(p)-target(z)
  if accept:z=p
  if i>=2000:
   accepted+=accept; t=np.exp(z); _,m,s=calc(t); out.append((t,rng.normal(m,np.sqrt(s)),ndtr((-3-m)/np.sqrt(s))))
 a=np.array(out); chains.append(a); rows.append([j+1,accepted/10000,*a.mean(0)])
a=np.array(chains); pd.DataFrame(rows,columns=['chain','acceptance','mean_tau','mean_mu','probability']).to_csv('mcmc-results.csv',index=False)
print(rows, a.mean((0,1)))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(6,3));
for j in range(4):ax.plot(a[j,:800,0],lw=.65,alpha=.8,label=f'Chain {j+1}')
ax.set(xlabel='Retained iteration',ylabel='Heterogeneity SD (mmHg)'); ax.legend(ncol=4,fontsize=8,frameon=False); fig.tight_layout(); fig.savefig('mcmc-trace.png',dpi=180); plt.close(fig)
fig,ax=plt.subplots(figsize=(6,3)); x=np.linspace(0,8,300); Z=quad(lambda t:np.exp(calc(t)[0]),0,np.inf)[0]; ax.hist(a[:,:,0].ravel(),bins=60,density=True,alpha=.35,label='MCMC'); ax.plot(x,[np.exp(calc(t)[0])/Z for t in x],label='Quadrature'); ax.set(xlabel='Heterogeneity SD (mmHg)',ylabel='Density'); ax.legend(frameon=False); fig.tight_layout(); fig.savefig('mcmc-density.png',dpi=180); plt.close(fig)
