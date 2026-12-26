import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
from pathlib import Path
import csv
p=Path(__file__).parent
plt.rcParams.update({'figure.figsize':(7,3.4),'figure.dpi':160,'axes.spines.top':False,'axes.spines.right':False})
def save(name,x,y,xlabel,ylabel):
 fig,ax=plt.subplots(); ax.plot(x,y,lw=2); ax.set(xlabel=xlabel,ylabel=ylabel); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(p/name); plt.close(fig)
s=np.linspace(.708,3,500); save('extended-is.png',s,np.sqrt(2*s*s-1)/(s*s),'Proposal standard deviation','Asymptotic weight ESS fraction')
r=np.linspace(0,.99,200); n=100; k=np.arange(1,n); factor=1+2*np.sum((1-k/n)*r[:,None]**k,axis=1); save('extended-finite.png',r,n/factor,'AR(1) correlation','Exact variance-equivalent ESS (N=100)')
save('extended-gibbs.png',r,(1-r*r)/(1+r*r),'Target correlation','Asymptotic ESS fraction')
q=np.linspace(.01,.99,200); save('extended-quantile.png',q,np.sqrt(q*(1-q)/2000)/norm.pdf(norm.ppf(q)),'Posterior quantile probability','Approximate quantile MCSE')
with open(p/'computation-extended-results.csv','w') as f:
 w=csv.writer(f); w.writerow(['rho','finite_ess_n100','gibbs_ess_fraction']);
 for a in [0,.5,.9,.99]: w.writerow([a,100/(1+2*np.sum((1-k/100)*a**k)),(1-a*a)/(1+a*a)])
