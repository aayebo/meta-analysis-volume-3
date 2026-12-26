from pathlib import Path
import numpy as np, matplotlib.pyplot as plt, yaml, math
from scipy.special import ndtr
from scipy.integrate import trapezoid
p=Path('.')
y=np.array([-4,-7,-2,-5]); se=np.array([1,2,1.5,2]); t=np.linspace(0,20,20001); d=se**2+t[:,None]**2; A=.25+(1/d).sum(1); B=(y/d).sum(1); C=(y*y/d).sum(1); M=B/A; V=1/A
log=-.5*(np.log(d).sum(1)+np.log(4*A)+C-B*B/A)-t*t/8; w=np.exp(log-log.max()); w/=trapezoid(w,t)
x=np.linspace(-9,3,500); dens=trapezoid(w[:,None]*np.exp(-.5*(x-M[:,None])**2/V[:,None])/np.sqrt(2*np.pi*V[:,None]),t,axis=0)
plt.figure(figsize=(6,3)); plt.plot(x,dens,label='Integrated posterior'); plt.axvline(-3,ls='--',label='Meaningful benefit'); plt.xlabel('Mean difference (mmHg)'); plt.ylabel('Density'); plt.legend(); plt.tight_layout(); plt.savefig('software-benchmark.png',dpi=170); plt.close()
r=np.linspace(.001,.5,300); plt.figure(figsize=(6,3));
for o in [.3,.53,1,1.5]: plt.plot(r,1000*(r-o*r/(1-r+o*r)),label=f'OR = {o}')
plt.axhline(0,color='gray',lw=.8); plt.xlabel('Baseline risk'); plt.ylabel('Events prevented per 1,000'); plt.legend(); plt.tight_layout(); plt.savefig('software-absolute.png',dpi=170); plt.close()
plt.figure(figsize=(6,3)); q=np.linspace(.01,.99,200); 
for b in [.25,1,4]: plt.plot(q,b*q/(1-q+b*q),label=f'BF = {b}')
plt.xlabel('Prior inclusion probability'); plt.ylabel('Posterior inclusion probability'); plt.legend(); plt.tight_layout(); plt.savefig('software-inclusion.png',dpi=170); plt.close()
plt.figure(figsize=(6,3)); n=np.array([100,400,1600,6400]); plt.loglog(n,1.03/np.sqrt(n),'o-'); plt.xlabel('Effective sample size'); plt.ylabel('MCSE of mean (mmHg)'); plt.grid(alpha=.2); plt.tight_layout(); plt.savefig('software-mcse.png',dpi=170); plt.close()
