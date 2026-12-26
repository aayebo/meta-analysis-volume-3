import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.special import logsumexp
from pathlib import Path
p=Path(__file__).parent
plt.rcParams.update({'figure.figsize':(6,3.2),'font.size':10,'figure.dpi':160})
def save(name,xlabel,ylabel):
 plt.xlabel(xlabel);plt.ylabel(ylabel);plt.grid(alpha=.2);plt.tight_layout();plt.savefig(p/name);plt.close()
y=np.array([-4,-7,-2,-5]);v=np.array([1,4,2.25,4]);t=np.linspace(0,20,20001);d=v+t[:,None]**2;A=.25+(1/d).sum(1);B=(y/d).sum(1);C=(y*y/d).sum(1);M=B/A;V=1/A
lw=-.5*(np.log(d).sum(1)+np.log(4*A)+C-B*B/A)-t*t/8;lw[[0,-1]]+=np.log(.5);w=np.exp(lw-logsumexp(lw))
# discrepancy: contrast B minus C, marginal replication
sd=np.sqrt(v[1]+v[2]+2*t*t);q=2*norm.sf(5/sd);print('contrast tail',w@q)
plt.plot(t,q);plt.xlim(0,8);save('evaluation-second-check.png','Heterogeneity (mmHg)','Conditional tail probability')
s=np.geomspace(.1,20,200);bf=np.sqrt(1/(1+s*s))*np.exp(2**2*s*s/(2*(1+s*s)));plt.semilogx(s,bf);plt.axhline(1,ls='--');save('evaluation-second-bf.png','Alternative prior SD','Bayes factor (alternative/null)')
r=np.linspace(0,10,200);plt.plot(r,5/(4+r*r));save('evaluation-second-robust.png','Absolute standardized residual','Relative t score weight')
rho=np.linspace(-.9,.99,200);plt.plot(rho,np.sqrt(.02*(1+rho)),label='Average');plt.plot(rho,np.sqrt(.08*(1-rho)),label='Difference');plt.legend();save('evaluation-second-covariance.png','Sampling correlation','Standard error')
