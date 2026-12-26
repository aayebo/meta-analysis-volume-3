import numpy as np
from scipy.stats import norm
from scipy.integrate import trapezoid
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
plt.rcParams.update({'figure.figsize':(7,3.6),'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4]); t=np.linspace(0,24,24001); d=v+t[:,None]**2; A=.25+(1/d).sum(1); B=(y/d).sum(1); M=B/A; V=1/A
logL=-.5*(np.log(d).sum(1)+np.log(4*A)+(y*y/d).sum(1)-B*B/A)
def density(s):
 p=np.exp(logL-t*t/(2*s*s)-max(logL-t*t/(2*s*s))); return p/trapezoid(p,t)
p=density(2); E=lambda x:trapezoid(x*p,t)
def save(name,xlabel,ylabel):
 plt.xlabel(xlabel);plt.ylabel(ylabel);plt.legend(frameon=False);plt.tight_layout();plt.savefig(name,dpi=180);plt.close()
for j in range(4):
 keep=np.arange(4)!=j; a=.25+sum(1/v[keep]); m=sum(y[keep]/v[keep])/a; print('LOO',j,m,1/np.sqrt(a))
weights=(1/v)/(.25+sum(1/v)); plt.bar(['Prior','A','B','C','D'],np.r_[.25/(.25+sum(1/v)),weights],label='Precision share',color='#397EAB');save('models-second-precision.png','Information source','Posterior weight')
print('variance',E(V),E(M*M)-E(M)**2,E(t*t)); plt.plot(t,M,label='Conditional mean');plt.xlim(0,8);save('models-second-conditional.png','Heterogeneity SD','Conditional mean (mmHg)')
# joint posterior contrast A-B, integrating mu analytically
b=t[:,None]**2/d; h=b*y+(1-b)*M[:,None]; c=h[:,0]-h[:,1]; cv=b[:,0]*v[0]+b[:,1]*v[1]+(b[:,1]-b[:,0])**2*V
prob=norm.cdf(c/np.sqrt(np.maximum(cv,1e-20)));print('contrast',E(c),E(prob));plt.plot(t,c,label='A minus B');plt.xlim(0,8);save('models-second-contrast.png','Heterogeneity SD','Conditional contrast (mmHg)')
rows=[]
for s in [.5,1,2,5]:
 q=density(s); rows.append([s,trapezoid(q*t,t),trapezoid(q*M,t),trapezoid(q*norm.cdf((-3-M)/np.sqrt(V+t*t)),t)]);plt.plot(t,q,label=f'Scale {s}')
plt.xlim(0,10);save('models-second-sensitivity.png','Heterogeneity SD','Posterior density');pd.DataFrame(rows,columns=['scale','mean_tau','mean_mu','future_benefit_probability']).to_csv('models-second-results.csv',index=False)
se=np.linspace(0,5,101); probs=[E(norm.cdf((-3-M)/np.sqrt(V+t*t+s*s))) for s in se];plt.plot(se,probs,label='Future observed effect');plt.axhline(E(norm.cdf((-3-M)/np.sqrt(V+t*t))),ls='--',label='Future true effect');save('models-second-prediction.png','Future standard error (mmHg)','Probability of reduction ≥ 3');print('prediction',[(s, E(norm.cdf((-3-M)/np.sqrt(V+t*t+s*s)))) for s in [0,1,2,4]])
