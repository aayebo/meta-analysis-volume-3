import numpy as np
from scipy.special import ndtr, expit
from scipy.stats import norm
import matplotlib.pyplot as plt
from pathlib import Path
import csv
p=Path(__file__).resolve().parent
plt.rcParams.update({'figure.figsize':(6,3.2),'font.size':10})
def save(name,x,y,label,xlab,ylab):
 plt.figure();plt.plot(x,y,label=label,color='#397EAB',lw=2);plt.xlabel(xlab);plt.ylabel(ylab);plt.grid(alpha=.2);plt.legend();plt.tight_layout();plt.savefig(p/name,dpi=180);plt.close()
y=np.array([-4,-7,-2,-5]); se=np.array([1,2,1.5,2]);
def fit(se,step=.001):
 t=np.arange(0,16+step/2,step);d=se**2+t[:,None]**2;A=.25+(1/d).sum(1);B=(y/d).sum(1);C=(y*y/d).sum(1);m=B/A;v=1/A;l=-.5*(np.log(d).sum(1)+np.log(4*A)+C-B*B/A+(t/2)**2);w=np.exp(l-l.max());w[[0,-1]]*=.5;w/=w.sum();return w@m,w@t,w@ndtr((-3-m)/np.sqrt(v))
rows=[('correct',*fit(se)),('variance_as_se',*fit(se**2)),('refined',*fit(se,.0005))];print(rows)
with open(p/'software-second-results.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','mean_mu','mean_tau','prob_mu_le_minus3']);w.writerows(rows)
x=np.linspace(.5,2,100);save('software-second-validation.png',x,[fit(se*i)[0] for i in x],'Posterior mean','Multiplier on all SEs','Mean effect (mmHg)')
x=np.linspace(0,4,200);save('software-second-stan.png',x,np.sqrt(1+x*x),'Marginal SD','Heterogeneity SD','Observation SD (SE = 1)')
x=np.linspace(.01,.99,200);save('software-second-jasp.png',x,4*x/(1+3*x),'Inclusion BF = 4','Prior inclusion probability','Posterior inclusion probability')
r=np.random.default_rng(202622);draw=r.normal(-.6,.5,200000);baseline=np.linspace(.01,.5,100);vals=np.array([1000*(b-expit(np.log(b/(1-b))+draw)) for b in baseline]);save('software-second-risk.png',baseline,vals.mean(1),'Posterior mean events prevented','Baseline risk','Events prevented per 1000');print('risk at .2',np.mean(1000*(.2-expit(np.log(.2/.8)+draw))),np.quantile(1000*(.2-expit(np.log(.2/.8)+draw)),[.025,.975]))
