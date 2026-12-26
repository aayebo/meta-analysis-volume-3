import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
import matplotlib.pyplot as plt
import csv
x=np.arange(0,24.001,.001); y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4]); w=1/(x[:,None]**2+v); A=.25+w.sum(1); B=w@y; C=w@(y*y); M=B/A; V=1/A
rows=[]
for a in [.5,1,2,5]:
 l=.5*(np.log(w).sum(1)-np.log(A)-C+B*B/A)-(x/a)**2/2;p=np.exp(l-l.max());p[[0,-1]]*=.5;p/=p.sum()
 def cdf(z,pred=False):return p@ndtr((z-M)/np.sqrt(V+(x*x if pred else 0)))
 q=[brentq(lambda z:cdf(z,pred)-prob,-50,50) for pred in [False,True] for prob in [.025,.975]]
 rows.append([a,p@M,p@x,cdf(-3),*q])
 if a==2:
  z=np.linspace(-12,6,400); plt.figure(figsize=(7,3.5))
  for pred,label in [(False,'Overall mean'),(True,'Future true effect')]:
   s=np.sqrt(V+(x*x if pred else 0)); density=[p@(np.exp(-.5*((j-M)/s)**2)/(s*np.sqrt(2*np.pi))) for j in z];plt.plot(z,density,label=label)
  plt.axvline(-3,ls='--',color='gray');plt.xlabel('Mean difference (mmHg)');plt.ylabel('Posterior density');plt.legend();plt.tight_layout();plt.savefig('bayesmeta-density.png',dpi=160);plt.close()
with open('bayesmeta-results.csv','w') as f:
 writer=csv.writer(f);writer.writerow(['prior_scale','mu_mean','tau_mean','prob_mu_le_minus3','ci_low','ci_high','pi_low','pi_high']);writer.writerows(rows)
print(rows)
