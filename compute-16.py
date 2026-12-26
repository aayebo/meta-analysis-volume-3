import numpy as np
from scipy.integrate import quad
from scipy.stats import halfnorm
import matplotlib.pyplot as plt
import csv
y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4])
def likelihood(t):
 d=v+t*t; A=.25+sum(1/d); B=sum(y/d); C=sum(y*y/d)
 return np.exp(-.5*(4*np.log(2*np.pi)+sum(np.log(d))+np.log(4*A)+C-B*B/A))
m0=likelihood(0)
def bf(a): return quad(lambda t:likelihood(t)*halfnorm.pdf(t,scale=a),0,np.inf,epsabs=1e-12)[0]/m0
with open('model-comparison.csv','w') as f:
 w=csv.writer(f);w.writerow(['prior_scale','BF10','posterior_M1_equal_odds']);w.writerows((a,bf(a),bf(a)/(1+bf(a))) for a in [.5,1,2,5,10])
a=np.geomspace(.1,20,100); b=np.array([bf(x) for x in a]);plt.figure(figsize=(6,3));plt.semilogx(a,b,color='#397EAB');plt.axhline(1,color='gray',ls='--');plt.xlabel('Half-normal prior scale (mmHg)');plt.ylabel('Bayes factor: random / common');plt.tight_layout();plt.savefig('model-comparison.png',dpi=180)
