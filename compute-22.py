import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import norm
from scipy.optimize import brentq
import csv
import matplotlib.pyplot as plt
# Independent binomial likelihood, integrate study-specific baseline and random effect with Gauss-Hermite.
from numpy.polynomial.hermite import hermgauss
x,w=hermgauss(20); w=w/np.sqrt(np.pi)
mu=np.linspace(-4,4,161); tau=np.linspace(0,3,61)
a=-4+np.sqrt(2)*1.5*x
nt=np.array([100,100,200,150,300]); nc=nt; et=[0,1,2,0,3]; ec=[2,0,4,0,5]
rows=[]
for scale in [.5,1.]:
 logp=norm.logpdf(mu)[None,:]+norm.logpdf(tau[:,None],scale=scale)
 for n,t,c in zip(nt,et,ec):
  pc=expit(a); lc=c*np.log(pc)+(n-c)*np.log1p(-pc)
  for j,h in enumerate(tau):
   eta=a[None,:,None]+mu[:,None,None]+np.sqrt(2)*h*x[None,None,:]
   ll=t*(-np.logaddexp(0,-eta))+(n-t)*(-np.logaddexp(0,eta))
   logp[j]+=logsumexp(ll+lc[None,:,None]+np.log(w)[None,:,None]+np.log(w)[None,None,:],axis=(1,2))
 logp[[0,-1],:]+=np.log(.5); logp[:,[0,-1]]+=np.log(.5)
 p=np.exp(logp-logsumexp(logp)); pm=p.sum(0); cdf=np.cumsum(pm)-pm/2
 rows.append([scale,np.sum(pm*mu),*np.interp([.025,.975],cdf,mu),pm[mu<0].sum()+.5*pm[mu==0].sum(),np.sum(p.sum(1)*tau)])
with open('capstone-binary-results.csv','w') as f:
 writer=csv.writer(f);writer.writerow(['tau_scale','mean_log_or','lower','upper','prob_benefit','mean_tau']);writer.writerows(rows)
print(rows)
plt.figure(figsize=(6,2.6));
for i,r in enumerate(rows): plt.errorbar(r[1],i,xerr=[[r[1]-r[2]],[r[3]-r[1]]],fmt='o',capsize=4)
plt.axvline(0,ls='--',color='gray');plt.yticks([0,1],['HN(0.5)','HN(1)']);plt.xlabel('Overall log odds ratio (95% credible interval)');plt.tight_layout();plt.savefig('capstone-binary.png',dpi=180)
