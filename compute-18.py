import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm
from scipy.optimize import brentq
import csv
import matplotlib.pyplot as plt
# Synthetic education studies, standardized effects, known sampling variances
x=np.array([0,0,0,1,1,1]); y=np.array([.2,.35,.1,.5,.65,.4]); v=np.array([.04,.05,.06,.04,.05,.06]); X=np.column_stack([np.ones(6),x]); P=np.diag([4.,4.]); t=np.linspace(0,3,3001)
M=[]; C=[]; logw=[]
for tau in t:
 d=v+tau*tau; A=P+X.T@(X/d[:,None]); S=np.linalg.inv(A); b=X.T@(y/d); m=S@b
 M.append(m); C.append(S); logw.append(-.5*(np.log(d).sum()+np.linalg.slogdet(A)[1]+np.sum(y*y/d)-b@m+(tau/.3)**2))
M=np.array(M); C=np.array(C); logw=np.array(logw); logw[[0,-1]]+=np.log(.5); w=np.exp(logw-logsumexp(logw))
rows=[]
for name,a in [('Classroom',[1,0]),('Online',[1,1]),('Online minus classroom',[0,1])]:
 a=np.array(a); m=M@a; s=np.sqrt(np.einsum('i,tij,j->t',a,C,a)); F=lambda z: np.dot(w,norm.cdf((z-m)/s)); rows.append([name,w@m,brentq(lambda z:F(z)-.025,-5,5),brentq(lambda z:F(z)-.975,-5,5),1-F(0)])
with open('moderator-results.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['estimand','mean','lower','upper','prob_positive']);wr.writerows(rows)
print(rows, 'tau',w@t)
fig,ax=plt.subplots(figsize=(6,3)); ax.errorbar([r[1] for r in rows],range(3),xerr=[[r[1]-r[2] for r in rows],[r[3]-r[1] for r in rows]],fmt='o',color='#397EAB',capsize=4);ax.set_yticks(range(3),[r[0] for r in rows]);ax.axvline(0,color='gray',ls='--');ax.set_xlabel('Standardized effect / contrast');ax.invert_yaxis();fig.tight_layout();fig.savefig('moderator-forest.png',dpi=180);plt.close(fig)
rho=np.linspace(0,.99,100);fig,ax=plt.subplots(figsize=(6,3));ax.plot(rho,np.sqrt(.04*(1+rho)/2),color='#168C89');ax.set(xlabel='Within-study correlation',ylabel='SE of average effect');fig.tight_layout();fig.savefig('dependent-precision.png',dpi=180)
