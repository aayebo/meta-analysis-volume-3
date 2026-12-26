import numpy as np
from scipy.stats import norm
import matplotlib.pyplot as plt
from pathlib import Path
import csv
p=Path(__file__).resolve().parent
rows=[]
def plot(x,y,name,xlab,ylab):
 fig,ax=plt.subplots(figsize=(6,3)); ax.plot(x,y,lw=2); ax.set(xlabel=xlab,ylabel=ylab); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(p/name,dpi=160); plt.close(fig)
x=np.linspace(0,4,201); plot(x,2*norm.sf(x),'extended-pit.png','Absolute standardized prediction error','Two-sided predictive tail area')
for z in [0,1,2,3]: rows.append(['predictive_tail',z,2*norm.sf(z)])
w=np.linspace(0,1,201); plot(w,w*.04+w*(1-w)*.4**2,'extended-mixture.png','Alternative posterior weight','Model-averaged variance')
for a in [.25,.5,.75]: rows.append(['mixture_variance',a,a*.04+a*(1-a)*.16])
r=np.linspace(-8,8,301); plot(r,5*r/(4+r*r),'extended-score.png','Standardized residual','Student t location score')
for a in [1,2,4,8]: rows.append(['robust_score',a,5*a/(4+a*a)])
r=np.linspace(-.9,.99,201); plot(r,np.sqrt(.08*(1-r)),'extended-moderator.png','Sampling correlation','SE of paired contrast')
for a in [0,.5,.8]: rows.append(['contrast_se',a,np.sqrt(.08*(1-a))])
with open(p/'evaluation-extended-results.csv','w') as f:
 writer=csv.writer(f); writer.writerow(['example','input','result']); writer.writerows(rows)
