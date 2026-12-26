import numpy as np
from scipy.stats import norm, rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv
rng=np.random.default_rng(202614)
rows=[]
def save(i):
 plt.tight_layout();plt.savefig(f'teaching-compute-{i}.png',dpi=160);plt.close()
z=np.linspace(-15,4,20001); t=np.exp(z); h=np.exp(-2*t); w=h*t; rows.append(('log grid mean',np.trapz(t*w,z)/np.trapz(w,z)));rows.append(('missing Jacobian mean',np.trapz(t*h,z)/np.trapz(h,z)))
plt.plot(z,w/np.trapz(w,z),label='Correct');plt.plot(z,h/np.trapz(h,z),label='Missing Jacobian');plt.xlabel('Log parameter');plt.ylabel('Normalized weight density');plt.legend();save(11)
P=np.array([[0,.5,.5],[1/3,1/6,.5],[.2,.3,.5]]); a=np.array([1.,0,0]); path=[a];
for i in range(15): a=a@P;path.append(a)
for i in range(3):plt.plot(np.array(path)[:,i],label=f'State {i+1}')
plt.xlabel('Transition');plt.ylabel('Probability');plt.legend();save(12)
for correct in [True,False]:
 x=1.; out=[]
 for i in range(60000):
  z=rng.exponential(.5)
  if np.log(rng.random())<min(0,(z-x) if correct else (x-z)):x=z
  if i>=5000:out.append(x)
 rows.append(('MH correct mean' if correct else 'MH incorrect mean',np.mean(out)));plt.hist(out,bins=np.linspace(0,7,71),density=True,histtype='step',label='Correct' if correct else 'Incorrect')
x=np.linspace(0,7,200);plt.plot(x,np.exp(-x),label='Target');plt.xlabel('Parameter');plt.ylabel('Density');plt.legend();save(13)
a=rng.normal(size=(4,2000))*np.array([1,1,3,3])[:,None]; split=a.reshape(8,1000)
def rh(x):
 n=x.shape[1]; W=x.var(axis=1,ddof=1).mean();B=n*x.mean(axis=1).var(ddof=1);return np.sqrt(((n-1)*W/n+B/n)/W)
def ranks(x):
 r=rankdata(x);return norm.ppf((r-3/8)/(r.size+1/4)).reshape(x.shape)
for name,v in [('classical split Rhat',rh(split)),('rank split Rhat',rh(ranks(split))),('folded rank split Rhat',rh(ranks(abs(split-np.median(split)))) )]:rows.append((name,v))
plt.boxplot(a.T,labels=['1','2','3','4']);plt.xlabel('Sequence');plt.ylabel('Draw');save(14)
with open('computation-teaching-results.csv','w') as f: w=csv.writer(f);w.writerow(['quantity','value']);w.writerows(rows)
print(rows)
