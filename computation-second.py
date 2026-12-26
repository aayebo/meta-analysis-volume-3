import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm
from scipy.integrate import trapezoid
rng=np.random.default_rng(20261223)
plt.rcParams.update({'figure.figsize':(6,3.2),'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def save(name):
 plt.tight_layout(); plt.savefig(name+'.png',dpi=180); plt.close()
t=np.linspace(0,24,24001); y=np.array([-4,-7,-2,-5]); v=np.array([1,4,2.25,4]); d=v+t[:,None]**2; A=.25+(1/d).sum(1); B=(y/d).sum(1); C=(y*y/d).sum(1); M=B/A; V=1/A; logg=-.5*(np.log(d).sum(1)+np.log(A)+C-B*B/A+t*t/4); g=np.exp(logg-logg.max()); g/=trapezoid(g,t); h=norm.cdf((-3-M)/np.sqrt(V)); prob=trapezoid(g*h,t); idx=rng.choice(len(t),size=(200,2000),p=g/g.sum()); conditional=h[idx].mean(1); direct=(rng.normal(M[idx],np.sqrt(V[idx]))<=-3).mean(1); print('probability',prob,'SD direct/conditional',direct.std(ddof=1),conditional.std(ddof=1)); plt.hist(direct,bins=25,alpha=.5,label='Indicator'); plt.hist(conditional,bins=25,alpha=.7,label='Conditional probability'); plt.axvline(prob,color='black'); plt.xlabel('Estimated probability'); plt.legend(); save('computation-second-rb')
for a,b in [(.1,.2),(.01,.02)]:
 n=np.arange(101); plt.plot(n,1/3+(2/3)*(1-a-b)**n,label=f'a={a}, b={b}')
plt.axhline(1/3,color='black',ls='--'); plt.xlabel('Transitions'); plt.ylabel('P(state 1 | start in state 1)'); plt.legend(); save('computation-second-mixing')
for e in [.2,1,1.9,2.1]:
 q,p=1.,0.; energies=[]
 for i in range(25):
  energies.append((q*q+p*p)/2); p-=e*q/2; q+=e*p; p-=e*q/2
 plt.semilogy(energies,label=f'step {e}')
plt.xlabel('Leapfrog step'); plt.ylabel('Hamiltonian (log scale)'); plt.legend(); save('computation-second-stability')
p=np.linspace(.001,.999,500)
for delta in [.005,.01,.02]: plt.plot(p,p*(1-p)/delta**2,label=f'MCSE {delta}')
plt.xlabel('Posterior probability'); plt.ylabel('Required indicator ESS'); plt.legend(); save('computation-second-indicator')
