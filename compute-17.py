import numpy as np, pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm,t
import matplotlib.pyplot as plt
mu=np.linspace(-25,15,801); tau=np.linspace(0,20,401); M,T=np.meshgrid(mu,tau); v=np.array([1,4,2.25,4]); y=np.array([-4,-7,-2,-5]); rows=[]; curves=[]
for label,yy,m,s,df in [('Baseline',y,0,2,None),('Skeptical',y,0,1,None),('Enthusiastic',y,-4,2,None),('Weak prior',y,0,5,None),('Outlier normal',np.r_[y[:3],12],0,2,None),('Outlier Student t',np.r_[y[:3],12],0,2,4),('Baseline Student t',y,0,2,4)]:
 d=np.sqrt(v+T[:,:,None]**2); z=(yy-M[:,:,None])/d
 # t marginal sampling model, matched conditional variance
 if df: d=d*np.sqrt((df-2)/df); z=(yy-M[:,:,None])/d
 lp=(norm.logpdf(z) if df is None else t.logpdf(z,df)).sum(2)-np.log(d).sum(2)+norm.logpdf(M,m,s)+norm.logpdf(T,0,2)
 lp[0,:]+=np.log(.5); p=np.exp(lp-logsumexp(lp)); pm=p.sum(0); pt=p.sum(1); c=np.cumsum(pm)-pm/2; lo,hi=np.interp([.025,.975],c,mu); prob=pm[mu < -3].sum()+.5*pm[np.argmin(abs(mu+3))]; rows.append([label,(pm*mu).sum(),lo,hi,(pt*tau).sum(),prob]); curves.append(pm/.05)
pd.DataFrame(rows,columns=['scenario','mean_mu','lower','upper','mean_tau','prob_benefit']).to_csv('robust-results.csv',index=False,float_format='%.6f'); print(pd.DataFrame(rows))
for name,ids in [('robust-priors.png',range(4)),('robust-outlier.png',[0,4,5,6])]:
 fig,ax=plt.subplots(figsize=(7,3.4));
 for i in ids: ax.plot(mu,curves[i],label=rows[i][0]);
 ax.axvline(-3,color='gray',ls='--'); ax.set(xlim=(-12,8),xlabel='Overall effect (mmHg)',ylabel='Posterior density'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(name,dpi=170); plt.close(fig)
