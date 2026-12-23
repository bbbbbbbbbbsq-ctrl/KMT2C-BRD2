import numpy as np
from scipy.optimize import minimize,brentq
from scipy.stats import norm,chi2

from pathlib import Path
import csv

with (Path(__file__).resolve().parents[4]/'settings.csv').open() as file:
 settings = {row['key']:float(row['value']) for row in csv.DictReader(file)}
z_critical = norm.ppf((1+settings['confidence'])/2)

class Cox:
 def __init__(self,time,event,X,strata=None,dynamic_index=None):
  self.t=np.asarray(time,float);self.e=np.asarray(event,int);self.X=np.asarray(X,float)
  self.p=self.X.shape[1];self.dynamic_index=dynamic_index
  self.strata=np.zeros(len(self.t),int) if strata is None else np.asarray(strata)
  self.blocks=[]
  for s in np.unique(self.strata):
   ix=np.where(self.strata==s)[0];ix=ix[np.argsort(-self.t[ix],kind='stable')];t=self.t[ix];e=self.e[ix];x=self.X[ix]
   times=np.unique(t[e==1]);groups=[]
   for tm in times:
    deaths=np.where((t==tm)&(e==1))[0];end=np.searchsorted(-t,-tm,side='right')-1
    groups.append((tm,end,deaths))
   if groups:self.blocks.append((x,groups))
 def evaluate(self,beta):
  ll=0.;g=np.zeros(self.p);h=np.zeros((self.p,self.p))
  for base,groups in self.blocks:
   if self.dynamic_index is None:
    x=base;eta=x@beta;shift=np.max(eta);w=np.exp(eta-shift)
    S0=np.cumsum(w);S1=np.cumsum(w[:,None]*x,axis=0);S2=np.cumsum(w[:,None,None]*x[:,:,None]*x[:,None,:],axis=0)
   for tm,end,di in groups:
    if self.dynamic_index is not None:
     x=base.copy();x[:,-1]=base[:,self.dynamic_index]*np.log1p(tm)
     eta=x@beta;shift=np.max(eta[:end+1]);w=np.exp(eta[:end+1]-shift)
     xx=x[:end+1];ww=w[:end+1];s0=ww.sum();s1=ww@xx;s2=(xx.T*ww)@xx
    else:s0=S0[end];s1=S1[end];s2=S2[end]
    d=len(di);xd=x[di];wd=w[di];e0=wd.sum();e1=wd@xd;e2=(xd.T*wd)@xd
    frac=np.arange(d)/d;den=s0-frac*e0
    if np.any(den<=0):return -np.inf,np.full(self.p,np.nan),np.full((self.p,self.p),np.nan)
    v1=s1[None,:]-frac[:,None]*e1;v2=s2[None,:,:]-frac[:,None,None]*e2
    mu=v1/den[:,None]
    ll+=eta[di].sum()-np.log(den).sum()-d*shift
    g+=xd.sum(axis=0)-mu.sum(axis=0)
    h-=np.sum(v2/den[:,None,None]-mu[:,:,None]*mu[:,None,:],axis=0)
  return ll,g,h
 def fit(self,start=None):
  b=np.zeros(self.p) if start is None else np.array(start,float)
  for it in range(80):
   ll,g,h=self.evaluate(b)
   if np.max(np.abs(g))<1e-7:break
   step=np.linalg.solve(-h+np.eye(self.p)*1e-10,g);rate=1.
   while rate>1e-8:
    nb=b+rate*step;nl=self.evaluate(nb)[0]
    if np.isfinite(nl) and nl>=ll-1e-9:break
    rate*=.5
   b=nb
   if np.max(np.abs(rate*step))<1e-9:break
  ll,g,h=self.evaluate(b);cov=np.linalg.inv(-h);se=np.sqrt(np.diag(cov))
  self.beta=b;self.ll=ll;self.cov=cov;self.se=se;self.converged=bool(np.max(np.abs(g))<1e-5)
  return dict(beta=b,se=se,HR=np.exp(b),lo=np.exp(b-z_critical*se),hi=np.exp(b+z_critical*se),p=2*norm.sf(abs(b/se)),ll=ll,converged=self.converged,gradient_max=float(np.max(abs(g))),iterations=it+1)
 def profile(self,index=0):
  keep=np.array([i for i in range(self.p) if i!=index]);full=self.beta.copy()
  def pll(v):
   def obj(a):
    b=full.copy();b[index]=v;b[keep]=a;l,g,h=self.evaluate(b);return -l,-g[keep]
   if not len(keep):b=full.copy();b[index]=v;return self.evaluate(b)[0]
   out=minimize(obj,full[keep],jac=True,method='BFGS',options={'gtol':1e-7});return -out.fun
  target=self.ll-chi2.ppf(settings['confidence'],1)/2;b0=full[index]
  def root(sign):
   step=max(self.se[index]*2,.5)
   while step<40 and pll(b0+sign*step)>target:step*=1.6
   return brentq(lambda b:pll(b)-target,*sorted([b0,b0+sign*step]))
  return dict(profile_lo=float(np.exp(root(-1))),profile_hi=float(np.exp(root(1))),likelihood_ratio_P=float(chi2.sf(max(0,2*(self.ll-pll(0))),1)))

def logrank(t,e,g):
 t=np.asarray(t);e=np.asarray(e);g=np.asarray(g);oe=vv=0.
 for tm in np.unique(t[e==1]):
  risk=t>=tm;n=risk.sum();n1=((g==1)&risk).sum();d=((t==tm)&(e==1)).sum();d1=((t==tm)&(e==1)&(g==1)).sum()
  oe+=d1-d*n1/n
  if n>1:vv+=d*(n-d)*n1*(n-n1)/(n*n*(n-1))
 return float(chi2.sf(oe*oe/vv,1)) if vv>0 else np.nan

def km(t,e):
 t=np.asarray(t,float);e=np.asarray(e,int);surv=1.;green=0.;rows=[]
 for tm in np.unique(t):
  n=int((t>=tm).sum());d=int(((t==tm)&(e==1)).sum());c=int(((t==tm)&(e==0)).sum())
  if d:
   surv*=1-d/n
   if n>d:green+=d/(n*(n-d))
  if 0<surv<1:
   theta=np.log(-np.log(surv));se=np.sqrt(green)/abs(np.log(surv));lo=np.exp(-np.exp(theta+z_critical*se));hi=np.exp(-np.exp(theta-z_critical*se))
  else:lo=hi=(surv if surv>0 else np.nan)
  rows.append((tm,surv,lo,hi,n,d,c))
 return np.array(rows)
