from dataclasses import dataclass
import numpy as np
from scipy.special import log_ndtr, logsumexp
from .core import normal_rule

@dataclass
class Target:
    family: str
    t: float
    scale: float=1.
    rho: float=.65
    def __post_init__(self):
        self.a=self.scale*np.array([.35,-.2]); self.B=self.scale*np.array([[1.,.35],[self.rho,1.]])
        self.inv=np.linalg.inv(self.B); self.C0=self.B@self.B.T
    def potential_y(self,y):
        u,v=y[:,0],y[:,1]; r2=np.sum(y*y,axis=1); t=self.t; f=self.family
        if f=='gaussian': h=0
        elif f=='elliptical_quartic': h=t*r2**2/4
        elif f=='skew_normal': h=-log_ndtr(t*u)-np.log(2)
        elif f=='anisotropic_quartic': h=t*u**4/4
        elif f=='bounded_odd': h=t*np.tanh(u)
        elif f=='bounded_even': h=t*np.tanh(u)**2
        else: raise ValueError(f)
        return .5*r2+h
    def log_density(self,x): return -self.potential_y((x-self.a)@self.inv.T)
    def grad_log_density(self,x):
        y=(x-self.a)@self.inv.T; u=y[:,0]; t=self.t; f=self.family; g=y.copy()
        if f=='elliptical_quartic': g+=t*np.sum(y*y,axis=1)[:,None]*y
        elif f=='skew_normal':
            z=t*u; g[:,0]-=t*np.exp(-.5*z*z-.5*np.log(2*np.pi)-log_ndtr(z))
        elif f=='anisotropic_quartic': g[:,0]+=t*u**3
        elif f=='bounded_odd': g[:,0]+=t*(1-np.tanh(u)**2)
        elif f=='bounded_even': g[:,0]+=2*t*np.tanh(u)*(1-np.tanh(u)**2)
        return -g@self.inv
    def truth(self,order=160):
        if self.family=='gaussian': return self.a.copy(),self.C0.copy()
        if self.family=='skew_normal':
            delta=self.t/np.sqrt(1+self.t**2); m=delta*np.sqrt(2/np.pi)
            return self.a+self.B@np.array([m,0]),self.B@np.diag([1-m*m,1.])@self.B.T
        y,w=normal_rule(2,order); v=self.potential_y(y); lw=np.log(np.maximum(w,1e-300))+.5*np.sum(y*y,axis=1)-v
        ww=np.exp(lw-logsumexp(lw)); x=self.a+y@self.B.T; mu=ww@x; D=x-mu
        return mu,(D*ww[:,None]).T@D
    def sample_truth(self,n,seed):
        # Exact rejection sampling from reference normal: perturbation lower bounds known.
        rng=np.random.default_rng(seed); pieces=[]; count=0
        lo=-abs(self.t) if self.family=='bounded_odd' else (-np.log(2) if self.family=='skew_normal' else 0.)
        while count<n:
            y=rng.normal(size=(max(1024,2*(n-count)),2)); h=self.potential_y(y)-.5*np.sum(y*y,axis=1)
            a=y[rng.random(len(y))<np.exp(np.minimum(0,lo-h))]; pieces.append(a);count+=len(a)
        return self.a+np.concatenate(pieces)[:n]@self.B.T
    def defects(self):
        # Exact for declared center a and reference shape C0; never a fitted certificate.
        t=abs(self.t); f=self.family
        if f in ('gaussian','elliptical_quartic') or t==0: return 0.,0.
        if f=='bounded_odd': return t,t
        if f=='bounded_even': return 0.,t
        if f=='anisotropic_quartic': return 0.,np.inf
        if f=='skew_normal': return np.inf,np.inf
        raise ValueError(f)
    def curvature_lower(self):
        # Conservative lower bound in x coordinates; tanh and tanh² second derivatives >= -2.
        k=1-2*abs(self.t) if self.family in ('bounded_odd','bounded_even') else 1.
        return k/np.linalg.eigvalsh(self.C0)[-1]
