"""Exact teammate targets. All log-density functions accept (n,d)."""
import numpy as np
from scipy.special import log_ndtr, logsumexp, roots_legendre
from scipy.integrate import quad
from scipy.optimize import brentq, root
from .core import normal_rule
B=np.array([[np.sqrt(2),-1],[np.sqrt(2),1]])/np.sqrt(2)
M=B@B.T
BI=np.linalg.inv(B)
L=np.linalg.eigh(M); L=(L[1]*np.sqrt(L[0]))@L[1].T

def normal_log(x): return -.5*x*x-.5*np.log(2*np.pi)
def skew(a,C=None):
    a=np.atleast_1d(a).astype(float); d=len(a); C=np.eye(d) if C is None else np.asarray(C); P=np.linalg.inv(C); delta=C@a/np.sqrt(1+a@C@a); mu=np.sqrt(2/np.pi)*delta; S=C-2/np.pi*np.outer(delta,delta)
    def log(x):
        t=x@a; return np.log(2)-.5*(d*np.log(2*np.pi)+np.linalg.slogdet(C)[1]+np.sum((x@P)*x,axis=1))+log_ndtr(t)
    def grad(x):
        t=x@a; return -x@P+np.exp(normal_log(t)-log_ndtr(t))[:,None]*a
    return log,grad,mu,S

def perturb(kind,e):
    if kind=='tanh': W=np.tanh; dW=lambda x:1-np.tanh(x)**2
    else: W=lambda x:x**3/(1+x*x); dW=lambda x:(x**4+3*x*x)/(1+x*x)**2
    V=lambda x:x*x/2+x**4/12+e*W(x)
    Z,m,v=moment1(V)
    return lambda x:-V(x[:,0])-np.log(Z),lambda x:-(x+x**3/3+e*dW(x)),np.array([m]),np.array([[v]]),W

def moment1(V,tol=2e-12):
    vals=[quad(lambda x:x**k*np.exp(-V(x)),-np.inf,np.inf,epsabs=tol,epsrel=tol,limit=250)[0] for k in range(3)]
    z,m,s=vals; return z,m/z,s/z-(m/z)**2

def mixture(w):
    ms=np.array([-3.,3.]); ws=np.array([w,1-w]); mu=ws@ms
    def components(x): return np.log(ws)+normal_log(x-ms)
    def log(x):return logsumexp(components(x),axis=1)
    def grad(x):
        c=components(x); p=np.exp(c-logsumexp(c,axis=1)[:,None]); return np.sum(p*(ms-x),axis=1)[:,None]
    return log,grad,np.array([mu]),np.array([[1+ws@(ms-mu)**2]])

def fit_1d_stationary(log,grad,init,order=240,adaptive=False):
    """Stationarity in (mu, log sd); independent of legacy optimizer. Adaptive integrates over N(0,1)."""
    z,w=normal_rule(1,order); z=z[:,0]
    def eq(th):
        mu,ls=th; s=np.exp(ls)
        if adaptive:
            def f(t):return -float(grad(np.array([[mu+s*t]]))[0,0])*np.exp(normal_log(t))
            return [quad(f,-12,12,epsabs=2e-14,epsrel=2e-14,limit=300)[0],s*quad(lambda t:t*f(t),-12,12,epsabs=2e-14,epsrel=2e-14,limit=300)[0]-1]
        g=-grad((mu+s*z)[:,None])[:,0]; return [w@g,s*(w@(g*z))-1]
    r=root(eq,init,tol=1e-11); residual=np.max(np.abs(eq(r.x))); mu,ls=r.x; s=np.exp(ls)
    return mu,s,residual,bool(residual<1e-10)

class CorrTarget:
    def __init__(self,f,e): self.f=f; self.e=e
    def W(self,y):
        e=self.e; r=np.sum(y*y,axis=-1); t=y[...,1]
        if self.f=='A':return r/2+e*(1-np.cos(t))
        if self.f=='B':return r/2+e*t**4/4
        if self.f=='C':return r/2+e*r*r/4
        return .5*(np.sqrt(1+r+e*e-2*e*t)+np.sqrt(1+r+e*e+2*e*t))
    def gradW(self,y):
        e=self.e; r=np.sum(y*y,axis=-1); t=y[:,1]; g=y.copy()
        if self.f=='A':g[:,1]+=e*np.sin(t)
        elif self.f=='B':g[:,1]+=e*t**3
        elif self.f=='C':g*= (1+e*r)[:,None]
        else:
            a=y-np.array([0,e]); b=y+np.array([0,e]); g=.5*(a/np.sqrt(1+np.sum(a*a,axis=1))[:,None]+b/np.sqrt(1+np.sum(b*b,axis=1))[:,None])
        return g
    def log(self,x):return -self.W(x@BI.T)
    def grad(self,x):return -self.gradW(x@BI.T)@BI
    def truth(self,order=240,tol=2e-12):
        e=self.e; f=self.f
        if f in 'AB':
            g=lambda t: t*t/2+e*(1-np.cos(t) if f=='A' else t**4/4)
            _,_,v=moment1(g,tol); vs=[1,v]
        elif f=='C':
            integ=lambda k:quad(lambda r:r**k*np.exp(-r*r/2-e*r**4/4),0,np.inf,epsabs=tol,epsrel=tol)[0]
            vs=[integ(3)/(2*integ(1))]*2
        else:
            # Positive quadrant; even separately in both axes. V grows linearly; 45 is a numerical truncation, not a certificate.
            z,w=roots_legendre(order); z=(z+1)*22.5; w=w*22.5
            y=np.stack(np.meshgrid(z,z,indexing='ij'),-1); ww=w[:,None]*w[None,:]*np.exp(-self.W(y)); vs=np.sum(ww[...,None]*y*y,axis=(0,1))/ww.sum()
        return np.zeros(2),B@np.diag(vs)@B.T
    def benchmark(self):
        e=self.e; f=self.f
        if f=='A':s=brentq(lambda s:s*(1+e*np.exp(-s/2))-1,1/(1+e),1) if e else 1
        elif f=='B':s=2/(1+np.sqrt(1+12*e))
        elif f=='C':s=2/(1+np.sqrt(1+16*e)); return s*M
        else:return None
        return B@np.diag([1,s])@B.T
    def defect(self):return {'A':2*self.e,'B':np.inf if self.e else 0,'C':0,'D':self.e**2/2}[self.f]

def corr_bound(t,d=2):
    if t<0:raise ValueError('defect must be nonnegative')
    cap=2*np.sqrt(d*(d-1))
    if t==0:return 0.
    if not np.isfinite(t) or t>=.5:return cap
    # stable near r=1; solve for log r rather than r.
    phi=lambda u:np.expm1(u)-u-2*t
    lo=brentq(phi,-4,0,xtol=1e-14); hi=brentq(phi,0,4,xtol=1e-14)
    h=max(-np.expm1(2*lo),np.expm1(2*hi))
    return cap*min(1,h+np.expm1(2*t))

def fixed_rotation_draws(n=20000,seed=1703):
    rng=np.random.default_rng(seed); y=rng.normal(size=(n,2)); th=rng.uniform(0,2*np.pi,n); c,s=np.cos(th),np.sin(th); z=y.copy(); z[:,1]*=rng.choice([-1,1],n); yr=np.c_[c*z[:,0]-s*z[:,1],s*z[:,0]+c*z[:,1]];return y,yr
