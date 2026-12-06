"""Deterministic Gaussian VI. log_density accepts (n,d) and returns (n,)."""
from functools import lru_cache
import numpy as np
from scipy.special import roots_hermitenorm
from scipy.optimize import minimize

@lru_cache(None)
def normal_rule(d, order):
    if d > 4 or order**d > 2_000_000: raise ValueError('Tensor quadrature is for low dimensions only')
    x,w=roots_hermitenorm(order); w=w/np.sqrt(2*np.pi)
    z=np.stack(np.meshgrid(*([x]*d),indexing='ij'),-1).reshape(-1,d)
    weights=np.prod(np.stack(np.meshgrid(*([w]*d),indexing='ij'),-1),axis=-1).ravel()
    return z,weights

def corr(C):
    s=np.sqrt(np.diag(C)); return C/np.outer(s,s)

def fit_vi(log_density, d, order=48, fixed=False, init=None, grad_log_density=None):
    z,w=normal_rule(d,order); ij=np.tril_indices(d); diag=ij[0]==ij[1]
    def unpack(theta):
        C=np.eye(d)
        if not fixed: C[ij]=theta[d:]
        return theta[:d],C
    def fun(theta):
        mu,C=unpack(theta); x=mu+z@C.T
        return -np.sum(w*log_density(x))-np.log(np.diag(C)).sum()
    def jac(theta):
        mu,C=unpack(theta); g=-grad_log_density(mu+z@C.T)*w[:,None]
        a=g.sum(axis=0)
        if fixed: return a
        b=(g.T@z)[ij]; b[diag]-=1/np.diag(C)
        return np.r_[a,b]
    theta=np.zeros(d) if fixed else np.r_[np.zeros(d),np.eye(d)[ij]]
    if init is not None: theta=np.asarray(init,dtype=float)
    bounds=[(None,None)]*d + ([] if fixed else [(1e-5,None) if k else (None,None) for k in diag])
    result=minimize(fun,theta,method='L-BFGS-B',jac=jac if grad_log_density is not None else '3-point',bounds=bounds,options={'ftol':1e-14,'gtol':1e-9,'maxiter':500,'maxls':50})
    mu,C=unpack(result.x); S=C@C.T
    return dict(mu=mu,S=S,theta=result.x,objective=float(result.fun),success=bool(result.success),gradient_max=float(np.max(np.abs(result.jac))),nit=int(result.nit),message=str(result.message))

def errors(fit, mu, S):
    return np.linalg.norm(fit['mu']-mu),np.linalg.norm(corr(fit['S'])-corr(S),'fro'),np.linalg.norm(fit['S']-S,'fro')
