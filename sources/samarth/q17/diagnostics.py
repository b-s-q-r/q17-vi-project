import numpy as np
from .core import corr

def diagnostic_scores(target,fit,truth,seed=310,n=12000):
    rng=np.random.default_rng(seed); x=rng.multivariate_normal(fit['mu'],fit['S'],size=n); a=fit['mu']; v=target.log_density(x); vr=target.log_density(2*a-x)
    # No normalizer or target samples required for these two diagnostics.
    reflect=np.abs(v-vr)
    L=np.linalg.cholesky(fit['S']); y=(x-a)@np.linalg.inv(L).T; ang=rng.uniform(0,2*np.pi,n); c,s=np.cos(ang),np.sin(ang)
    yr=np.column_stack([c*y[:,0]-s*y[:,1],s*y[:,0]+c*y[:,1]])
    rot=np.abs(v-target.log_density(a+yr@L.T))
    # Oracle comparison with source Eq 32: normalized target log density, exact synthetic samples.
    p=target.sample_truth(n,seed+1); mu=truth[0]; centered=p-mu
    # Density normalizer estimated by independent quadrature in reference coordinates.
    from .core import normal_rule
    from scipy.special import logsumexp
    z,w=normal_rule(2,160); h=target.potential_y(z)-.5*np.sum(z*z,axis=1)
    logZ=np.log(2*np.pi)+np.log(abs(np.linalg.det(target.B)))+logsumexp(np.log(np.maximum(w,1e-300))-h)
    lp=target.log_density(p)-logZ; lpr=target.log_density(2*mu-p)-logZ
    ratio=np.abs(lp-lpr)/np.maximum(np.abs(lp),1e-12)
    sk=np.mean(centered**3,axis=0)/np.diag(truth[1])**1.5
    return dict(q_reflection_p90=np.quantile(reflect,.9),q_reflection_mean=reflect.mean(),q_rotation_p90=np.quantile(rot,.9),oracle_paper_eps90=np.quantile(ratio,.9),oracle_skew_l2=np.linalg.norm(sk))

def bounded_reference_bounds(target, fixed=False):
    """Restricted Gaussian-reference comparison. See THEORY_NOTE.md."""
    if target.family not in ('gaussian','bounded_odd','bounded_even'): return np.nan,np.nan
    e=abs(target.t); C=target.C0; d=len(C); lam=np.linalg.eigvalsh(C); m=1/lam[-1]
    r=min(2*np.sqrt(e/m), e/(m*np.sqrt(lam[0]))); b=np.expm1(2*e); T=np.trace(C); mp=b*np.sqrt(T)
    mean_bound=0. if target.family=='bounded_even' else r+mp
    if fixed: return mean_bound,np.nan
    qcov=(2*np.sqrt(lam[-1])+r)*r; pcov=b*T+mp**2
    vq=(max(0.,np.sqrt(lam[0])-r))**2; vp=np.exp(-2*e)*np.min(np.diag(C)); v0=np.min(np.diag(C))
    trivial=2*np.sqrt(d*(d-1))
    cb=trivial if vq<=0 else min(trivial,(1+np.sqrt(d))*(qcov/min(vq,v0)+pcov/min(vp,v0)))
    return mean_bound,cb
