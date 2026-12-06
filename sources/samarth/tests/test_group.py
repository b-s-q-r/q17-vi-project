import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative
from q17.group import CorrTarget,skew,perturb,mixture,corr_bound,M,fit_1d_stationary
from q17.core import fit_vi,errors,corr
@pytest.mark.parametrize('f,e',[('A',.9),('B',4),('C',2),('D',.5)])
def test_corr_gradient(f,e):
    t=CorrTarget(f,e);x=np.array([[.1,.7],[-1.2,.6]])
    for r,g in zip(x,t.grad(x)):np.testing.assert_allclose(g,approx_derivative(lambda u:t.log(u[None,:]),r).ravel(),atol=1e-7)
@pytest.mark.parametrize('f,e',[('A',0),('A',.9),('B',4),('C',2)])
def test_benchmark(f,e):
    t=CorrTarget(f,e); F=fit_vi(t.log,2,order=80,grad_log_density=t.grad);np.testing.assert_allclose(F['S'],t.benchmark(),atol=1e-6);assert F['success']
    assert errors(F,*t.truth())[1]<=corr_bound(t.defect())+1e-7
@pytest.mark.parametrize('f,e',[('A',.01),('B',1),('C',1),('D',.1)])
def test_truth(f,e):
    t=CorrTarget(f,e);mu,S=t.truth();_,Q=t.truth(320,2e-10);np.testing.assert_allclose(S,Q,atol=1e-8);assert np.min(np.linalg.eigvalsh(S))>0
    np.testing.assert_allclose(mu,0)
def test_bound():
    t=np.array([0,1e-6,1e-4,.001,.01,.1,1,np.inf]); b=np.array([corr_bound(i) for i in t]);assert b[0]==0 and b[-1]==2*np.sqrt(2);assert (np.diff(b)>=0).all()
    assert CorrTarget('B',.1).defect()==np.inf and CorrTarget('C',1).defect()==0
    np.testing.assert_allclose(corr(M)[0,1],1/3)
@pytest.mark.parametrize('args',[([3,-1],[[1,.5],[.5,2]]),([2],None)])
def test_skew_gradient(args):
    log,g,mu,S=skew(*args);x=np.full(len(mu),.7);np.testing.assert_allclose(g(x[None,:]).ravel(),approx_derivative(lambda u:log(u[None,:]),x).ravel(),atol=1e-7)
@pytest.mark.parametrize('kind',['tanh','rational_cubic'])
def test_perturb_gradient(kind):
    log,g,mu,S,W=perturb(kind,.2);x=np.array([.6]);np.testing.assert_allclose(g(x[None,:]).ravel(),approx_derivative(lambda u:log(u[None,:]),x).ravel(),atol=1e-7)
def test_mixture_modes():
    log,g,mu,S=mixture(.5);a=fit_vi(log,1,240,init=[-3,1],grad_log_density=g);b=fit_vi(log,1,240,init=[3,1],grad_log_density=g);assert a['mu'][0]<-2 and b['mu'][0]>2;assert abs(a['objective']-b['objective'])<1e-8

def test_skew_stationarity():
    log,g,mu,S=skew([.1]);m,s,r,ok=fit_1d_stationary(log,g,[mu[0],np.log(np.sqrt(S[0,0]))],adaptive=True);assert ok and 3e-10<mu[0]-m<5e-10
