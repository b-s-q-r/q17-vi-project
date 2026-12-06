import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative
from q17 import Target,fit_vi,errors
from q17.diagnostics import bounded_reference_bounds
@pytest.mark.parametrize('family,t',[('gaussian',0),('elliptical_quartic',.5),('skew_normal',4),('anisotropic_quartic',.4),('bounded_odd',.4),('bounded_even',.4)])
def test_gradient(family,t):
    T=Target(family,t); x=np.array([[.1,.7],[-1.2,.6]])
    for row,g in zip(x,T.grad_log_density(x)):
        np.testing.assert_allclose(g,approx_derivative(lambda u:T.log_density(u[None,:]),row).ravel(),atol=1e-7)
@pytest.mark.parametrize('family,t',[('gaussian',0),('elliptical_quartic',.5)])
def test_symmetric(family,t):
    T=Target(family,t); F=fit_vi(T.log_density,2,grad_log_density=T.grad_log_density); E=errors(F,*T.truth());assert F['success']; assert E[0]<1e-6;assert E[1]<1e-6
    if family!='gaussian': assert E[2]>1e-3

def test_fixed_and_full():
    T=Target('bounded_odd',.2); F=fit_vi(T.log_density,2,fixed=True,grad_log_density=T.grad_log_density); G=fit_vi(T.log_density,2,grad_log_density=T.grad_log_density);np.testing.assert_allclose(F['S'],np.eye(2));assert G['objective']<=F['objective']+1e-8

def test_generic_density():
    T=Target('gaussian',0); F=fit_vi(T.log_density,2); assert max(errors(F,*T.truth()))<1e-5

def test_defects():
    assert Target('bounded_odd',.2).defects()==(.2,.2);assert Target('bounded_even',.2).defects()==(0.,.2);assert np.isinf(Target('skew_normal',2).defects()[0])
@pytest.mark.parametrize('family',['bounded_odd','bounded_even'])
def test_bound(family):
    T=Target(family,.01);F=fit_vi(T.log_density,2,grad_log_density=T.grad_log_density); e=errors(F,*T.truth()); b=bounded_reference_bounds(T); assert e[0]<=b[0]+1e-7;assert e[1]<=b[1]+1e-7
