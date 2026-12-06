"""Reproduce v3 group experiments. No R or network required."""
import argparse,json,platform,sys
from pathlib import Path
import numpy as np,pandas as pd,scipy
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.stats import norm
from q17.core import fit_vi,errors,corr
from q17.group import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SEED=1703; N=20000

def run(out):
    out.mkdir(exist_ok=True,parents=True); rows=[]; mats=[]; perturb_rows=[]; skew_rows=[]; mixture_rows=[]
    rng=np.random.default_rng(SEED); y,yr=fixed_rotation_draws(N,SEED)
    def record(owner,family,e,log,grad,mu,S,fit,alt,**extras):
        d=len(mu); me,ce,ve=errors(fit,mu,S); fid=f'{owner}-{family}-{e:g}-{len(rows):03d}'
        qdiff=np.linalg.norm(fit['mu']-alt['mu']); cdiff=np.linalg.norm(corr(fit['S'])-corr(alt['S']),'fro'); sdiff=np.linalg.norm(fit['S']-alt['S'],'fro')
        rr=np.random.default_rng(SEED); zz=rr.normal(size=(N,d)); xx=fit['mu']+zz@np.linalg.cholesky(fit['S']).T; refl=np.abs(log(xx)-log(2*fit['mu']-xx))
        row=dict(case_id=fid,owner=owner,family=family,parameter=e,dimension=d,base='standard Gaussian',fit_mode='full',mean_error_l2=me,corr_error_fro=ce if d>1 else np.nan,cov_error_fro=ve,objective=fit['objective'],optimizer_success=fit['success'],gradient_max=fit['gradient_max'],iterations=fit['nit'],quad_mean_diff=qdiff,quad_corr_diff=cdiff if d>1 else np.nan,quad_cov_diff=sdiff,diagnostic_seed=SEED,diagnostic_n=N,q_reflection_p90=np.quantile(refl,.9),q_reflection_mean=refl.mean(),true_mean_0=mu[0],vi_mean_0=fit['mu'][0],signed_mean_error_0=fit['mu'][0]-mu[0],true_sd_0=np.sqrt(S[0,0]),vi_sd_0=np.sqrt(fit['S'][0,0]),true_corr_01=corr(S)[0,1] if d>1 else np.nan,vi_corr_01=corr(fit['S'])[0,1] if d>1 else np.nan,**extras)
        rows.append(row);mats.append(dict(case_id=fid,mu_true=mu.tolist(),mu_vi=fit['mu'].tolist(),cov_true=S.tolist(),cov_vi=fit['S'].tolist(),optimizer_message=fit['message']));return row
    def fitpair(log,grad,d,init=None,lo=80,hi=120):
        F=fit_vi(log,d,hi,init=init,grad_log_density=grad);G=fit_vi(log,d,lo,init=init,grad_log_density=grad);return F,G
    # Mean's 1D sweep and requested small-shape fit. Adaptive stationarity is independent of GH optimizer.
    alphas=sorted(set([0,.25,.5,1,2,3,5,7,10,.2,.3,.4,.6,.8,.05,.075,.1,.15]))
    def skew_stationary(a,adaptive=True):
        log,g,mu,S=skew([a]); return fit_1d_stationary(log,g,[mu[0],np.log(np.sqrt(S[0,0]))],order=480,adaptive=adaptive)
    for a in alphas:
        log,g,mu,S=skew([a]);init=np.r_[mu,np.sqrt(S[0,0])]; F,G=fitpair(log,g,1,init,120,480)
        m,s,res,ok=skew_stationary(a); mh,sh,rh,okh=skew_stationary(a,False)
        # Evaluate adaptive solution objective with high-order rule (KL uses normalized target).
        z,w=normal_rule(1,480); obj=-w@log(m+s*z)-np.log(s); kl=max(0,obj-.5*np.log(2*np.pi*np.e)); b=a/np.sqrt(1+a*a)*np.sqrt(2/np.pi); sk=(4-np.pi)/2*b**3/(1-b*b)**1.5
        original=F.copy(); F=dict(F,mu=np.array([m]),S=np.array([[s*s]]),objective=float(obj),gradient_max=res,success=F['success'] and ok,message='Generic optimizer then adaptive stationarity refinement'); G=dict(G,mu=np.array([mh]),S=np.array([[sh*sh]])); row=record('Mean','skew_normal_1d',a,log,g,mu,S,F,G,primary_solver='adaptive stationarity after generic optimization',generic_optimizer_mu=original['mu'][0],generic_optimizer_gradient_max=original['gradient_max'],defect_even_upper=0 if a==0 else np.inf,defect_even_kind='exact',candidate_center='0',skewness=sk,adaptive_mu=m,adaptive_sd=s,adaptive_signed_error=m-mu[0],adaptive_residual=res,adaptive_stationary_ok=ok,gh480_stationary_mu_diff=abs(mh-m),optimizer_to_adaptive_mu_diff=abs(original['mu'][0]-m),kl=kl,kl_mean_bound=np.sqrt(2*kl),error_over_sd=(m-mu[0])/np.sqrt(S[0,0])); skew_rows.append(row.copy())
    ss=pd.DataFrame(skew_rows); sign=brentq(lambda a:skew_stationary(a)[0]-skew([a])[2][0],5,7,xtol=1e-10)
    def slope(vals):
        g=ss[ss.parameter.isin(vals)];return float(np.polyfit(np.log(g.parameter),np.log(np.abs(g.adaptive_signed_error)),1)[0])
    # Perturbation first-order coefficients use independent adaptive quadrature, not fitted slope.
    _,_,_,_,W0=perturb('tanh',0); Vs=lambda x:x*x/2+x**4/12; Z0,_,_=moment1(Vs); s0=np.sqrt((np.sqrt(5)-1)/2); p0=lambda x:np.exp(-Vs(x))/Z0;q0=lambda x:norm.pdf(x,scale=s0)
    integ=lambda f:quad(f,-np.inf,np.inf,epsabs=2e-11,epsrel=2e-11,limit=400)[0]
    D=integ(lambda x:abs(x)*abs(p0(x)-q0(x)))
    for kind in ['tanh','rational_cubic']:
        _,_,_,_,W=perturb(kind,0); coef=integ(lambda x:x*W(x)*(p0(x)-q0(x))); weighted=integ(lambda x:abs(x*W(x))*abs(p0(x)-q0(x)))
        for e in [0,.001,.01,.05,.1,.2]:
            log,g,mu,S,_=perturb(kind,e);F,G=fitpair(log,g,1,[0,s0],120,240); m,s,res,ok=fit_1d_stationary(log,g,[0,np.log(s0)],adaptive=True)
            row=record('Mean',kind,e,log,g,mu,S,F,G,defect_even_upper=e if kind=='tanh' else (0 if e==0 else np.inf),defect_even_kind='exact',candidate_center='0',adaptive_mu=m,adaptive_sd=s,adaptive_signed_error=m-mu[0],adaptive_residual=res,adaptive_stationary_ok=ok,first_order_coefficient=coef,first_order_prediction=e*coef,first_order_residual=m-mu[0]-e*coef,ratio_observed=(m-mu[0])/e if e else np.nan,weighted_leading_term=e*weighted,defect_leading_term=e*D if kind=='tanh' else np.nan,curvature_leading_term=e*(1+np.sqrt(2/np.pi)) if kind=='tanh' else np.nan,leading_term_not_global=True);perturb_rows.append(row.copy())
    C=np.array([[1,.5],[.5,2]]); a=np.array([3.,-1.]); nd_rows=[]
    for scale in [0,.25,.5,1,2]:
        log,g,mu,S=skew(scale*a,C); F,G=fitpair(log,g,2,lo=100,hi=180); row=record('Mean','skew_normal_2d',scale,log,g,mu,S,F,G,defect_even_upper=0 if scale==0 else np.inf,defect_even_kind='exact at origin',candidate_center='[0,0]');nd_rows.append(row)
    delta=C@a/np.sqrt(1+a@C@a); rng=np.random.default_rng(0); sample=rng.multivariate_normal([0,0],C-np.outer(delta,delta),400000)+np.abs(rng.normal(size=400000))[:,None]*delta; _,_,mu,S=skew(a,C); mc=dict(seed=0,n=400000,analytic_mean=mu.tolist(),sample_mean=sample.mean(axis=0).tolist(),analytic_cov=S.tolist(),sample_cov=np.cov(sample.T).tolist(),mean_mc_se=(np.sqrt(np.diag(S)/len(sample))).tolist()); (out/'nd_moment_check.json').write_text(json.dumps(mc,indent=2))
    for w in [.5,.7]:
        log,g,mu,S=mixture(w)
        for start in [-3,0,3]:
            F,G=fitpair(log,g,1,[start,1],240,480)
            row=record('Mean','gaussian_mixture',w,log,g,mu,S,F,G,init_mu=start,defect_even_upper=0 if w==.5 else abs(np.log(w/(1-w)))/2,defect_even_kind='exact at origin',candidate_center='0',outside_log_concave_class=True);mixture_rows.append(row.copy())
    # Correlation: optimize FULL matrix in x coordinates. Compare independent analytic benchmarks, not use as initialization.
    cases={'A':[0,.0001,.001,.01,.05,.1,.5,.9],'B':[0,.05,.1,.5,1,2,4],'C':[0,.1,.5,1,2],'D':[0,.01,.05,.1,.5]}; corr_rows=[]
    for f,es in cases.items():
        for e in es:
            T=CorrTarget(f,e);mu,S=T.truth(240);_,S2=T.truth(320,tol=2e-10); hi=320 if f=='D' else 160; lo=160 if f=='D' else 80; F,G=fitpair(T.log,T.grad,2,lo=lo,hi=hi); H=fit_vi(T.log,2,hi,init=[.3,-.2,1.3,.2,.8],grad_log_density=T.grad)
            cert=T.defect(); bound=corr_bound(cert); bench=T.benchmark(); sc=np.abs(T.W(y)-T.W(yr)); re=np.abs(T.W(y)-T.W(-y)); err=errors(F,mu,S)[1]; truthdiff=np.linalg.norm(S-S2,'fro'); initdiff=max(np.linalg.norm(F['mu']-H['mu']),np.linalg.norm(F['S']-H['S'],'fro')); tol=max(1e-7,5*np.linalg.norm(corr(F['S'])-corr(G['S']),'fro'),5*np.linalg.norm(corr(S)-corr(S2),'fro'),5*np.linalg.norm(corr(F['S'])-corr(H['S']),'fro'))
            row=record('Correlation',f,e,T.log,T.grad,mu,S,F,G,defect_even_upper=0.,defect_even_kind='exact',elliptical_defect_upper=cert,elliptical_defect_kind='infinite' if np.isinf(cert) else ('exact zero' if cert==0 else 'analytic upper bound'),candidate_center='[0,0]',candidate_shape='[[1.5,0.5],[0.5,1.5]]',candidate_root=json.dumps(L.tolist()),theorem_corr_bound=bound,bound_nontrivial=bound<2*np.sqrt(2),bound_check_numerical=bool(err<=bound+tol),numerical_tolerance=tol,objective_gap_certified=False,rotation_fixed_p90=np.quantile(sc,.9),rotation_fixed_mean=sc.mean(),rotation_fixed_sample_max=sc.max(),reflection_fixed_p90=np.quantile(re,.9),truth_cov_sensitivity=truthdiff,truth_quad_tolerance=2e-12 if f!='D' else np.nan,truth_quad_order=240 if f=='D' else np.nan,truth_truncation=45 if f=='D' else np.nan,vi_order=hi,benchmark_cov_diff=np.linalg.norm(F['S']-bench,'fro') if bench is not None else np.nan,benchmark_corr_diff=np.linalg.norm(corr(F['S'])-corr(bench),'fro') if bench is not None else np.nan,benchmark_truth_corr_error=np.linalg.norm(corr(bench)-corr(S),'fro') if bench is not None else np.nan,init_sensitivity=initdiff,alternate_success=H['success']);corr_rows.append(row.copy());mats[-1]['gaussian_benchmark_cov']=bench.tolist() if bench is not None else None
    df=pd.DataFrame(rows);df.to_csv(out/'experiments.csv',index=False);(out/'matrices.json').write_text(json.dumps(mats,indent=2)); cc=pd.DataFrame(corr_rows);pp=pd.DataFrame(perturb_rows);mm=pd.DataFrame(mixture_rows); ss.to_csv(out/'mean_skew_normal.csv',index=False);pp.to_csv(out/'mean_perturbation.csv',index=False);mm.to_csv(out/'mean_mixture.csv',index=False);cc.to_csv(out/'correlation_correlation.csv',index=False)
    # Dataset for Diagnostic, columns explicitly separate analytic certificates from empirical scores.
    df.to_csv(out/'diagnostic_analysis.csv',index=False)
    summary=dict(group_cases=len(df),mean_cases=int((df.owner=='Mean').sum()),correlation_cases=len(cc),optimizer_success=int(df.optimizer_success.sum()),mean_small_slope_source_range=slope([.2,.3,.4,.6,.8]),mean_small_slope_nearer_zero=slope([.05,.075,.1,.15,.2]),mean_sign_root=sign,mean_a10_relative_error=float(ss.loc[ss.parameter==10,'error_over_sd'].iloc[0]),mean_a10_vi_sd=float(ss.loc[ss.parameter==10,'adaptive_sd'].iloc[0]),mean_a10_true_sd=float(ss.loc[ss.parameter==10,'true_sd_0'].iloc[0]),tanh_coefficient=float(pp.loc[pp.family=='tanh','first_order_coefficient'].iloc[0]),rational_coefficient=float(pp.loc[pp.family=='rational_cubic','first_order_coefficient'].iloc[0]),D_p0q0=D,correlation_finite_checks=int(np.isfinite(cc.elliptical_defect_upper).sum()),correlation_all_bound_checks=int(cc.bound_check_numerical.sum()),correlation_nontrivial_checks=int(cc.bound_nontrivial.sum()),correlation_benchmark_max=float(cc.benchmark_cov_diff.max()),correlation_C_corr_max=float(cc.loc[cc.family=='C','corr_error_fro'].max()),correlation_max_mean_error=float(cc.mean_error_l2.max()),correlation_max_quad_cov_diff=float(cc.quad_cov_diff.max()),max_adaptive_residual=float(df.adaptive_residual.max()),python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform())
    (out/'summary.json').write_text(json.dumps(summary,indent=2)); print(json.dumps(summary,indent=2)); plots(out,ss,pp,mm,cc)

def plots(out,ss,pp,mm,cc):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':120})
    def save(fig,name):fig.tight_layout();fig.savefig(out/(name+'.png'),dpi=190,bbox_inches='tight');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.5,4.6));g=ss[ss.parameter>0];ax.loglog(g.parameter,abs(g.adaptive_signed_error),'o-',label='Absolute mean error'); x=np.array([.05,.2]);k=abs(g.loc[g.parameter==.1,'adaptive_signed_error'].iloc[0])/.1**6;ax.loglog(x,k*x**6,'--',label=r'Reference $a^6$'); k7=abs(g.loc[g.parameter==.1,'adaptive_signed_error'].iloc[0])/.1**7; ax.loglog(x,k7*x**7,':',label=r'Reference $a^7$');ax.set(xlabel='Skew-normal shape a',ylabel='Absolute mean error',title='Small-skewness scaling');ax.legend();ax.grid(alpha=.2);save(fig,'mean_skew_scaling')
    fig,ax=plt.subplots(figsize=(7.5,4.6));ax.plot(ss.parameter,ss.adaptive_signed_error,'o-');ax.axhline(0,color='gray',ls='--');ax.set(xlabel='Skew-normal shape a',ylabel='VI mean − true mean',title='Signed mean error is not monotone');ax.grid(alpha=.2);save(fig,'mean_signed_error')
    fig,ax=plt.subplots(figsize=(7.5,4.6));
    for name,g in pp[pp.parameter>0].groupby('family'):
        ax.plot(g.parameter,g.ratio_observed,'o-',label=name+' observed');ax.axhline(g.first_order_coefficient.iloc[0],ls='--',label=name+' first order')
    ax.set(xlabel='Perturbation ε',ylabel='Signed mean error / ε',title='First-order perturbation predictions');ax.legend(fontsize=9);ax.grid(alpha=.2);save(fig,'mean_perturbation')
    fig,ax=plt.subplots(figsize=(7.5,4.6));
    for f,g in cc.groupby('family'):ax.plot(g.parameter,g.corr_error_fro,'o-',label=f)
    ax.set(xscale='symlog',xlabel='Family-specific perturbation ε',ylabel='Correlation error (Frobenius)',title='Correlation recovery under symmetry violations');ax.set_xscale('symlog',linthresh=.0001);ax.legend();ax.grid(alpha=.2);save(fig,'correlation_corr_error')
    fig,ax=plt.subplots(figsize=(7.5,4.6));
    for f,g in cc[cc.family.isin(['A','D'])].groupby('family'):
        g=g[g.elliptical_defect_upper>0];ax.loglog(g.elliptical_defect_upper,g.corr_error_fro,'o-',label=f+' observed');ax.loglog(g.elliptical_defect_upper,g.theorem_corr_bound,'--',label=f+' bound')
    ax.set(xlabel='Analytic defect upper bound',ylabel='Frobenius error / theoretical bound',title='Finite-defect numerical checks');ax.legend();ax.grid(alpha=.2);save(fig,'correlation_bounds')
    fig,ax=plt.subplots(figsize=(7.5,4.6));
    for f,g in cc.groupby('family'):ax.scatter(g.rotation_fixed_p90,g.corr_error_fro,label=f)
    ax.set(xlabel='Fixed-reference rotation discrepancy (90th percentile)',ylabel='Correlation error',title='Exploratory diagnostic, not a certificate');ax.legend();ax.grid(alpha=.2);save(fig,'correlation_diagnostics')
    fig,ax=plt.subplots(figsize=(7.5,4.6));
    for w,g in mm.groupby('parameter'):ax.scatter(g.init_mu,g.vi_mean_0,label=f'w={w}');ax.axhline(g.true_mean_0.iloc[0],ls='--',alpha=.5)
    ax.set(xlabel='Initial mean',ylabel='Fitted mean',title='Non-log-concave mixture: initialization sensitivity');ax.legend();ax.grid(alpha=.2);save(fig,'mean_mixtures')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',default='results');args=p.parse_args();run(Path(args.out))
