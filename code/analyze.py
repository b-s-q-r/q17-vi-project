"""Reproduce Bryan's diagnostic analysis from the supplied v3 fits.

Run from any directory: python code/analyze.py
Optional BRYAN_EXTRA_PYTHONPATH points to an external dependency directory.
No VI models are refitted; original data remain in sources/samarth/results.
"""
from pathlib import Path
import os, sys, json, hashlib, platform

if os.environ.get('BRYAN_EXTRA_PYTHONPATH'):
    sys.path.insert(0, os.environ['BRYAN_EXTRA_PYTHONPATH'])
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'sources'/'samarth'))
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import scipy
from q17.group import skew, perturb, mixture, CorrTarget
from q17.core import corr
from diagnostics import q_reflection, fixed_rotation_2d, target_skewness_1d

SEEDS = (1703, 1704, 1705)
N = 20000
DATA = ROOT/'data'
VALID = ROOT/'validation'
DATA.mkdir(exist_ok=True); VALID.mkdir(exist_ok=True)
SOURCE = ROOT/'sources'/'samarth'/'results'


def target(row):
    family, p = row.family, row.parameter
    if family == 'skew_normal_1d':
        return skew([p])[0]
    if family == 'skew_normal_2d':
        return skew(p*np.array([3., -1.]), np.array([[1., .5], [.5, 2.]]))[0]
    if family in ('tanh', 'rational_cubic'):
        return perturb(family, p)[0]
    if family == 'gaussian_mixture':
        return mixture(p)[0]
    return CorrTarget(family, p).log


def clean_json(value):
    if isinstance(value, dict):
        return {str(k):clean_json(v) for k,v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(v) for v in value]
    if isinstance(value, np.generic):
        return clean_json(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def ranks(df):
    records = []
    for fam in ('skew_normal_1d', 'tanh', 'rational_cubic', 'skew_normal_2d', 'A', 'B', 'D'):
        g = df[(df.family == fam) & (df.parameter > 0)].copy()
        is_mean = fam not in ('A', 'B', 'D')
        scores = ['analysis_reflection_p90'] if is_mean else ['analysis_rotation_p90']
        if is_mean and g.dimension.iloc[0] == 1:
            scores += ['target_abs_skewness']
        endpoints = ['analysis_mean_l2', 'analysis_mean_rms_sd'] if is_mean else ['analysis_corr_error']
        if is_mean:
            keep = g.analysis_mean_l2 > np.maximum(1e-10, 5*g.mean_method_disagreement)
            screen_label = 'error_gt_max_1e-10_or_5x_method_disagreement'
        else:
            keep = g.analysis_corr_error > g.numerical_tolerance
            screen_label = 'error_gt_source_bound_check_tolerance'
        for scope, block in [('all_positive_settings', g), (screen_label, g[keep])]:
            for score in scores:
                for endpoint in endpoints:
                    valid = block[[score,endpoint]].dropna()
                    rho = float(spearmanr(valid[score],valid[endpoint]).statistic) if len(valid)>=3 and valid[score].nunique()>1 and valid[endpoint].nunique()>1 else np.nan
                    seed_rhos=[]
                    if 'reflection' in score or 'rotation' in score:
                        prefix = 'reflection' if 'reflection' in score else 'rotation'
                        for seed in SEEDS:
                            x=block[f'{prefix}_p90_seed_{seed}']
                            if len(block)>=3 and x.nunique()>1 and block[endpoint].nunique()>1:
                                seed_rhos.append(float(spearmanr(x,block[endpoint]).statistic))
                    records.append(dict(family=fam,scope=scope,diagnostic=score,endpoint=endpoint,n=len(valid),spearman_rho=rho,
                                        seed_rho_min=min(seed_rhos) if seed_rhos else np.nan,seed_rho_max=max(seed_rhos) if seed_rhos else np.nan))
    return pd.DataFrame(records)


def run():
    df=pd.read_csv(SOURCE/'experiments.csv',float_precision='round_trip')
    mats=json.loads((SOURCE/'matrices.json').read_text())
    matrices={m['case_id']:m for m in mats}
    assert len(df)==66 and df.case_id.is_unique and set(df.case_id)==set(matrices)
    diagnostic_copy=pd.read_csv(SOURCE/'diagnostic_analysis.csv',float_precision='round_trip')
    pd.testing.assert_frame_equal(df,diagnostic_copy)
    output=[]; seed_rows=[]; skew_cache={}
    source_checks={'mean_error_max_difference':0.,'correlation_error_max_difference':0.,
                   'reflection_p90_max_difference':0.,'rotation_p90_max_difference':0.,'target_skewness_max_difference':0.}
    for _, row in df.iterrows():
        item=matrices[row.case_id]
        mu0=np.asarray(item['mu_vi']); S0=np.asarray(item['cov_vi'])
        mu_true=np.asarray(item['mu_true']); Strue=np.asarray(item['cov_true']); sd=np.sqrt(np.diag(Strue))
        assert np.min(np.linalg.eigvalsh(S0))>0 and np.min(np.linalg.eigvalsh(Strue))>0
        source_checks['mean_error_max_difference']=max(source_checks['mean_error_max_difference'],abs(np.linalg.norm(mu0-mu_true)-row.mean_error_l2))
        if row.dimension>1:
            source_checks['correlation_error_max_difference']=max(source_checks['correlation_error_max_difference'],abs(np.linalg.norm(corr(S0)-corr(Strue))-row.corr_error_fro))
        log=target(row)
        original=q_reflection(log,mu0,S0,N,SEEDS[0])
        source_checks['reflection_p90_max_difference']=max(source_checks['reflection_p90_max_difference'],abs(original['p90']-row.q_reflection_p90))
        mu,S=mu0.copy(),S0.copy()
        estimator='source full-covariance fit'
        if row.dimension==1 and row.family in ('skew_normal_1d','tanh','rational_cubic'):
            assert bool(row.adaptive_stationary_ok)
            mu=np.array([row.adaptive_mu]); S=np.array([[row.adaptive_sd**2]])
            estimator='saved adaptive mean-and-scale stationarity solution'
        e=mu-mu_true
        rec=row.to_dict()
        rec.update(analysis_mean_l2=float(np.linalg.norm(e)),analysis_signed_mean_0=float(e[0]),
                   analysis_mean_rms_sd=float(np.sqrt(np.mean((e/sd)**2))),analysis_mu_0=float(mu[0]),analysis_sd_0=float(np.sqrt(S[0,0])),
                   mean_estimator=estimator,mean_source_change=float(np.linalg.norm(mu-mu0)),
                   mean_method_disagreement=float(max(np.linalg.norm(mu-mu0),row.quad_mean_diff)),
                   exact_symmetry_baseline=bool(row.parameter==0),target_abs_skewness=np.nan,target_signed_skewness=np.nan,
                   skewness_method='not used for multivariate cases')
        if row.family in ('A','B'):
            rec['analysis_corr_error']=row.benchmark_truth_corr_error
            rec['correlation_estimator']='analytic Gaussian VI covariance benchmark, quadrature target covariance'
        elif row.family=='C':
            rec['analysis_corr_error']=0.
            rec['correlation_estimator']='exact elliptical-symmetry result'
        else:
            rec['analysis_corr_error']=row.corr_error_fro
            rec['correlation_estimator']='source numerical full-covariance fit'
        for seed in SEEDS:
            score=q_reflection(log,mu,S,N,seed)
            rec[f'reflection_p90_seed_{seed}']=score['p90']
            seed_rows.append(dict(case_id=row.case_id,family=row.family,parameter=row.parameter,diagnostic='reflection',seed=seed,n=N,p90=score['p90']))
            if row.family in ('A','B','C','D'):
                rotate=fixed_rotation_2d(CorrTarget(row.family,row.parameter).W,N,seed)
                rec[f'rotation_p90_seed_{seed}']=rotate['rotation_p90']
                seed_rows.append(dict(case_id=row.case_id,family=row.family,parameter=row.parameter,diagnostic='rotation',seed=seed,n=N,p90=rotate['rotation_p90']))
                if seed==SEEDS[0]:
                    source_checks['rotation_p90_max_difference']=max(source_checks['rotation_p90_max_difference'],abs(rotate['rotation_p90']-row.rotation_fixed_p90))
        rec['analysis_reflection_p90']=rec['reflection_p90_seed_1703']
        rec['analysis_rotation_p90']=rec.get('rotation_p90_seed_1703',np.nan)
        if row.dimension==1:
            key=(row.family,row.parameter)
            if key not in skew_cache:
                quadrature=target_skewness_1d(log,mu_true[0],sd[0])
                estimate=quadrature['skewness']; method='adaptive quadrature using supplied target moments'
                if row.family=='skew_normal_1d':
                    estimate=row.skewness; method='analytic skew-normal third central moment'
                elif row.family=='gaussian_mixture':
                    weights=np.array([row.parameter,1-row.parameter]); offsets=np.array([-3.,3.])-mu_true[0]
                    estimate=float(weights@(offsets**3+3*offsets)/sd[0]**3); method='analytic Gaussian-mixture third central moment'
                difference=abs(estimate-quadrature['skewness'])
                source_checks['target_skewness_max_difference']=max(source_checks['target_skewness_max_difference'],difference)
                skew_cache[key]=(estimate,method,quadrature['integration_error_estimate'])
            estimate,method,quad_error=skew_cache[key]
            rec.update(target_abs_skewness=abs(estimate),target_signed_skewness=estimate,skewness_method=method,skewness_quad_error_estimate=quad_error)
        output.append(rec)
    derived=pd.DataFrame(output)
    for name in ('reflection','rotation'):
        cols=[f'{name}_p90_seed_{s}' for s in SEEDS]
        derived[f'{name}_seed_min']=derived[cols].min(axis=1)
        derived[f'{name}_seed_max']=derived[cols].max(axis=1)
        median=derived[cols].median(axis=1)
        derived[f'{name}_seed_relative_range']=np.where(median>1e-10,(derived[f'{name}_seed_max']-derived[f'{name}_seed_min'])/median,np.nan)
    assert source_checks['mean_error_max_difference']<1e-12
    assert source_checks['correlation_error_max_difference']<1e-12
    assert source_checks['reflection_p90_max_difference']<1e-10
    assert source_checks['rotation_p90_max_difference']<1e-10
    assert source_checks['target_skewness_max_difference']<1e-8
    derived.to_csv(DATA/'analysis_cases.csv',index=False)
    pd.DataFrame(seed_rows).to_csv(DATA/'diagnostic_seed_checks.csv',index=False)
    rank_table=ranks(derived);rank_table.to_csv(DATA/'diagnostic_rank_summary.csv',index=False)
    corrdata=derived[derived.owner=='Correlation'].copy()
    finite=corrdata[np.isfinite(corrdata.elliptical_defect_upper)].copy()
    positive=finite[finite.elliptical_defect_upper>0].copy()
    positive['bound_to_error_ratio']=positive.theorem_corr_bound/positive.analysis_corr_error
    positive.to_csv(DATA/'positive_finite_bounds.csv',index=False)
    # Source high precision cases plus the earlier independently executed extension.
    hp=json.loads((SOURCE/'high_precision.json').read_text())
    extra=json.loads((VALID/'high_precision_recomputed.json').read_text())['rows']
    by_a={str(r['a']):dict(r,provenance='Samarth 45-digit computation') for r in hp}
    for r in extra:
        by_a[str(r['a'])]=dict(r,provenance='independently rerun; a=0.0125 added during review')
    hpdata=pd.DataFrame(sorted(by_a.values(),key=lambda r:float(r['a'])))
    for column in ['a','signed_error','error_over_a7']:hpdata[column]=hpdata[column].astype(float)
    hpdata['abs_error']=hpdata.signed_error.abs()
    hpdata.to_csv(DATA/'high_precision_scaling.csv',index=False)
    def subset(fam,p):return derived[(derived.family==fam)&(derived.parameter==p)].iloc[0]
    B2,B4=subset('B',2),subset('B',4)
    nd1,nd2=subset('skew_normal_2d',1),subset('skew_normal_2d',2)
    sn3,sn5=subset('skew_normal_1d',3),subset('skew_normal_1d',5)
    def fit_slope(block,x,y):return float(np.polyfit(np.log(block[x]),np.log(block[y]),1)[0])
    skewdata=derived[derived.family=='skew_normal_1d']
    def shape_slope(values):return fit_slope(skewdata[skewdata.parameter.isin(values)],'parameter','analysis_mean_l2')
    k=np.sqrt(2/np.pi); coefficient=k**3*(2*k*k-1)*(3*k*k-2)/3
    mainr=rank_table[(rank_table.scope=='all_positive_settings') & rank_table.endpoint.isin(['analysis_mean_l2','analysis_corr_error'])]
    summary=dict(
        n_cases=len(derived),family_counts=derived.groupby('family').size().to_dict(),seeds=list(SEEDS),samples_per_seed=N,
        source_reproduction=source_checks,adaptive_mean_changes={'max':derived.mean_source_change.max(),'nonzero_cases':int((derived.mean_source_change>0).sum())},
        rank_correlations=mainr.to_dict('records'),
        seed_relative_range_by_family=derived.groupby('family')[['reflection_seed_relative_range','rotation_seed_relative_range']].max().to_dict('index'),
        mean_error_definition='RMS across coordinates of (selected VI mean - target mean) / target marginal SD; raw L2 also retained',
        slope_original_range=shape_slope([.2,.3,.4,.6,.8]),slope_nearer_zero=shape_slope([.05,.075,.1,.15,.2]),
        slope_high_precision_smallest=fit_slope(hpdata[hpdata.a<=.05],'a','abs_error'),seventh_order_coefficient=coefficient,
        bounds=dict(finite=len(finite),exact_zero=int((finite.elliptical_defect_upper==0).sum()),positive_finite=len(positive),
                    positive_nontrivial=int(positive.bound_nontrivial.sum()),positive_capped=int((~positive.bound_nontrivial.astype(bool)).sum()),
                    positive_ratio_min=positive.bound_to_error_ratio.min(),positive_ratio_max=positive.bound_to_error_ratio.max()),
        examples=dict(B2={'rotation':B2.analysis_rotation_p90,'error':B2.analysis_corr_error},B4={'rotation':B4.analysis_rotation_p90,'error':B4.analysis_corr_error},
                      B_error_change_pct=100*(B4.analysis_corr_error/B2.analysis_corr_error-1),
                      nd1={'reflection':nd1.analysis_reflection_p90,'mean_l2':nd1.analysis_mean_l2},nd2={'reflection':nd2.analysis_reflection_p90,'mean_l2':nd2.analysis_mean_l2},
                      nd_mean_change_pct=100*(nd2.analysis_mean_l2/nd1.analysis_mean_l2-1),
                      skew3={'reflection':sn3.analysis_reflection_p90,'mean_l2':sn3.analysis_mean_l2},skew5={'reflection':sn5.analysis_reflection_p90,'mean_l2':sn5.analysis_mean_l2},
                      a10=subset('skew_normal_1d',10)[['analysis_mean_l2','analysis_mean_rms_sd','true_sd_0','analysis_sd_0']].to_dict()),
        perturbations=derived[(derived.family.isin(['tanh','rational_cubic'])) & (derived.parameter.isin([.001,.01,.2]))][['family','parameter','analysis_mean_l2','analysis_signed_mean_0','first_order_coefficient','ratio_observed','defect_leading_term','curvature_leading_term']].to_dict('records'),
        mixture=derived[derived.family=='gaussian_mixture'][['parameter','init_mu','analysis_mu_0','true_mean_0','objective','analysis_mean_l2','analysis_mean_rms_sd','analysis_reflection_p90','target_abs_skewness']].to_dict('records'),
        correlation_max_reflection=corrdata.analysis_reflection_p90.max(),C_max_numerical_corr_residual=derived[derived.family=='C'].corr_error_fro.max(),
        max_p90_change_from_refined_fit=float((derived.analysis_reflection_p90-derived.q_reflection_p90).abs().max()),
        environment={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'pandas':pd.__version__})
    (DATA/'analysis_summary.json').write_text(json.dumps(clean_json(summary),indent=2,allow_nan=False),encoding='utf-8')
    provenance={str(p.relative_to(ROOT)):{'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size} for p in sorted((ROOT/'sources').rglob('*')) if p.is_file() and '__pycache__' not in str(p)}
    (VALID/'source_manifest.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
    print(json.dumps(clean_json(summary),indent=2),flush=True)
    return derived,hpdata,rank_table


if __name__=='__main__':
    cases,hp,ranks_table=run()
    if '--no-plots' not in sys.argv:
        from plot_results import make_figures
        make_figures(cases,hp,ranks_table,ROOT)
