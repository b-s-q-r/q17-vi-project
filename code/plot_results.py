"""Publication-ready static figures for the diagnostic comparisons."""
from pathlib import Path
import json, os, sys
if os.environ.get('BRYAN_EXTRA_PYTHONPATH'):
    sys.path.insert(0, os.environ['BRYAN_EXTRA_PYTHONPATH'])
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from scipy.stats import norm

COLORS={'skew_normal_1d':'#3264C8','tanh':'#087F8C','rational_cubic':'#A05A12','skew_normal_2d':'#8253A2',
        'A':'#3264C8','B':'#A05A12','C':'#087F8C','D':'#8253A2'}
NAVY='#203047'; GRAY='#637184'; ORANGE='#BF6224'
NAMES={'skew_normal_1d':'1D skew-normal','tanh':'Bounded tanh perturbation','rational_cubic':'Rational-cubic perturbation',
       'skew_normal_2d':'2D skew-normal','A':'A · Bounded cosine','B':'B · Coordinate quartic','C':'C · Radial quartic','D':'D · Shifted radial potential'}


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'axes.titleweight':'bold',
                         'axes.labelsize':10,'axes.labelcolor':NAVY,'text.color':NAVY,'axes.edgecolor':'#AFB8C3',
                         'xtick.color':GRAY,'ytick.color':GRAY,'axes.spines.top':False,'axes.spines.right':False,
                         'grid.color':'#DDE3E9','grid.alpha':.7,'grid.linewidth':.6,'axes.axisbelow':True,
                         'legend.frameon':False,'savefig.facecolor':'white','svg.fonttype':'none'})


def finish(fig,root,name,title,subtitle,footer='',top=.87,bottom=.09):
    heading=fig.suptitle(title,x=.055,y=.99,ha='left',fontsize=16,fontweight='bold',color=NAVY)
    heading.set_in_layout(False)
    fig.text(.055,.94,subtitle,ha='left',va='top',fontsize=10,color=GRAY)
    if footer: fig.text(.055,.018,footer,ha='left',va='bottom',fontsize=9,color=GRAY)
    fig.tight_layout(rect=(.025,bottom,.995,top),h_pad=2.2,w_pad=2.2)
    heading.set_in_layout(True)  # Include the heading in the saved tight bounding box.
    for ext in ('png','svg'):
        fig.savefig(root/'figures'/f'{name}.{ext}',dpi=220,bbox_inches='tight')
    plt.close(fig)


def curve(ax,g,x,y,color):
    ax.plot(g[x],g[y],'-o',color=color,lw=1.7,ms=4.5)
    ax.grid(True)
    ax.set_xlim(left=0); ax.set_ylim(0,1.20*float(g[y].max()) or 1)


def label_point(ax,g,param,x,y,text,offset=(6,6)):
    r=g[g.parameter==param].iloc[0]
    ax.annotate(text,(r[x],r[y]),xytext=offset,textcoords='offset points',fontsize=9,color=COLORS.get(r.family,NAVY))


def make_figures(df,hp,ranks,root):
    root=Path(root);(root/'figures').mkdir(exist_ok=True)
    style();d=df.copy();d['mean_error_pct']=100*d.analysis_mean_rms_sd
    summary=json.loads((root/'data'/'analysis_summary.json').read_text())
    # 1. Within-family reflection comparisons, with three-seed horizontal ranges.
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for ax,fam in zip(axes.ravel(),['skew_normal_1d','tanh','rational_cubic','skew_normal_2d']):
        g=d[d.family==fam].sort_values('parameter')
        curve(ax,g,'analysis_reflection_p90','mean_error_pct',COLORS[fam])
        ax.errorbar(g.analysis_reflection_p90,g.mean_error_pct,
                    xerr=np.array([np.maximum(0,g.analysis_reflection_p90-g.reflection_seed_min),np.maximum(0,g.reflection_seed_max-g.analysis_reflection_p90)]),
                    fmt='none',color=COLORS[fam],alpha=.4,capsize=2,lw=1)
        ax.set(title=NAMES[fam],xlabel='Reflection discrepancy (90th percentile)',ylabel='Standardized mean error (%)')
        if fam=='skew_normal_1d':
            for p,off in [(3,(-25,8)),(5,(5,-14)),(10,(-38,7))]:label_point(ax,g,p,'analysis_reflection_p90','mean_error_pct',f'a = {p}',off)
        elif fam=='skew_normal_2d':
            label_point(ax,g,1,'analysis_reflection_p90','mean_error_pct','multiplier = 1',(-90,8))
            label_point(ax,g,2,'analysis_reflection_p90','mean_error_pct','multiplier = 2',(-95,10))
        else:
            p=g.iloc[-1];ax.annotate('ε = 0.2',(p.analysis_reflection_p90,p.mean_error_pct),xytext=(-57,7),textcoords='offset points',fontsize=9)
        ax.margins(x=.13,y=.18)
    finish(fig,root,'01_mean_reflection','A larger reflection score does not uniquely determine mean error',
           'Each panel has its own scale. Points follow increasing perturbation; horizontal ranges use three random seeds.',
           'Error = 100 × RMS of coordinate mean errors divided by target marginal SDs. Zero-perturbation controls are included.')
    # 2. Target skewness as a comparator, available without added sampling noise.
    fig,axes=plt.subplots(1,3,figsize=(13,4.6))
    for ax,fam in zip(axes,['skew_normal_1d','tanh','rational_cubic']):
        g=d[d.family==fam].sort_values('parameter')
        curve(ax,g,'target_abs_skewness','mean_error_pct',COLORS[fam])
        ax.set(title=NAMES[fam],xlabel='Absolute target skewness',ylabel='Mean error (% of target SD)')
        ax.margins(x=.08,y=.12)
    finish(fig,root,'02_skewness_comparison','Target skewness also tracks some within-family trends',
           'The three 1D sweeps have the same raw-error ranks under skewness and reflection.',
           'Skewness is a benchmark using target moments. It is not estimated from the fitted Gaussian, whose skewness is always zero.',top=.83,bottom=.12)
    # 3. Rotation captures defects invisible to reflection; C is a true zero control.
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for ax,fam in zip(axes.ravel(),['A','B','C','D']):
        g=d[d.family==fam].sort_values('parameter')
        ax.set(title=NAMES[fam],xlabel='Fixed-reference rotation discrepancy (90th percentile)',ylabel='Correlation error (Frobenius norm)')
        if fam=='C':
            ax.scatter([0],[0],s=65,color=COLORS[fam],zorder=3)
            ax.set_xlim(-.002,.04);ax.set_ylim(-.0002,.004)
            ax.text(.1,.88,'Elliptical control: five settings\nExact correlation error = 0\nReflection and rotation scores ≈ 0',transform=ax.transAxes,va='top',fontsize=11,color=COLORS[fam],linespacing=1.7)
            ax.text(.1,.2,'Largest numerical fit residual: 1.77 × 10⁻⁹',transform=ax.transAxes,fontsize=9,color=GRAY)
            ax.grid(True)
        else:
            curve(ax,g,'analysis_rotation_p90','analysis_corr_error',COLORS[fam])
            ax.margins(x=.1,y=.17)
            if fam=='B':
                label_point(ax,g,2,'analysis_rotation_p90','analysis_corr_error','ε = 2',(-15,8))
                label_point(ax,g,4,'analysis_rotation_p90','analysis_corr_error','ε = 4',(-38,-16))
    finish(fig,root,'03_correlation_diagnostics','Rotation exposes correlation-relevant departures from symmetry',
           'All A–D reflection scores are below 5 × 10⁻¹⁶. Yet A, B and D develop nonzero correlation error.',
           'A/B use analytic Gaussian VI benchmarks with quadrature target moments; C uses exact symmetry; D uses the numerical fit.')
    # 4. Certified defects versus conservative bounds, positive cases only.
    fig,axes=plt.subplots(1,2,figsize=(12,5.1))
    for ax,fam in zip(axes,['A','D']):
        g=d[(d.family==fam)&(d.parameter>0)].sort_values('parameter')
        ax.loglog(g.elliptical_defect_upper,g.analysis_corr_error,'o-',color=COLORS[fam],label='Observed error',ms=5,lw=1.8)
        ax.loglog(g.elliptical_defect_upper,g.theorem_corr_bound,'s--',color=ORANGE,label='Theorem upper bound',ms=5)
        capped=g[~g.bound_nontrivial.astype(bool)]
        ax.scatter(capped.elliptical_defect_upper,capped.theorem_corr_bound,marker='^',s=65,facecolors='white',edgecolors=ORANGE,zorder=5,label='Bound reaches trivial cap')
        ax.axhline(2*np.sqrt(2),color=GRAY,ls=':',lw=1)
        ax.set(title=NAMES[fam],xlabel='Analytical elliptical-defect upper bound',ylabel='Correlation error or upper bound')
        ax.grid(True,which='major');ax.legend(fontsize=9,loc='lower right')
        ax.set_ylim(1e-10,8)
    finish(fig,root,'04_correlation_bounds','The proposed bounds hold numerically but are conservative',
           'Eleven positive finite-defect cases: six nontrivial bounds and five at the universal cap 2√2.',
           'Eight exact-zero controls and six infinite-defect B cases are omitted. Numerical checks are not proofs of the theorem.',top=.85,bottom=.12)
    # 5. Preserve the first-order character of the mean perturbation result.
    fig,axes=plt.subplots(1,2,figsize=(12,4.7))
    for ax,fam in zip(axes,['tanh','rational_cubic']):
        g=d[(d.family==fam)&(d.parameter>0)].sort_values('parameter')
        ratio=g.analysis_signed_mean_0/g.parameter
        coefficient=g.first_order_coefficient.iloc[0]
        ax.plot(g.parameter,ratio,'o-',color=COLORS[fam],label='Refined numerical error / ε')
        ax.axhline(coefficient,color=GRAY,ls='--',label=f'First-order coefficient = {coefficient:.7f}')
        ax.set(title=NAMES[fam],xlabel='Perturbation ε',ylabel='Signed mean error / ε')
        ax.ticklabel_format(axis='y',style='plain',useOffset=False)
        ax.grid(True);ax.legend(fontsize=9,loc='best');ax.margins(y=.25)
    finish(fig,root,'05_mean_perturbation','Small perturbations agree with the first-order mean prediction',
           'The two symmetric-baseline perturbations approach different coefficients as ε tends to zero.',
           'The omitted remainder is not bounded here. First-order expressions are not global guarantees at arbitrary perturbation.',top=.83,bottom=.13)
    # 6. Finite-range slopes and independent high-precision/asymptotic checks.
    fig,axes=plt.subplots(1,3,figsize=(14.3,4.8))
    g=d[(d.family=='skew_normal_1d')&(d.parameter>0)&(d.parameter<=.8)].sort_values('parameter')
    ax=axes[0];ax.loglog(g.parameter,g.analysis_mean_l2,'o-',color=COLORS['skew_normal_1d'],ms=4,label='Refined double precision')
    ax.loglog(hp.a,hp.abs_error,'s',color=NAVY,ms=4,label='45-digit calculation')
    generic=(g.generic_optimizer_mu-g.true_mean_0).abs(); mask=generic>0
    ax.loglog(g.loc[mask,'parameter'],generic[mask],'x',color='#B34B4B',ms=6,label='Generic optimizer (> 0)')
    anchor=hp.loc[np.isclose(hp.a,.1),'abs_error'].iloc[0];x=np.array([.0125,.2])
    ax.loglog(x,anchor*(x/.1)**6,'--',color=ORANGE,lw=1,label='a⁶ reference')
    ax.loglog(x,anchor*(x/.1)**7,':',color=COLORS['tanh'],lw=1.7,label='a⁷ reference')
    ax.set(title='Small-shape mean error',xlabel='Skew-normal shape a',ylabel='Absolute mean error')
    ax.set_xticks([.02,.05,.1,.2,.5],['0.02','0.05','0.1','0.2','0.5'])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(True);ax.legend(fontsize=7.7,loc='upper left')
    ax=axes[1]
    values=[summary['slope_original_range'],summary['slope_nearer_zero'],summary['slope_high_precision_smallest']]
    ax.bar(range(3),values,color=[ORANGE,COLORS['skew_normal_1d'],NAVY],width=.56)
    ax.axhline(7,color=COLORS['tanh'],ls='--',lw=1.3)
    ax.set_ylim(5.8,7.15);ax.set_xticks(range(3),['0.2–0.8','0.05–0.2','0.0125–0.05'],fontsize=9)
    for i,v in enumerate(values):ax.text(i,v+.018,f'{v:.3f}',ha='center',fontsize=10,fontweight='bold')
    ax.set(title='Fitted slopes approach seven',xlabel='Shape range used in fit',ylabel='Log–log slope');ax.grid(axis='y')
    ax=axes[2];c=abs(summary['seventh_order_coefficient'])
    ax.plot(hp.a,-hp.error_over_a7,'s-',color=NAVY,ms=4,label='45-digit ratio')
    ax.axhline(c,color=COLORS['tanh'],ls='--',lw=1.4,label=f'Derived limit: {c:.8f}')
    ax.set(title='A nonzero seventh-order coefficient',xlabel='Skew-normal shape a',ylabel='− signed mean error / a⁷')
    ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.legend(fontsize=8.5,loc='lower left');ax.grid(True)
    finish(fig,root,'06_seventh_order','The sixth-order appearance is a finite-range effect',
           'Jointly optimized Gaussian mean and variance. The added a = 0.0125 calculation supports the limiting expansion.',
           'New derivation: signed error = c a⁷ + O(a⁹), c ≈ −0.00417026. Generic-optimizer zero errors cannot appear on a log axis.',top=.83,bottom=.13)
    # 7. Densities make the local nature of the q-based diagnostic visible.
    fig,axes=plt.subplots(1,2,figsize=(12,5.1));x=np.linspace(-7,7,900)
    for ax,w in zip(axes,[.5,.7]):
        g=d[(d.family=='gaussian_mixture')&(d.parameter==w)].sort_values('init_mu')
        target_density=w*norm.pdf(x,-3,1)+(1-w)*norm.pdf(x,3,1)
        ax.plot(x,target_density,color=NAVY,lw=2.5,label='Target mixture')
        for start,color,ls in [(-3,COLORS['tanh'],'-'),(3,ORANGE,'-'),(0,GRAY,'--')]:
            r=g[g.init_mu==start].iloc[0]
            ax.plot(x,norm.pdf(x,r.analysis_mu_0,r.analysis_sd_0),color=color,ls=ls,lw=1.4,label=f'VI: initial mean {start:+d}')
        ax.axvline(g.true_mean_0.iloc[0],color=NAVY,lw=1,ls=':')
        ax.set(title=f'w = {w:.1f} · target skewness = {g.target_abs_skewness.iloc[0]:.3f}',xlabel='x',ylabel='Density')
        ax.grid(True);ax.legend(fontsize=8.5,loc='upper left')
        if w==.5:
            text='Side fits: reflection score 0.051; mean error 0.944 SD\nCentered fit has a higher reverse-KL objective.'
        else:
            text='Side fits: reflection scores 0.031 / 0.085\nMean errors 0.612 / 1.426 SD; target mean = −1.2.'
        note=ax.text(.02,-.32,text,transform=ax.transAxes,va='top',fontsize=9,color=GRAY,linespacing=1.5)
        note.set_in_layout(False)
    finish(fig,root,'07_mixture_failure','A local symmetry score can miss an entire mixture component',
           'Fitted-q sampling concentrates where the approximation already places mass. These targets violate log-concavity.',
           'Repeated starts are optimization sensitivity checks, not independent target distributions or global-optimality certificates.',top=.83,bottom=.28)
    print('Wrote seven PNG figures and seven matching SVG files.',flush=True)


if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]
    df=pd.read_csv(root/'data'/'analysis_cases.csv',float_precision='round_trip')
    hp=pd.read_csv(root/'data'/'high_precision_scaling.csv',float_precision='round_trip')
    rank=pd.read_csv(root/'data'/'diagnostic_rank_summary.csv',float_precision='round_trip')
    make_figures(df,hp,rank,root)
