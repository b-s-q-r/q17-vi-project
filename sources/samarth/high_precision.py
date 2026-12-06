"""Independent arbitrary-precision check of tiny skew-normal errors (optional, slower)."""
import mpmath as mp
import json
from pathlib import Path
mp.mp.dps=45

def solve(a):
    a=mp.mpf(a); b=mp.sqrt(2/mp.pi)*a/mp.sqrt(1+a*a); sd=mp.sqrt(1-b*b); phi=lambda z:mp.exp(-z*z/2)/mp.sqrt(2*mp.pi)
    def e(mu,s,k):
        def f(z):
            x=mu+s*z; t=a*x; g=x-a*phi(t)/(mp.erfc(-t/mp.sqrt(2))/2);return phi(z)*g*z**k
        return mp.quad(f,[-14,-5,0,5,14])
    m,s=mp.findroot(lambda m,s:(e(m,s,0),s*e(m,s,1)-1),(b,sd),tol=mp.mpf('1e-39'))
    return dict(a=str(a),mu=str(m),sd=str(s),true_mean=str(b),signed_error=str(m-b),error_over_a7=str((m-b)/a**7))
if __name__=='__main__':
    rows=[]
    for a in ['0.025','0.05','0.075','0.1','0.15','0.2']:
        r=solve(a);rows.append(r);print(r,flush=True)
    Path('results/high_precision.json').write_text(json.dumps(rows,indent=2))
