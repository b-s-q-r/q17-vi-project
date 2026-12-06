"""Formal Taylor coefficients of Gaussian reverse-KL VI for 2 phi(x) Phi(a*x).

This is coefficient matching of the exact stationarity equations, not a fit to
numerically optimized errors. Smoothness/uniqueness justification is separate.
"""
import math
from fractions import Fraction


class KPoly:
    """Exact rational polynomial in k; no external dependencies."""
    def __init__(self, value=0):
        if isinstance(value,KPoly):
            self.c = value.c
            return
        values = list(value) if isinstance(value,(tuple,list)) else [value]
        values = [Fraction(x) for x in values]
        while values and not values[-1]:
            values.pop()
        self.c = tuple(values)

    def __add__(self, other):
        other = KPoly(other)
        return KPoly([(self.c[i] if i<len(self.c) else 0)
                      +(other.c[i] if i<len(other.c) else 0)
                      for i in range(max(len(self.c),len(other.c)))])
    __radd__ = __add__

    def __neg__(self):
        return KPoly([-x for x in self.c])

    def __sub__(self, other):
        return self + (-KPoly(other))

    def __rsub__(self, other):
        return KPoly(other) + (-self)

    def __mul__(self, other):
        other = KPoly(other)
        if not self.c or not other.c:
            return KPoly(0)
        values = [Fraction(0)]*(len(self.c)+len(other.c)-1)
        for i,x in enumerate(self.c):
            for j,y in enumerate(other.c):
                values[i+j] += x*y
        return KPoly(values)
    __rmul__ = __mul__

    def __truediv__(self, other):
        return KPoly([x/Fraction(other) for x in self.c])

    def __pow__(self, exponent):
        out = KPoly(1)
        for _ in range(exponent):
            out = out*self
        return out

    def __eq__(self, other):
        return self.c == KPoly(other).c

    def __repr__(self):
        return ' + '.join(f'({x})*k^{i}' for i,x in enumerate(self.c) if x) or '0'

    def evaluate(self, value):
        return sum(float(c)*value**i for i,c in enumerate(self.c))


k = KPoly([0,1])  # sqrt(2/pi)
N = 8

def const(x):
    return [KPoly(x)] + [KPoly(0)] * N

def add(a, b):
    return [x+y for x, y in zip(a, b)]

def scale(a, c):
    return [x*c for x in a]

def mul(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N+1)]

def power(a, n):
    out = const(1)
    for _ in range(n):
        out = mul(out, a)
    return out

def shift(a, n):
    return ([KPoly(0)]*n+a)[:N+1]

def moment(n, m, v):
    out = const(0)
    for j in range(n//2+1):
        coeff = Fraction(math.factorial(n), math.factorial(n-2*j)*2**j*math.factorial(j))
        out = add(out, scale(mul(power(m,n-2*j), power(v,j)), coeff))
    return out

# r(t)=phi(t)/Phi(t), with r'=-t*r-r*r, r(0)=k.
r = [k]
for n in range(7):
    coeff = (r[n-1] if n else 0) + sum(r[j]*r[n-j] for j in range(n+1))
    r.append(-coeff/(n+1))

m, v = const(0), const(1)

def residuals():
    er, erprime = const(0), const(0)
    for n in range(7):
        amoment = shift(moment(n,m,v),n)
        er = add(er,scale(amoment,r[n]))
        erprime = add(erprime,scale(amoment,(n+1)*r[n+1]))
    # Exact equations: m=a*E[r(aX)] and v*(1-a^2*E[r'(aX)])=1.
    return add(m,scale(shift(er,1),-1)), add(add(v,scale(shift(mul(v,erprime),2),-1)),const(-1))

for j in range(4):
    m[2*j+1] = m[2*j+1]-residuals()[0][2*j+1]
    if j<3:
        v[2*j+2] = v[2*j+2]-residuals()[1][2*j+2]

print('r coefficients:',r)
print('VI mean coefficients a^1,3,5,7:',[m[j] for j in (1,3,5,7)])
print('VI variance coefficients a^0,2,4,6:',[v[j] for j in (0,2,4,6)])
error7 = m[7]+Fraction(5,16)*k
expected = k**3*(2*k**2-1)*(3*k**2-2)/3
assert error7==expected
assert all(residuals()[0][j]==0 for j in range(8))
assert all(residuals()[1][j]==0 for j in range(7))
print('Signed error a^7 coefficient:',error7)
print('Factored coefficient: k^3*(2*k^2-1)*(3*k^2-2)/3')
print('Numerical value:',format(error7.evaluate(math.sqrt(2/math.pi)),'.17g'))
print('Exact symbolic residual checks passed.')
