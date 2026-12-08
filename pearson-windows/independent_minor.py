from fractions import Fraction as Fr
from math import comb, gcd, log
import mpmath as mp
mp.mp.dps = 2600
b=40; A=[27]*5+[25,23,20,17]; t=5; K=8; L=4  # 主部の位数 ≤4
def mul(p,q,n):
    r=[Fr(0)]*n
    for i,x in enumerate(p[:n]):
        if x:
            for j,y in enumerate(q[:n-i]): r[i+j]+=x*y
    return r
def inv1(c,n):  # 1/(c+ε)
    return [Fr((-1)**k, c**(k+1)) for k in range(n)]
NS=12
def laurent(j, m):
    """w(x) x^{2m} at x=j+ε: (exponent e, series coeffs)"""
    e=0; s=[Fr(1)]+[Fr(0)]*(NS-1)
    def fac(c, power):
        nonlocal e, s
        if c==0: e+=power; return
        f=[Fr(c),Fr(1)]+[Fr(0)]*(NS-2) if power>0 else inv1(c,NS)
        for _ in range(abs(power)): s=mul(s,f,NS)
    fac(j,1); s=[2*x for x in s]
    for i in range(-b,b+1): fac(j+i, t)
    for a in A:
        for i in range(-a,a+1): fac(j+i, -1)
    for _ in range(2*m): fac(j,1)
    return e,s
H={}
def harm(n,s):
    if (n,s) not in H: H[(n,s)]=sum((Fr(1,i**s) for i in range(1,n+1)),Fr(0))
    return H[(n,s)]
def F(m):
    rat=Fr(0); B={}
    for j in range(-b,b+1):
        e,s=laurent(j,m)
        for l in range(1,L+1):
            k=-l-e
            if 0<=k<NS and s[k]:
                c=s[k]; B[l]=B.get(l,0)+c
                rat-= c*comb(l+3,4)*harm(b-j,l+4)
        assert -e<=L
    assert B.get(1,0)==0 and B.get(2,0)==0 and B.get(4,0)==0, B
    return rat, 15*B.get(3,Fr(0))   # F = rat + v ζ(7)
mom=[F(m) for m in range(2*K-1)]
# 直接の和で一つ検算（m=3）：Σ_{n≥b+1} [u^4] w(n+u)(n+u)^6
def wx(x,m):
    v=2*x*x**(2*m)
    for i in range(-b,b+1): v*= (x+i)**t
    for a in A:
        for i in range(-a,a+1): v/= (x+i)
    return v
mm=3
with mp.workdps(300):
    d=mp.nsum(lambda n: mp.taylor(lambda u: wx(n+u,mm), 0, 4)[4], [b+1, mp.inf])
z7=mp.zeta(7); r,v=mom[mm]
print("direct m=3:", mp.nstr(d,25), " formula:", mp.nstr(mp.mpf(r.numerator)/r.denominator+mp.mpf(v.numerator)/v.denominator*z7,25))
# 厳密な行列式を X の K+1 点で → 補間
def det(M):
    M=[row[:] for row in M]; n=len(M); sgn=1; d=Fr(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]),None)
        if p is None: return Fr(0)
        if p!=c: M[c],M[p]=M[p],M[c]; sgn=-sgn
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]
            for cc in range(c,n): M[r][cc]-=f*M[c][cc]
        d*=M[c][c]
    return sgn*d
xs=list(range(K+1)); vals=[det([[mom[i+j][0]+X*mom[i+j][1] for j in range(K)] for i in range(K)]) for X in xs]
# Newton → 係数
import sympy as sp
Xs=sp.Symbol('X'); poly=sp.Poly(sp.interpolate(list(zip(xs,[sp.Rational(v.numerator,v.denominator) for v in vals])),Xs),Xs)
co=poly.all_coeffs(); den=sp.ilcm(*[sp.Rational(c).q for c in co]); ints=[int(sp.Rational(c)*den) for c in co]
g=0
for c in ints: g=gcd(g,c)
Q=[c//g for c in ints]
deg=len(Q)-1
Hh=log(sum(abs(c) for c in Q))
val=sum(mp.mpf(c)*z7**(deg-i) for i,c in enumerate(Q))
print("deg",deg," H",round(Hh,1)," log|Q_prim(z7)|",mp.nstr(mp.log(abs(val)),8), " /M^2", mp.nstr(mp.log(abs(val))/b**2,5))
# 実数の行列式（N=1）も
Dn=mp.det(mp.matrix([[mp.mpf(mom[i+j][0].numerator)/mom[i+j][0].denominator+mp.mpf(mom[i+j][1].numerator)/mom[i+j][1].denominator*z7 for j in range(K)] for i in range(K)]))
print("log|det Hank_K(z7)| N=1 monomial:", mp.nstr(mp.log(abs(Dn)),10))
