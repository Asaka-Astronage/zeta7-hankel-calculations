# Audit probe: cap-4 (zeta(7)-only) shrink of Hesse's kernel. Exact primitive P_n, log|P_n(zeta(7))|.
# usage: python cap4_total.py n ZB hfrac [dps1 dps2]   ZB like "0,10;-1,10" or "none"; h = floor(hfrac*hmax) (hfrac<=1)
import sys, time, math
from fractions import Fraction as F
from math import gcd
import mpmath as mp
n=int(sys.argv[1]); zbs=sys.argv[2]; hfrac=float(sys.argv[3])
ZB=[] if zbs=="none" else [tuple(int(x) for x in p.split(",")) for p in zbs.split(";")]
Dset=[0,0,0,0]; c=41*n+1; w=lambda d:46-2*d
den_lin=[]
for d in Dset: den_lin+=[(18+d)*n+1+i for i in range(w(d)*n+1)]
num_lin=[c]
for a,b in ZB:
    l=(b-a)*n; num_lin+=[a*n+1+i for i in range(l)]+[2*c-b*n+i for i in range(l)]
kap=F(2*math.prod(math.factorial(w(d)*n) for d in Dset), math.prod(math.factorial((b-a)*n)**2 for a,b in ZB) or 1)
hmax=(len(den_lin)-2-len(num_lin))//4+1; h=max(2,int(hfrac*hmax))
from collections import Counter
mult=Counter(den_lin); S=2*h-2
zc={j:[F(0)]*(S+1) for j in range(1,5)}; rat=[F(0)]*(S+1)
for k in sorted(mult):
    m=mult[k]; ser=[kap]+[F(0)]*(m-1)
    for a in num_lin:
        b=F(a-k); ser=[b*ser[i]+(ser[i-1] if i>0 else 0) for i in range(m)]
    for a in den_lin:
        if a==k: continue
        b=F(a-k); out=[]
        for i in range(m): out.append((ser[i]-(out[i-1] if i>0 else 0))/b)
        ser=out
    r0=c-k; cutoff=k-10*n-1
    for s in range(S+1):
        e=2*s; poly=[math.comb(e,r)*r0**(e-r) if r<=e else 0 for r in range(m)]
        prod=[sum(ser[i]*poly[r-i] for i in range(r+1)) for r in range(m)]
        for j in range(1,m+1):
            a=prod[m-j]
            if a==0: continue
            coef=math.comb(j+3,4)*a; zc[j][s]+=coef
            rat[s]-=coef*sum(F(1,u**(j+4)) for u in range(1,cutoff+1))
assert all(x==0 for j in (1,2,4) for x in zc[j]), "unexpected zeta(5),(6),(8)"
u=rat; v=zc[3]
def det_frac(M):
    nn=len(M); M=[r[:] for r in M]; d=F(1)
    for col in range(nn):
        p=next((r for r in range(col,nn) if M[r][col]!=0),None)
        if p is None: return F(0)
        if p!=col: M[col],M[p]=M[p],M[col]; d=-d
        d*=M[col][col]; inv=1/M[col][col]
        for r in range(col+1,nn):
            if M[r][col]!=0:
                f=M[r][col]*inv
                for kk in range(col+1,nn): M[r][kk]-=f*M[col][kk]
    return d
t0=time.time()
xs=list(range(h+1)); ys=[det_frac([[u[i+j]+x*v[i+j] for j in range(h)] for i in range(h)]) for x in xs]
dd=ys[:]; L=len(xs)
for k in range(1,L):
    for i in range(L-1,k-1,-1): dd[i]=(dd[i]-dd[i-1])/(xs[i]-xs[i-k])
coef=[F(0)]
for k in range(L-1,-1,-1):
    coef=[F(0)]+coef
    for i in range(len(coef)-1): coef[i]-=xs[k]*coef[i+1]
    coef[0]+=dd[k]
while len(coef)>1 and coef[-1]==0: coef.pop()
Lc=1
for cc in coef: Lc=Lc*cc.denominator//gcd(Lc,cc.denominator)
ints=[int(cc*Lc) for cc in coef]; g=0
for x in ints: g=gcd(g,abs(x))
P=[x//g for x in ints]
cn=F(g,Lc)
res=[]
precisions = tuple(map(int, sys.argv[4:6])) if len(sys.argv) == 6 else (3000, 6000)
for dps in precisions:
    mp.mp.dps=dps; z=mp.zeta(7); val=mp.mpf(0)
    for cc in reversed(P): val=val*z+cc
    D=mp.mpf(0)
    for cc in reversed(coef): D=D*z+mp.mpf(cc.numerator)/cc.denominator
    res.append((mp.log(abs(val)),mp.log(abs(D))))
lP,lD=res[-1]
lc = mp.log(cn.numerator) - mp.log(cn.denominator)
log_scale = sum(2 * mp.log(mp.mpf(2) / mp.factorial(2*i)) for i in range(1,h))
print(f"n={n} ZB={zbs} degN={len(num_lin)} degD={len(den_lin)} hmax={hmax} h={h} deg P={len(P)-1} "
      f"| log|D(z)|={mp.nstr(lD,8)} log|c_n|={mp.nstr(lc,8)} log|P(z7)|={mp.nstr(lP,8)} (dps check {mp.nstr(res[0][0]-lP,3)}) "
      f"| /h^2: anal={mp.nstr(lD/h**2,5)} arith={mp.nstr(-lc/h**2,5)} total={mp.nstr(lP/h**2,5)}  E_basis_analytic={mp.nstr((lD+log_scale)/h**2,7)} E_basis_arith={mp.nstr((-lc-log_scale)/h**2,7)} | dps={precisions}",flush=True)
