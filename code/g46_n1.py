# Audit probe: G46 kernel (Hesse eq:kernel) at small n; exact moments in monomial basis w=(t+c)^2,
# zeta-coefficients, numeric det. Usage: python g46_n1.py n dps [cap]   (cap: drop d-blocks to cap multiplicity)
import sys, time, math
from fractions import Fraction as F
import mpmath as mp
n=int(sys.argv[1]); dps=int(sys.argv[2])
Dset=[0,0,0,0,2,3,4,5,6,7]
if len(sys.argv)>3:
    cap=int(sys.argv[3]); Dset=Dset[:cap]   # keep the cap widest blocks (here: four d=0 copies, then d=2..)
ZB=[(0,10),(-1,10),(-2,10),(-3,11),(-4,12)]
c=41*n+1
w=lambda d:46-2*d
den_lin=[]   # linear factors t+a
for d in Dset:
    st=(18+d)*n+1
    den_lin+= [st+i for i in range(w(d)*n+1)]
num_lin=[c]
for a,b in ZB:
    l=(b-a)*n
    num_lin+= [a*n+1+i for i in range(l)]
    num_lin+= [2*c-b*n+i for i in range(l)]
kap=F(2*math.prod(math.factorial(w(d)*n) for d in Dset), math.prod(math.factorial((b-a)*n)**2 for a,b in ZB))
degN=len(num_lin); degD=len(den_lin)
# h from degree balance: degN + 4(h-1) <= degD - 2  (need O(t^-2)); original uses h=70n
hmax=(degD-2-degN)//4+1
h=70*n if len(Dset)==10 else hmax
print(f"n={n} blocks={Dset} degN={degN} degD={degD} hmax(by degree)={hmax} h={h}",flush=True)
from collections import Counter
mult=Counter(den_lin)
poles=sorted(mult)
t0=time.time()
S=2*h-2
zc={j:[F(0)]*(S+1) for j in range(1,max(mult.values())+1)}  # coefficient of zeta(j+4) in mu_s
rat=[F(0)]*(S+1)
for k in poles:
    m=mult[k]
    # series in eps of kap*N(-k+eps)/prod_{a!=k}(eps+a-k), to order eps^{m-1}
    ser=[kap]+[F(0)]*(m-1)
    def mulfac(ser,b,inv):
        # multiply by (b+eps) or by 1/(b+eps)
        if not inv:
            return [b*ser[i]+(ser[i-1] if i>0 else 0) for i in range(m)]
        out=[];
        for i in range(m):
            v=ser[i]-(out[i-1] if i>0 else 0)
            out.append(v/b)
        return out
    for a in num_lin: ser=mulfac(ser,F(a-k),False)
    for a in den_lin:
        if a!=k: ser=mulfac(ser,F(a-k),True)
    r0=c-k
    cutoff=k-10*n-1
    for s in range(S+1):
        e=2*s
        poly=[math.comb(e,r)*r0**(e-r) if r<=e else 0 for r in range(m)]
        prod=[sum(ser[i]*poly[r-i] for i in range(r+1)) for r in range(m)]
        for j in range(1,m+1):
            a=prod[m-j]
            if a==0: continue
            coef=math.comb(j+3,4)*a
            zc[j][s]+=coef
            rat[s]-=coef*sum(F(1,u**(j+4)) for u in range(1,cutoff+1))
print(f"moments built {time.time()-t0:.1f}s",flush=True)
nz=[j+4 for j in zc if any(x!=0 for x in zc[j])]
print("zeta orders with nonzero coefficient:",nz,flush=True)
bits=max(max(abs(x.numerator).bit_length(),x.denominator.bit_length()) for x in rat)
print("max bits of rational parts:",bits,flush=True)
mp.mp.dps=dps
zv={j:mp.zeta(j+4) for j in zc}
mu=[mp.mpf(rat[s].numerator)/rat[s].denominator+sum(mp.mpf(zc[j][s].numerator)/zc[j][s].denominator*zv[j] for j in zc) for s in range(S+1)]
t1=time.time()
M=mp.matrix(h,h)
for i in range(h):
    for j in range(h): M[i,j]=mu[i+j]
dm=mp.det(M)
# E-basis normalization: leading coeff of E_i is 2/(2i)! for i>=1
logLam=sum(2*mp.log(mp.mpf(2)/mp.factorial(2*i)) for i in range(1,h))
lE=mp.log(abs(dm))+logLam
original_scale = f" /N={mp.nstr(lE/(3220*n*n),8)}" if len(Dset)==10 else ""
print(f"det {time.time()-t1:.1f}s  sign={mp.sign(dm)} log|det_mon|={mp.nstr(mp.log(abs(dm)),12)} log|det H_n(E)|={mp.nstr(lE,12)}{original_scale} /h^2={mp.nstr(lE/h**2,8)}",flush=True)
