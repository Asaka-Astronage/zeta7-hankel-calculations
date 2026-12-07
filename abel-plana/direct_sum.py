# 診断：n=3, j=0,1 で I の真の値（-L± - R、高精度）と、I の求積（IBP 前・後）を比べる。直接和 S=Σ_{x>=1}(x^{2j}W)''''(x) も出す。
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kilani-two-places"))
import independent_real as R
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps=60
n=3
mo=R.moments(n,4)
loc={k:R.base_local(n,k) for k in range(-n,2*n+1)}
xs=[mp.mpf(n)/2-k for k in range(-n,2*n+1)]
def W(z):
    v=2*z
    for a in range(-(n-1)//2,(n-1)//2+1): v*=(z-a)**6
    for x in xs: v/=(z-x)**4
    return v
for j in (0,1):
    u,v=mo[2*j]; nuv=-(mp.mpf(u.numerator)/u.denominator+mp.mpf(v.numerator)/v.denominator*mp.zeta(7))
    f=lambda z: z**(2*j)*W(z)
    g=lambda x: mp.diff(f,x,4)
    S=mp.nsum(g,[1,mp.inf])
    r6=Fr(0); r8=Fr(0)
    for k in range(-n,2*n+1):
        xk=Fr(n,2)-k
        if xk<=0: continue
        p=[Fr(1)]+[Fr(0)]*3
        for _ in range(2*j): p=R.pmul(p,[xk,Fr(1),Fr(0),Fr(0)],4)
        gg=R.pmul(loc[k],p,4); r6+=16*gg[2]; r8+=Fr(136,3)*gg[0]
    Rv=mp.pi**6*mp.mpf(r6.numerator)/r6.denominator+mp.pi**8*mp.mpf(r8.numerator)/r8.denominator
    k=lambda y: 1/(mp.exp(2*mp.pi*y)-1)
    # IBP 前： -2∫ Gi(y) k(y) dy, Gi = g(iy)/i
    Gi=lambda y: mp.im(mp.diff(lambda t: f(1j*t),y,4)) if False else (mp.diff(lambda t: f(mp.mpc(0,t)),y,4)/1j).real
    Ipre=-2*mp.quad(lambda y: Gi(y)*k(y),[0,0.5,1,2,4,8,16,mp.inf])
    print(f"j={j}: -L±={mp.nstr(nuv,25)}\n  直接和 S={mp.nstr(S,25)}\n  R={mp.nstr(Rv,25)}\n  -L±-R={mp.nstr(nuv-Rv,10)}  S-R={mp.nstr(S-Rv,10)}\n  I（IBP 前の求積）={mp.nstr(Ipre,10)}",flush=True)
