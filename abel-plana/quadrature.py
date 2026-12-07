# Kilani の実数の双子 -L±(x^{2j}) を Abel–Plana で I（虚軸の正の重み）＋ R（正の節点での留数、π^6・π^8）に割る。
#   I_j = 4(-1)^j ∫_0^∞ y^{2j+7} ρ(y) k''''(y) dy,  ρ(y)=∏_{a=1}^{(n-1)/2}(y²+a²)^6 / ∏_{x_k>0}(y²+x_k²)^4,  k=1/(e^{2πy}-1)
#   R_j = Σ_{x_k>0} [16π^6 D2(k) + (136/3)π^8 D0(k)],  D_d(k)=[ε^{d-4}](x^{2j}W)(x_k+ε)
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kilani-two-places"))
import independent_real as R
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps=80
def run(n):
    K=3*n+1; KA=(K+1)//2; KB=K//2
    mo=R.moments(n,2*K-2)
    z7=mp.zeta(7)
    nu=[-(mp.mpf(u.numerator)/u.denominator+mp.mpf(v.numerator)/v.denominator*z7) for (u,v) in mo]  # -L±(x^m)
    loc={k:R.base_local(n,k) for k in range(-n,2*n+1)}
    pos=[k for k in range(-n,2*n+1) if Fr(n,2)-k>0]
    xs=[Fr(n,2)-k for k in pos]
    def Rpart(m):  # exact rationals r6, r8 with R = π^6 r6 + π^8 r8
        r6=Fr(0); r8=Fr(0)
        for k in pos:
            xk=Fr(n,2)-k
            p=[Fr(1)]+[Fr(0)]*3
            for _ in range(m): p=R.pmul(p,[xk,Fr(1),Fr(0),Fr(0)],4)
            g=R.pmul(loc[k],p,4)   # g[d] = [ε^{d-4}](PW)
            r6+=16*g[2]; r8+=Fr(136,3)*g[0]
        return r6,r8
    na=(n-1)//2
    def rho(y):
        y2=y*y; num=mp.mpf(1); den=mp.mpf(1)
        for a in range(1,na+1): num*=(y2+a*a)**6
        for x in xs: den*=(y2+mp.mpf((x*x).numerator)/(x*x).denominator)**4
        return num/den
    def k4(y):
        q=mp.exp(-2*mp.pi*y)
        return (2*mp.pi)**4*q*(1+11*q+11*q*q+q**3)/(1-q)**5
    def Ipart(j):
        f=lambda y: y**(2*j+7)*rho(y)*k4(y)
        return 4*(-1)**j*mp.quad(f,[0,0.25,0.5,1,2,4,8,16,32,mp.inf])
    I={};Rv={};maxrel=0
    for j in range(K):
        m=2*j
        r6,r8=Rpart(m)
        Rv[j]=mp.pi**6*mp.mpf(r6.numerator)/r6.denominator+mp.pi**8*mp.mpf(r8.numerator)/r8.denominator
        I[j]=Ipart(j)
        err=abs(nu[m]-(I[j]+Rv[j]))/max(abs(nu[m]),abs(I[j]),abs(Rv[j]))
        maxrel=max(maxrel,err)
        print(f"n={n} j={j}  -L±={mp.nstr(nu[m],12)}  I={mp.nstr(I[j],12)}  R={mp.nstr(Rv[j],12)}  相対誤差={mp.nstr(err,3)}",flush=True)
    print(f"n={n} 恒等式 -L±=I+R の最大相対誤差 {mp.nstr(maxrel,3)}",flush=True)
    def ldet(seq,size,shift):
        M=mp.matrix([[seq[i+j+shift] for j in range(size)] for i in range(size)])
        d=mp.det(M); return d
    for name,size,sh in (("A",KA,0),("B",KB,1)):
        full=[nu[2*j] for j in range(K)]
        dF=ldet(full,size,sh); dI=ldet([I[j] for j in range(K)],size,sh); dR=ldet([Rv[j] for j in range(K)],size,sh)
        print(f"n={n} 因子{name} 大きさ{size}: log|det(-L±)|={mp.nstr(mp.log(abs(dF)),8)} 符号{int(mp.sign(dF))}  log|det I|={mp.nstr(mp.log(abs(dI)),8)} 符号{int(mp.sign(dI))}  log|det R|={mp.nstr(mp.log(abs(dR)),8)} 符号{int(mp.sign(dR))}",flush=True)
    # I の符号：A のブロック（Q=q(s)^2）で正、B（Q=s q(s)^2）で負のはず（s=-y^2<=0）。主小行列式の符号を見る
    for name,size,sh in (("A",KA,0),("B",KB,1)):
        sg=[int(mp.sign(ldet([I[j] for j in range(K)],k,sh))) for k in range(1,size+1)]
        sgF=[int(mp.sign(ldet([nu[2*j] for j in range(K)],k,sh))) for k in range(1,size+1)]
        print(f"n={n} 因子{name}: I の首座小行列式の符号 {sg} / -L± の符号 {sgF}",flush=True)
    # -L± の A ブロックの Gauss 節点（s=x^2 の上の代表測度の節点）
    full=[nu[2*j] for j in range(K)]
    size=KA
    # 直交多項式 p_size(s) = det[[m_{i+j}]_{i<size, j<=size}; 1 s ... s^size]
    rows=[[full[i+j] for j in range(size+1)] for i in range(size)] if 2*size-1<=K-1 else None
    if rows is None:
        size=size-1; rows=[[full[i+j] for j in range(size+1)] for i in range(size)]
    coeffs=[]
    for c in range(size+1):
        sub=mp.matrix([[rows[i][j] for j in range(size+1) if j!=c] for i in range(size)])
        coeffs.append((-1)**(size+c)*mp.det(sub))
    roots=mp.polyroots(coeffs[::-1],maxsteps=400,extraprec=400)
    roots=sorted([mp.re(r) for r in roots])
    print(f"n={n} -L± の A の Gauss 節点（s=x^2、{size} 個）: "+", ".join(mp.nstr(r,6) for r in roots),flush=True)
    print(f"n={n}   比較：節点 x_k^2 = "+", ".join(str(float(x*x)) for x in sorted(xs))+f" ／ 零点 a^2 = "+", ".join(str(a*a) for a in range(0,na+1)),flush=True)
if __name__=="__main__":
    for n in [int(a) for a in sys.argv[1:]] or (3,5):
        run(n)
