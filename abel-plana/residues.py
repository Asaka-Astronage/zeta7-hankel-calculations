# (i) モーメントごとに −L± − 𝓡 が小さいか、(ii) Hankel の行列式 det(−L±) と det 𝓡 が一致するか、を見る。
# 𝓡_j = Σ_{x_k>0} [16π⁶ c_{-2} + (136/3)π⁸ c_{-4}]（c は x^{2j}W(x) の x_k での Laurent 係数）。符号は ± 両方を試す。
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kilani-two-places"))
from fractions import Fraction as Fr
import mpmath as mp
from independent_real import moments   # −L± ではなく L± の (u,v)
mp.mp.dps=80
def laurent(n,xk,j,N=5):
    # x^{2j}W(x) の x=xk+ε での展開： ε^{-4} × (冪級数 g)。W(x)=2x∏_{|a|≤(n-1)/2}(x-a)^6/∏_{k}(x-x_k)^4
    def mul(a,b):
        c=[Fr(0)]*N
        for i,x in enumerate(a):
            for jj in range(N-i): c[i+jj]+=x*b[jj]
        return c
    def lin(c0): return [Fr(c0),Fr(1)]+[Fr(0)]*(N-2)
    def inv(a):
        b=[Fr(0)]*N; b[0]=1/a[0]
        for m in range(1,N): b[m]=-sum(a[i]*b[m-i] for i in range(1,m+1))/a[0]
        return b
    g=[Fr(1)]+[Fr(0)]*(N-1)
    g=mul(g,[2*xk,Fr(2)]+[Fr(0)]*(N-2))
    for a in range(-(n-1)//2,(n-1)//2+1):
        for _ in range(6): g=mul(g,lin(xk-a))
    for _ in range(2*j): g=mul(g,lin(xk))
    for k in range(-n,2*n+1):
        y=Fr(n,2)-k
        if y==xk: continue
        f=lin(xk-y); f4=mul(mul(f,f),mul(f,f)); g=mul(g,inv(f4))
    return g   # g[i] = 係数 of ε^{i-4}
def run(n,K):
    pi=mp.pi; z7=mp.zeta(7)
    mo=moments(n,2*K-2)
    negL=[-(mp.mpf(u.numerator)/u.denominator+mp.mpf(v.numerator)/v.denominator*z7) for (u,v) in mo]
    R=[]
    for j in range(K):
        s=mp.mpf(0)
        for k in range(-n,2*n+1):
            xk=Fr(n,2)-k
            if xk<=0: continue
            g=laurent(n,xk,j)
            cm2=g[2]; cm4=g[0]
            s+=16*pi**6*mp.mpf(cm2.numerator)/cm2.denominator+mp.mpf(136)/3*pi**8*mp.mpf(cm4.numerator)/cm4.denominator
        R.append(s)
    L=[negL[2*j] for j in range(K)]
    sg=1 if abs(L[0]-R[0])<abs(L[0]+R[0]) else -1
    R=[sg*r for r in R]
    print(f"n={n} K={K} 符号={sg}")
    for j in range(min(K,6)):
        print(f"  j={j} -L±={mp.nstr(L[j],12)}  rel(I)=|(-L±-R)/-L±|={mp.nstr(abs((L[j]-R[j])/L[j]),3)}")
    KA=(K+1)//2; KB=K//2
    for name,sz,off in (("A",KA,0),("B",KB,1)):
        dL=mp.det(mp.matrix([[L[i+jj+off] for jj in range(sz)] for i in range(sz)]))
        dR=mp.det(mp.matrix([[R[i+jj+off] for jj in range(sz)] for i in range(sz)]))
        dI=mp.det(mp.matrix([[L[i+jj+off]-R[i+jj+off] for jj in range(sz)] for i in range(sz)]))
        print(f"  {name}({sz}) log|det(-L±)|={mp.nstr(mp.log(abs(dL)),10)} log|det R|={mp.nstr(mp.log(abs(dR)),10)} log|det I|={mp.nstr(mp.log(abs(dI)),6)} rel={mp.nstr(abs(dL-dR)/abs(dL),3)}")
for n,K in ((3,10),(5,16)): run(n,K)
