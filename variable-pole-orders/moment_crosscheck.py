"""Cross-check ten variable-order profiles by direct local Taylor multiplication."""
import sys, time
from fractions import Fraction as Fr
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'kilani-two-places'))
import independent_real as RT
import poles
def pmul(a,b,N):
    c=[Fr(0)]*N
    for i,x in enumerate(a):
        if x:
            for j in range(N-i): c[i+j]+=x*b[j]
    return c
def inv(a,N):
    b=[Fr(0)]*N; b[0]=1/a[0]
    for m in range(1,N): b[m]=-sum(a[j]*b[m-j] for j in range(1,m+1))/a[0]
    return b
HS=RT.HS
def local(n,k,prof,z):
    N=prof[k]
    g=[Fr(1)]+[Fr(0)]*(N-1)
    g=pmul(g,[Fr(n-2*k),Fr(2)]+[Fr(0)]*(N-2),N) if N>1 else [Fr(n-2*k)]
    for j in range(n):
        f=([Fr(1,2)+j-k,Fr(1)]+[Fr(0)]*(N-2))[:N]
        for _ in range(z): g=pmul(g,f,N)
    for kk,r in prof.items():
        if kk==k or r==0: continue
        f=([Fr(kk-k),Fr(1)]+[Fr(0)]*(N-2))[:N]; fi=inv(f,N)
        for _ in range(r): g=pmul(g,fi,N)
    return g
def moments(n,mmax,prof,z=6):
    loc={k:local(n,k,prof,z) for k,r in prof.items() if r>0}
    out=[]; w5=[]
    for m in range(mmax+1):
        u=Fr(0); v=Fr(0); z5=Fr(0)
        for k,g0 in loc.items():
            N=prof[k]; xk=Fr(n,2)-k
            p=[Fr(1)]+[Fr(0)]*(N-1)
            for _ in range(m): p=pmul(p,([xk,Fr(1)]+[Fr(0)]*(N-2))[:N],N)
            g=pmul(g0,p,N)
            for i in range(1,N+1):
                r=g[N-i]; c=r*i*(i+1)*(i+2)*(i+3); M=i+4
                if M%2:
                    zc=Fr(2*(2**M-1)); rat=-HS(k,M)-HS(-k,M)
                    if M==7: v+=-Fr(1,2)*c*zc
                    elif M==5: z5+=c*zc
                    else: raise Exception("weight>8")
                else: rat=-HS(k,M)+HS(-k,M)
                u+=-Fr(1,2)*c*rat
        w5.append(z5); out.append((u,v))
    return out,w5
def rank(M):
    M=[row[:] for row in M]; R=len(M); C=len(M[0]); rk=0
    for c in range(C):
        piv=next((r for r in range(rk,R) if M[r][c]!=0),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]
        for r in range(R):
            if r!=rk and M[r][c]!=0:
                f=M[r][c]/M[rk][c]; M[r]=[a-f*b for a,b in zip(M[r],M[rk])]
        rk+=1
    return rk
def det(M):
    M=[row[:] for row in M]; n=len(M); d=Fr(1)
    for c in range(n):
        piv=next((r for r in range(c,n) if M[r][c]!=0),None)
        if piv is None: return Fr(0)
        if piv!=c: M[c],M[piv]=M[piv],M[c]; d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            if M[r][c]!=0:
                f=M[r][c]/M[c][c]; M[r]=[a-f*b for a,b in zip(M[r],M[c])]
    return d
def degX(U,V,K):
    # Δ(X)=det(U+XV) を X=0..K で厳密に評価し、差分で次数を出す
    vals=[det([[U[i][j]+x*V[i][j] for j in range(K)] for i in range(K)]) for x in range(K+1)]
    d=vals[:]; deg=-1
    for order in range(K+1):
        if any(a!=0 for a in d): deg=order if all(a==d[0] for a in d) else deg
        if all(a==d[0] for a in d): return (order if d[0]!=0 else order-1)
        d=[d[i+1]-d[i] for i in range(len(d)-1)]
    return K
def profile(n,rho2,Rout):
    # x_k=n/2-k 半整数。|x_k|<rho2 は 4 位、rho2<=|x_k|<=Rout は 1 位
    prof={}
    kmax=int(Rout+n)+2
    for k in range(-kmax,kmax+1):
        xk=Fr(n,2)-k; ax=abs(xk)
        if ax<rho2: prof[k]=4
        elif ax<=Rout: prof[k]=1
    return prof
def run(n,K,prof,label,z=6):
    t0=time.time()
    Ptot=sum(prof.values()); pure=(2*K-2+1+z*n-Ptot)<=-2
    mo,w5=moments(n,2*K-2,prof,z)
    t1=time.time()
    U=[[mo[i+j][0] for j in range(K)] for i in range(K)]
    V=[[mo[i+j][1] for j in range(K)] for i in range(K)]
    odd0=all(mo[m]==(0,0) for m in range(1,2*K-1,2))
    KA=(K+1)//2; KB=K//2
    VA=[[mo[2*(i+j)][1] for j in range(KA)] for i in range(KA)]
    VB=[[mo[2*(i+j)+2][1] for j in range(KB)] for i in range(KB)]
    n4pos=sum(1 for k,r in prof.items() if r>=3 and Fr(n,2)-k>0)
    rV=rank(V); dX=degX(U,V,K)
    print(f"[{label}] n={n} K={K} z={z} P_tot={Ptot} 純粋(deg条件)={pure} ζ5係数が全部0={all(x==0 for x in w5)} 奇数次0={odd0} "
          f"4位の正の節点={n4pos} rankV={rV} rankV_A={rank(VA)} rankV_B={rank(VB)} deg_XΔ={dX} モーメント秒={t1-t0:.1f}",flush=True)
    orders = [prof.get((n-1)//2-i,0) for i in range((n-1)//2-min(prof)+1)]
    main = poles.stage1(n,K,z,orders,want_IR=False,want_odd_check=True)
    assert pure and odd0 and all(x==0 for x in w5)
    assert main["_nu"]==mo[::2] and main["odd_zero"] and main["lemma_match"]
    assert dX==rV==main["degQ"]==main["rankV"]
    return mo
if __name__=="__main__":
    # 照合：全部 4 位（Kilani）で独立の実数計算と同じモーメント
    n=3; K=10
    kil={k:4 for k in range(-n,2*n+1)}
    mo=run(n,K,kil,"Kilani")
    ref=RT.moments(n,2*K-2); assert mo==ref
    for n,K in ((3,10),(5,16)):
        Pneed=2*K+6*n+1
        for rho2 in (Fr(0),Fr(1),Fr(n,2),Fr(n),Fr(3*n,2)+1):
            inner=sum(1 for x in range(-10*n,10*n) if abs(Fr(2*x+1,2))<rho2)
            # 外側の 1 位の節点を対称に足して P_tot>=Pneed にする最小の Rout
            Rout=rho2-Fr(1,2) if rho2>0 else Fr(-1,2)
            while True:
                pr=profile(n,rho2,Rout)
                if sum(pr.values())>=Pneed: break
                Rout+=1
            run(n,K,pr,f"rho2={rho2} Rout={Rout}")
