import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kernel-controls"))
import oracle
from fractions import Fraction as Fr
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
def HS(k,M):
    return sum(Fr(2**M,(2*l-1)**M) for l in range(1,k+1)) if k>0 else -sum(Fr(2**M,(2*l-1)**M) for l in range(k+1,1))
def base_local(n,k,N=4):
    g=[Fr(1)]+[Fr(0)]*(N-1)
    g=pmul(g,[Fr(n-2*k),Fr(2)]+[Fr(0)]*(N-2),N)
    for j in range(n):
        f=[Fr(1,2)+j-k,Fr(1)]+[Fr(0)]*(N-2)
        for _ in range(6): g=pmul(g,f,N)
    for kk in range(-n,2*n+1):
        if kk==k: continue
        f=[Fr(kk-k),Fr(1)]+[Fr(0)]*(N-2); f4=pmul(pmul(f,f,N),pmul(f,f,N),N); g=pmul(g,inv(f4,N),N)
    return g
def moments(n,mmax):
    loc={k:base_local(n,k) for k in range(-n,2*n+1)}
    out=[]
    for m in range(mmax+1):
        u=Fr(0); v=Fr(0); z5=Fr(0)
        for k in range(-n,2*n+1):
            xk=Fr(n,2)-k
            p=[Fr(1)]+[Fr(0)]*3
            for _ in range(m): p=pmul(p,[xk,Fr(1),Fr(0),Fr(0)],4)
            g=pmul(loc[k],p,4)
            for i in range(1,5):
                r=g[4-i]; c=r*i*(i+1)*(i+2)*(i+3); M=i+4   # (d/dt)^4 (t+k)^{-i} = c/r * (t+k)^{-M}
                if M%2:
                    zc=Fr(2*(2**M-1)); rat=-HS(k,M)-HS(-k,M)
                    if M==7: v+= -Fr(1,2)*c*zc
                    if M==5: z5+= c*zc
                else: rat=-HS(k,M)+HS(-k,M)
                u+= -Fr(1,2)*c*rat
        assert z5==0
        out.append((u,v))
    return out
def run(n,K):
    mo=moments(n,2*K-2)
    odd0=all(mo[m]==(0,0) for m in range(1,2*K-1,2))
    cols=[[mo[i+j] for i in range(K)] for j in range(K)]
    oracle.build=lambda s,blocks:(K,cols)
    r=oracle.measure(7,None)
    target = {(5,16):1541.3201, (7,20):2860.36, (7,22):3057.59}
    assert odd0 and r['precision_ok'] and r['deg'] == K
    assert abs(r['logP'] - target[n,K]) < 0.01
    print(f"n={n} K={K} deg={r['deg']} logQ={r['logP']:.2f} logH={r['logH']:.2f} prec_ok={r['precision_ok']} 奇数次のモーメントが全部0:{odd0}",flush=True)

if __name__ == "__main__":
    for n,K in ((5,16),(7,20),(7,22)):
        run(n,K)
