# Fauzan 型 Hankel 行列式の原始整数多項式 P_K を厳密に作り、log P_K(zeta(s))/K^2 を測る。
# W(t) = D_N(t)^beta / D_K(t),  h = K-N,  mu_{s,X} は Calegari (Persiflage 2026-09-24) の定義。
# 使い方: python hankel_beta.py s K N beta
import sys, math
from fractions import Fraction as F
from math import factorial, gcd
import mpmath as mp

def bernoulli(n):
    B=[F(0)]*(n+1); B[0]=F(1)
    for m in range(1,n+1):
        s=F(0)
        for k in range(m): s+=math.comb(m+1,k)*B[k]
        B[m]=-s/(m+1)
    return B

def polymul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r

def det_frac(M):
    n=len(M); M=[row[:] for row in M]; d=F(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return F(0)
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]; inv=1/M[c][c]
        for r in range(c+1,n):
            if M[r][c]!=0:
                f=M[r][c]*inv
                Mr=M[r]; Mc=M[c]
                for k in range(c+1,n): Mr[k]-=f*Mc[k]
    return d

def determinant_coefficients(s,K,N,beta):
    h=K-N; mmax=2*h-2
    A=[1]
    for a in range(1,N+1):
        for _ in range(beta-1): A=polymul(A,[a*a,1])       # (t+a^2), low->high
    Bp=[1]
    for j in range(N+1,K+1): Bp=polymul(Bp,[j*j,1])
    # quotient of A*t^mmax by Bp (monic)
    num=[0]*mmax+A; num=[F(x) for x in num]; dB=len(Bp)-1
    q=[F(0)]*max(0,len(num)-dB)
    for i in range(len(num)-1,dB-1,-1):
        c=num[i]; q[i-dB]=c
        if c:
            for k in range(dB+1): num[i-dB+k]-=c*Bp[k]
    # Q_m(t) = polynomial part of A t^m / Bp = sum_{e>=0} q[e+mmax-m] t^e
    emax=len(q)
    Bn=bernoulli(2*emax+4)
    mu_t=[(-1)**e*Bn[2*e+2]*F(factorial(2*e+s),factorial(s-1)*factorial(2*e+2)) for e in range(emax+1)]
    Aval=lambda x: sum(c*x**i for i,c in enumerate(A))
    cj={}
    for j in range(N+1,K+1):
        den=1
        for i in range(N+1,K+1):
            if i!=j: den*=(i*i-j*j)
        cj[j]=F(Aval(-j*j),den)
    Hs={}; acc=F(0)
    for j in range(1,K+1): acc+=F(1,j**s); Hs[j]=acc
    u=[]; v=[]
    for m in range(mmax+1):
        uu=F(0); vv=F(0)
        for e in range(0,emax-(mmax-m)):
            uu+=q[e+mmax-m]*mu_t[e]
        for j in range(N+1,K+1):
            w=cj[j]*(-j*j)**m
            vv+=w*j**(s-1)
            uu+=w*(-j**(s-1)*Hs[j]-F(1,s-1)+F(1,2*j))
        u.append(uu); v.append(vv)
    xs=list(range(h+1)); ys=[]
    for x in xs:
        ys.append(det_frac([[u[i+j]+x*v[i+j] for j in range(h)] for i in range(h)]))
    # Newton interpolation -> coefficients
    dd=ys[:]; n=len(xs)
    for k in range(1,n):
        for i in range(n-1,k-1,-1): dd[i]=(dd[i]-dd[i-1])/(xs[i]-xs[i-k])
    coef=[F(0)]
    for k in range(n-1,-1,-1):
        coef=[F(0)]+coef
        for i in range(len(coef)-1): coef[i]-=xs[k]*coef[i+1]
        coef[0]+=dd[k]
    while len(coef)>1 and coef[-1]==0: coef.pop()
    return coef

def main(s,K,N,beta):
    h=K-N
    coef=determinant_coefficients(s,K,N,beta)
    L=1
    for c in coef: L=L*c.denominator//gcd(L,c.denominator)
    ints=[int(c*L) for c in coef]; g=0
    for x in ints: g=gcd(g,abs(x))
    P=[x//g for x in ints]
    out={}
    for dps in (4000,7000):
        mp.mp.dps=dps; z=mp.zeta(s); val=mp.mpf(0)
        for c in reversed(P): val=val*z+c
        out[dps]=val
    lv=[float(mp.log(abs(out[d]))) for d in out]
    sign=[int(mp.sign(out[d])) for d in out]
    hgt=max(abs(x) for x in P)
    print(f"s={s} K={K} N={N} beta={beta} h={h} deg={len(P)-1} sign={sign} logP={lv} logP/K^2={lv[-1]/K**2:.6f} log height={float(mp.log(hgt)):.1f}")

if __name__=="__main__":
    main(*map(int,sys.argv[1:5]))
