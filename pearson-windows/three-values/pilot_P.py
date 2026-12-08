# 監査の下見：(2.28)-(2.32) の連続の極限 P = ∫_ε L(u) du − (2q+h+6)Cε を素直に書き、論文の 3 窓と比べる〔数値〕
import numpy as np, sys, json, time
def setup(h,k,A1,lower):
    t = h + 1
    q = t + 2*k + 2
    upper = sorted(A1, reverse=True) if np.ndim(A1) else [A1]*t
    if len(upper) != t or len(lower) != 2*k + 2:
        raise ValueError("Incorrect endpoint count")
    al = np.array(upper + list(lower), float)
    C=(al.sum()-t)/2; return t,q,al,C
def Hmax(T,lam,b,nu,kind):
    # kind 0: not good (lam already shifted), 1: good multi, 2: good single
    # returns max_{0<=m<=b} T m - g(m), vectorized over pieces
    lamq=lam.astype(float)
    best=np.zeros_like(lamq)
    vert=(T-lamq)/2.0
    cands=[np.zeros_like(lamq), b.astype(float), np.floor(vert), np.ceil(vert), np.floor(nu-lamq), np.ceil(nu-lamq)]
    for m in cands:
        m=np.clip(m,0,b)
        val=T*m-(m*m+lamq*m)
        single=(kind==2)
        val=np.where(single, np.minimum(val, (T-nu)*m), val)
        best=np.maximum(best,val)
    return best
def L_of_u(u,t,q,al,C):
    lo=al[t:]; a1=al[0]; astar=lo.max()
    nu=np.sum(np.floor(2*lo/u))-2*np.sum(np.floor((1-al[:t])/u))
    # breakpoints in v in (0,u/2)
    bp=[0.0,u/2]
    for a in list(al)+[1.0]:
        for s in (1,-1):
            # (a+s v)/u integer -> v = s*(m u - a)
            m0=np.floor(a/u)-1;
            for m in (m0,m0+1,m0+2,m0+3):
                v=s*(m*u-a)
                if 0<v<u/2: bp.append(v)
    # good-flag lines: a1+v+Um*u=u, a1-v+Up*u=u  (Um,Up integer)
    for U in range(-2,int(np.ceil(1/u))+3):
        for v in ((1-U)*u-a1, a1+U*u-u):
            if 0<v<u/2: bp.append(v)
    bp=np.unique(np.array(bp)); mid=(bp[1:]+bp[:-1])/2; w=np.diff(bp)
    v=mid
    c=lambda a:np.floor((a+v)/u)+np.floor((a-v)/u)+1
    c1=c(1.0); ca=np.array([c(a) for a in al])
    lam=nu+t*c1-ca.sum(0); b=ca[t:].sum(0)
    Up=np.floor((astar+v)/u); Um=np.floor((astar-v)/u)
    good=(a1+v+Um*u<u)&(a1-v+Up*u<u)
    single=(Up+Um<=0)
    kind=np.where(good,np.where(single,2,1),0)
    lamsh=np.where(kind==0,lam-t,lam)
    nuv=np.full_like(v,nu)
    F=lambda T: T*C-np.sum(w*Hmax(T,lamsh,b,nuv,kind))/u*u  # ∫ dv (per M classes)
    # concave in T: integer ternary search
    lo_T=int(np.min(lamsh))-5; hi_T=int(np.max(lamsh)+2*np.max(b))+5
    while hi_T-lo_T>2:
        m1=lo_T+(hi_T-lo_T)//3; m2=hi_T-(hi_T-lo_T)//3
        if F(m1)<F(m2): lo_T=m1+1
        else: hi_T=m2-1
    Ts=range(lo_T-1,hi_T+2); vals=[F(T) for T in Ts]; i=int(np.argmax(vals))
    j0=np.floor(2*C/u); fact=2*C*j0-u*j0*(j0+1)/2
    return vals[i]-fact, list(Ts)[i]
def P_cont(h,k,A1,lower,eps,nfine=20000,ncoarse=4000,umax=None):
    t,q,al,C=setup(h,k,A1,lower)
    if umax is None: umax=max(2*C,2.0)+0.3
    # grid: geometric on [eps,0.1], uniform on [0.1,umax]; midpoint rule
    g1=np.geomspace(eps,0.1,ncoarse+1); g2=np.linspace(0.1,umax,nfine+1)
    edges=np.concatenate([g1,g2[1:]]); mids=(edges[1:]+edges[:-1])/2; du=np.diff(edges)
    Ls=np.array([L_of_u(u,t,q,al,C)[0] for u in mids])
    integ=float(np.sum(Ls*du)); pen=(2*q+h+6)*C*eps
    return dict(C=C,integral=integ,penalty=pen,P=integ-pen,L_end=float(Ls[-1]),L_min=float(Ls.min()))
