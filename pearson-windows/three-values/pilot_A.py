# 監査の下見：(2.24)-(2.26) の A を節点ごとの min-max（エントロピーで平滑化した鏡像降下）で粗く出す〔数値〕
# 最後に、得た重み w を固定して細かい y の格子で max を取り直す（格子の粗さで A が下に出る向きを消す）
import numpy as np, sys, json, time
def f(x): return np.where(x>0, x*np.log(np.where(x>0,x,1))-x, 0.0)
def prim(U,y):
    y=np.maximum(y,1e-300)
    r2=U*U+y*y
    return 0.5*U*np.log(np.where(r2>0,r2,1.0))-U+y*np.arctan(U/y)
def Gfun(y,eta,t,al):
    q=len(al); lo=al[t:]
    S=f(2*lo).sum()-2*f(1-al[:t]).sum()
    base=1+eta*y
    def I(a): return prim(base+a,y)-prim(base-a,y)
    G=S+t*I(1.0)-sum(I(a) for a in al)
    return G,S
def Kmat(y,eta,xi,tau):
    Z=(1+(eta+1j)*y)**2
    d1=np.abs(Z[:,None]-xi[None,:]); d2=np.abs(Z[:,None]-np.conj(xi)[None,:])
    return np.log(np.maximum(d1,tau))+np.log(np.maximum(d2,tau))
def solve_knot(a,K,s,iters=1500):
    L=K.shape[1]; w=np.full(L,1.0/L)
    if s==0: return w,float(a.max())
    best=(np.inf,w)
    for beta in (3,10,30,100,300,1000):
        lr=0.5/(s*beta*np.abs(K).max()**2+1e-9)*beta  # crude
        lr=1.0/(s*np.abs(K).max())
        for it in range(iters//6):
            val=a+s*(K@w); m=val.max(); p=np.exp(beta*(val-m)); p/=p.sum()
            g=s*(K.T@p)
            w=w*np.exp(-lr*g/ (1+0.0*it)); w/=w.sum()
            if m<best[0]: best=(m,w.copy())
    return best[1],best[0]
def A_pilot(h,k,A1,lower,eta=0.6,tau=0.02,ny=1200,nfine=20000,ncent=40):
    t = h + 1
    upper = sorted(A1, reverse=True) if np.ndim(A1) else [A1]*t
    if len(upper) != t or len(lower) != 2*k + 2:
        raise ValueError("Incorrect endpoint count")
    al = np.array(upper + list(lower))
    C = (al.sum() - t) / 2
    y=np.linspace(0,5,ny); G,S=Gfun(y,eta,t,al); a=G-2*np.pi*y
    yc=np.linspace(0,3.0,ncent); Zc=(1+(eta+1j)*yc)**2
    xi=np.concatenate([Zc,0.85*Zc,1.15*Zc+0.0j])
    K=Kmat(y,eta,xi,tau)
    yf=np.linspace(0,5,nfine); Gf,_=Gfun(yf,eta,t,al); af=Gf-2*np.pi*yf; Kf=Kmat(yf,eta,xi,tau)
    knots=np.concatenate([[0],C*(2*np.arange(40)+1)/80,[C]])
    V=[];Vc=[]
    for s in knots:
        w,vc=solve_knot(a,K,s); Vc.append(vc)
        V.append(float((af+s*(Kf@w)).max()))
    V=np.array(V); Vc=np.array(Vc)
    intV=np.trapezoid(V,knots); intVc=np.trapezoid(Vc,knots)
    extra=-2*C*C*np.log(2*C)+3*C*C
    return dict(C=C,S=float(S),V0=float(V[0]),intV=float(intV),A=float(intV+extra),A_coarse=float(intVc+extra),tail_at5=float(af[-1]))
