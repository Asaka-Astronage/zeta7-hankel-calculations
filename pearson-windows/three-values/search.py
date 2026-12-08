# 問い3：端点（A1、下の 2k+2 個）と η の局所探索（自前の Nelder–Mead、乱択の出発点）。目的は margin = P − A（fast 版）〔数値〕
import sys, json, time, itertools, numpy as np, multiprocessing as mp
import margin as Mg
H=4
def unpack(x,k):
    A1=float(x[0]); lo=[float(v) for v in x[1:2*k+3]]; eta=float(x[2*k+3]); return A1,lo,eta
def feasible(x,k):
    A1,lo,eta=unpack(x,k)
    if not (0.05<=A1<0.99 and 0.3<=eta<=2.5): return False
    if any(v<0 or v>A1 for v in lo): return False
    C=(5*A1+sum(lo)-5)/2
    return 2*C>=0.1
OBJ='m'
def f(x,k):
    if not feasible(x,k): return -1e3, None
    A1,lo,eta=unpack(x,k)
    try:
        r=Mg.margin(H,k,A1,lo,eta=eta,eps=1/2000)
    except Exception as e:
        return -1e3, None
    C=r['C']
    if OBJ.startswith('Cge'):   # C ≥ C0 の下で margin を最大（C0 未満は罰）
        C0=float(OBJ[3:]); val=r['margin']-100*max(0.0,C0-C)
    else:
        val={'m':r['margin'],'mC':r['margin']/C,'mC2':r['margin']/C**2}[OBJ]
    return val, r
def nm(x0,k,steps,maxev=400,tol=1e-5):
    n=len(x0); X=[np.array(x0,float)]
    for i in range(n):
        y=np.array(x0,float); y[i]+=steps[i]
        if not feasible(y,k): y[i]-=2*steps[i]
        X.append(y)
    F=[-f(x,k)[0] for x in X]; ev=n+1
    while ev<maxev:
        o=np.argsort(F); X=[X[i] for i in o]; F=[F[i] for i in o]
        if abs(F[-1]-F[0])<tol: break
        c=np.mean(X[:-1],0); xr=c+(c-X[-1]); fr=-f(xr,k)[0]; ev+=1
        if fr<F[0]:
            xe=c+2*(c-X[-1]); fe=-f(xe,k)[0]; ev+=1
            if fe<fr: X[-1],F[-1]=xe,fe
            else: X[-1],F[-1]=xr,fr
        elif fr<F[-2]: X[-1],F[-1]=xr,fr
        else:
            xc=c+0.5*(X[-1]-c); fc=-f(xc,k)[0]; ev+=1
            if fc<F[-1]: X[-1],F[-1]=xc,fc
            else:
                for i in range(1,n+1):
                    X[i]=X[0]+0.5*(X[i]-X[0]); F[i]=-f(X[i],k)[0]; ev+=1
    i=int(np.argmin(F)); return X[i],-F[i],ev
def job(args):
    global OBJ
    tag,k,x0,free_eta,OBJ=args; t0=time.time()
    x0=np.array(x0,float); m0,_=f(x0,k)
    steps=[0.03]+[0.03]*(2*k+2)+[0.15 if free_eta else 0.0]
    if not free_eta:
        # η を固定：NM の次元から外す
        def fk(xs): return np.concatenate([xs,[x0[-1]]])
        best=x0[:-1]; bm=m0; ev=0
        for rnd,sc in enumerate((1.0,0.3)):
            xb,mb,e=nm_wrap(best,k,[s*sc for s in steps[:-1]],fk); ev+=e
            if mb>bm: best,bm=xb,mb
        xbest=fk(best)
    else:
        best=x0; bm=m0; ev=0
        for sc in (1.0,0.3):
            xb,mb,e=nm(best,k,[s*sc for s in steps]); ev+=e
            if mb>bm: best,bm=xb,mb
        xbest=best
    obj,r=f(xbest,k)
    A1,lo,eta=unpack(xbest,k)
    m=r['margin'] if r else None
    return dict(tag=tag,k=k,obj=OBJ,objval=obj,free_eta=free_eta,start=list(map(float,x0)),obj0=m0,margin=m,A1=A1,lower=sorted(lo,reverse=True),eta=eta,
                A=r['A'] if r else None,P=r['P'] if r else None,P_int=r['P_int'] if r else None,P_pen=r['P_pen'] if r else None,
                C=r['C'] if r else None,evals=ev,sec=time.time()-t0)
def nm_wrap(xs0,k,steps,fk):
    # η 固定の NM（f を包む）
    global f
    f0=f
    def g(xs,k): return f0(fk(xs),k)
    def feas(xs,k): return feasible(fk(xs),k)
    n=len(xs0); X=[np.array(xs0,float)]
    for i in range(n):
        y=np.array(xs0,float); y[i]+=steps[i]
        if not feas(y,k): y[i]-=2*steps[i]
        X.append(y)
    F=[-g(x,k)[0] for x in X]; ev=n+1
    while ev<400:
        o=np.argsort(F); X=[X[i] for i in o]; F=[F[i] for i in o]
        if abs(F[-1]-F[0])<1e-5: break
        c=np.mean(X[:-1],0); xr=c+(c-X[-1]); fr=-g(xr,k)[0]; ev+=1
        if fr<F[0]:
            xe=c+2*(c-X[-1]); fe=-g(xe,k)[0]; ev+=1
            if fe<fr: X[-1],F[-1]=xe,fe
            else: X[-1],F[-1]=xr,fr
        elif fr<F[-2]: X[-1],F[-1]=xr,fr
        else:
            xc=c+0.5*(X[-1]-c); fc=-g(xc,k)[0]; ev+=1
            if fc<F[-1]: X[-1],F[-1]=xc,fc
            else:
                for i in range(1,n+1):
                    X[i]=X[0]+0.5*(X[i]-X[0]); F[i]=-g(X[i],k)[0]; ev+=1
    i=int(np.argmin(F)); return X[i],-F[i],ev
D4=[.63,.60,.58,.57,.54,.52,.49,.47,.44,.42]; D33=[.63,.60,.56,.52,.49,.45]
def rule(k,A1=0.67): return list(np.linspace(0.63,0.42,2*k+2)*A1/0.67)
def starts(k,rng):
    S=[]
    if k==3:
        for idx in itertools.combinations(range(10),8):
            S.append(("d4drop2_"+"".join(str(i) for i in sorted(set(range(10))-set(idx))),[0.67]+[D4[i] for i in idx]+[0.6]))
        for add in ((0.66,0.42),(0.58,0.42),(0.42,0.39),(0.54,0.47),(0.65,0.62)):
            S.append(("d33plus_%g_%g"%add,[0.67]+sorted(D33+list(add),reverse=True)+[0.6]))
    else:
        S.append(("d4",[0.67]+D4+[0.6]))
    S.append(("rule",[0.67]+rule(k)+[0.6]))
    for A1 in (0.60,0.63,0.70,0.72,0.75):
        S.append(("rule_A1_%g"%A1,[A1]+rule(k,A1)+[0.6]))
    base=[s for s in S]
    for i in range(12 if k==3 else 10):
        tag,x=base[rng.integers(len(base))]; x=np.array(x)
        x[:-1]+=rng.normal(0,0.03,len(x)-1); x[1:-1]=np.clip(x[1:-1],0,x[0]);
        S.append(("rand%d_%s"%(i,tag),list(x)))
    return S
if __name__=="__main__":
    k=int(sys.argv[1]); free=sys.argv[2]=="eta"; obj=sys.argv[3]
    rng=np.random.default_rng(12345+k)
    S=starts(k,rng)
    if len(sys.argv)>4:  # 出発点の数を絞る（先頭の n 個と乱択）
        n=int(sys.argv[4]); idx=[0,9,18,27,36,44] if k==3 else []
        S=[S[i] for i in idx if i<len(S)]+[s for s in S if s[0].startswith('rule')][:3]+[s for s in S if s[0].startswith('d4')][:1]
        S=S[:n]
    out=open(f"search_k{k}_{'eta' if free else 'fix'}_{obj}.jsonl","a")
    t0=time.time()
    with mp.Pool(8) as pool:
        for r in pool.imap_unordered(job,[(tag,k,x,free,obj) for tag,x in S]):
            out.write(json.dumps(r)+"\n"); out.flush()
            print(f"{r['tag']:28s} obj={r['obj']} {r['obj0']:+.4f} → {r['objval']:+.4f} margin={r['margin']:+.4f} A1={r['A1']:.4f} lo={[round(v,4) for v in r['lower']]} η={r['eta']:.3f} A={r['A']} P={r['P']} C={r['C']} ev={r['evals']} {r['sec']:.0f}s",flush=True)
    print("total",time.time()-t0)
