#!/usr/bin/env python3
"""問い3：窓を縮める費用。h=4、b=M、上の t=5 個の端点を 0.67b、残りの 2k+2 個を [0.42b, 0.63b] に等間隔（丸めは floor(x+1/2)）。
k=1..4 を同じ b で比べる。
  A 側：(2.21)・(2.22) の下での log|Δ|/M²（先頭の主小行列式、実数のゼータ値で）。全部の k で数値（mpmath の LU、精度を上げて一致を確認）。
  P 側：log 内容/M²（Δ(X) の有理数の内容に Nn^K・基底の因子を掛けたもの）。厳密に出せるのは k≤2（多変数の補間）。
  不変量：log|Q_prim|/M² = A 側 − P 側（k≤2 で厳密な Q_prim から）。
使い方: window.py <k list> <b list> <out.jsonl> [exact_kmax]"""
import sys, json, math, time
import pearson as D
from flint import arb,arb_mat,ctx

def endpoints(b, k):
    n = 2*k + 2
    low = [0.63 - (0.63 - 0.42)*i/(n - 1) for i in range(n)]
    return [int(math.floor(0.67*b + 0.5))]*5 + [int(math.floor(x*b + 0.5)) for x in low]

def numeric_logdelta(h, b, a, dps0=None):
    P = D.params(h, b, a); N, K = P['N'], P['K']
    hp = D.hankel_parts(h, b, a, 2*N - 2)
    GU, GVs, ds = D.mats(hp, 'E')
    I = list(range(K))
    zs = [h + l for l in hp['ls']]
    bits=max(384,(dps0 or 0)*4)
    while True:
        with ctx.workprec(bits):
            points=[D.zeta_at(s,bits) for s in zs]
            mat=arb_mat([[arb(GU[i][j])+sum(G[i][j]*x for G,x in zip(GVs,points)) for j in I] for i in I])
            value=abs(mat.det()).log()
            if value.is_finite() and value.rad()<arb("1e-10"):
                cur=float(value)
                break
        bits*=2
    lds = 2*sum(D.logd(i) for i in I)
    lNn = D.log_norm_Nn(h, b, a)
    return dict(logDelta_num=cur + lds + K*lNn - K*math.log(hp['L']), bits=bits, K=K, N=N, beta=P['beta'])

if __name__ == "__main__":
    ks = [int(x) for x in sys.argv[1].split(',')]; bs = [int(x) for x in sys.argv[2].split(',')]
    exact_kmax = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    h = 4
    with open(sys.argv[3], 'a') as f:
        for b in bs:
            for k in ks:
                a = endpoints(b, k); err = D.check_range(h, b, a)
                if err:
                    print(json.dumps(dict(h=h, k=k, b=b, a=a, error=err)), file=f, flush=True); continue
                t0 = time.time()
                P = D.params(h, b, a)
                if P['K'] < 1:
                    print(json.dumps(dict(h=h, k=k, b=b, a=a, error='K<1')), file=f, flush=True); continue
                rec = dict(h=h, k=k, b=b, a=a, beta=P['beta'], N=P['N'], K=P['K'], C=P['beta']/(2*b))
                nd = numeric_logdelta(h, b, a)
                rec.update(nd); rec['A_M2'] = nd['logDelta_num']/b**2
                rec['sec_num'] = round(time.time() - t0, 1)
                if k <= exact_kmax:
                    t1 = time.time()
                    r = D.measure(h, b, a, which=('lead',), basis='E', with_rankB=False)
                    m = r['minors']['lead']
                    rec.update(deg=m['deg'], totdeg=m['totdeg'], logQ=m['logQ'], logQ_M2=m['logQ_M2'], P_M2=m['logcontent_M2'],
                               A_exact_M2=m['logDelta_M2'], H=m['H'], sec_exact=round(time.time() - t1, 1))
                print(json.dumps(rec), file=f, flush=True)
                print(f"b={b} k={k} K={P['K']} A/M2={rec['A_M2']:.4f} " + (f"Aex={rec.get('A_exact_M2'):.4f} P/M2={rec.get('P_M2'):.4f} Q/M2={rec.get('logQ_M2'):.4f}" if 'logQ' in rec else '')
                      + f" {time.time()-t0:.1f}s", flush=True)
