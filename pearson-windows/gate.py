#!/usr/bin/env python3
"""関門 (a)–(d)。(a) (2.18) を直接の和と 30 桁以上で照合：m≤m0 の項は [u^h] を有理数で厳密に、尾は
無限遠での展開 f(x)=Σ e_n x^{-n}（|x|>b で収束）を項別に和を取る（Σ_{m>m0} m^{-s} = ζ(s) − H_{m0}^{(s)}）。
別経路として尾を mp.nsum（dps 90、Richardson、厳密な項）でも出す。(b) 偶数の B と B_1 が 0。
(c) Theorem 2.10：記号の X の Hankel（大きさ m+1）の階数 ≥ m+1−κ、先頭と末尾の小行列式の gcd が定数。
(d) Fauzan h=16 の 172.73（oracle）。"""
import sys, json, math, time
from fractions import Fraction as F
from math import comb
import mpmath as mp
import sympy as sp
import pearson as D
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"kernel-controls"))
import oracle

def exact_term(h, b, a, mm, m):
    """[u^h]{w(m+u)(m+u)^{2mm}}（N=1）を有理数で。"""
    t = h + 1; L = h + 1
    v, s = D.taylor_w(m, t, b, a, L); assert v == 0
    p = [F(comb(2*mm, i))*F(m)**(2*mm - i) if i <= 2*mm else F(0) for i in range(L)]
    return D.mul(s, p, L)[h]

def inf_series(h, b, a, mm, R):
    """f(x)=2x·x^{2mm}·∏(x+c)^{e_c} = x^{E} Σ_r s_r y^r（y=1/x）。返す (E, s)。"""
    t = h + 1; E = 1 + 2*mm; s = [F(1)] + [F(0)]*(R - 1); s[0] = F(2)
    for c in range(-b, b + 1):
        e = D.expo(c, t, b, a)
        if e == 0: continue
        E += e
        ser = []; coef = F(1)
        for n in range(R):
            ser.append(coef*F(c)**n); coef = coef*(e - n)/(n + 1)
        s = D.mul(s, ser, R)
    return E, s

def direct_F(h, b, a, mm, m0, R=160, dps=200):
    mp.mp.dps = dps
    head = sum((exact_term(h, b, a, mm, m) for m in range(b + 1, m0 + 1)), F(0))
    E, s = inf_series(h, b, a, mm, R)
    # f = Σ_r s_r x^{E-r}；n = r-E は 1/x の次数（≥3）
    tail = mp.mpf(0); last = None
    for r, c in enumerate(s):
        n = r - E
        if c == 0: continue
        assert n >= 3, (n, c)
        sh = n + h
        zt = mp.zeta(sh, m0 + 1)   # Σ_{m>m0} m^{-sh}（Hurwitz、桁落ちなし）
        term = mp.mpf(c.numerator)/c.denominator*(-1)**h*comb(n + h - 1, h)*zt
        tail += term; last = term
    return mp.mpf(head.numerator)/head.denominator + tail, float(abs(last)/abs(tail)) if tail else 0.0

def nsum_F(h, b, a, mm, dps=90):
    mp.mp.dps = dps
    def g(m):
        x = exact_term(h, b, a, mm, int(m)); return mp.mpf(x.numerator)/x.denominator
    return mp.nsum(g, [b + 1, mp.inf], method='richardson')

def gate_a(cfgs, log):
    ok_all = True
    for h, b, a in cfgs:
        P = D.params(h, b, a); k = P['k']
        fun = D.functionals(h, b, a, 2*P['N'] - 2)
        for mm in sorted(set([0, 1, 2, 2*P['N'] - 2])):
            C, B = fun[mm]
            mp.mp.dps = 200
            rhs = mp.mpf(C.numerator)/C.denominator
            for j in range(1, k + 1):
                l = 2*j + 1; Bl = B.get(l, F(0))
                rhs += comb(h + 2*j, h)*mp.mpf(Bl.numerator)/Bl.denominator*mp.zeta(h + 2*j + 1)
            lhs, lastterm = direct_F(h, b, a, mm, m0=6*b)
            mp.mp.dps = 200
            rel = float(abs(lhs - rhs)/abs(rhs))
            cancel = float(mp.log10(abs(mp.mpf(C.numerator)/C.denominator)/abs(rhs)))
            lhs2 = nsum_F(h, b, a, mm)
            mp.mp.dps = 200
            rel2 = float(abs(lhs2 - rhs)/abs(rhs))
            ok = rel < 1e-30
            ok_all &= ok
            print(json.dumps(dict(gate='a', h=h, b=b, a=a, k=k, P=f"Y^{mm}", F_218=mp.nstr(rhs, 35), rel_err_inf_expansion=rel,
                                  last_tail_term=lastterm, rel_err_nsum_richardson_dps90=rel2, log10_C_over_F=cancel, pass30=ok)), file=log, flush=True)
    return ok_all

def gate_b(cfgs, log):
    ok_all = True
    for h, b, a in cfgs:
        P = D.params(h, b, a); k = P['k']
        fun = D.functionals(h, b, a, 2*P['N'] - 2)
        bad = [(m, l) for m, (C, B) in enumerate(fun) for l, c in B.items() if c != 0 and (l % 2 == 0 or l == 1)]
        maxl = max(max((l for l, c in B.items() if c != 0), default=0) for C, B in fun)
        # 極の位数（N=1 の w の Laurent）と 0 での位数
        t = h + 1; orders = {}
        for j in range(-max(a), max(a) + 1):
            v, s = D.taylor_w(j, t, b, a, 1)
            if v < 0: orders[j] = -v
        ok = (not bad) and maxl <= 2*k + 1 and max(orders.values()) <= 2*k + 2 and orders.get(0) == 2*k + 1
        ok_all &= ok
        print(json.dumps(dict(gate='b', h=h, b=b, a=a, k=k, nonzero_even_or_B1=len(bad), max_l_with_B=maxl,
                              max_pole_order=max(orders.values()), order_at_0=orders.get(0), pass_=ok)), file=log, flush=True)
    return ok_all

def gate_c(cfgs, log):
    X = sp.Symbol('X'); ok_all = True
    for h, b, a in cfgs:
        P = D.params(h, b, a); kap = P['kappa']; beta = P['beta']; k = P['k']; assert k == 1
        hp = D.hankel_parts(h, b, a, beta + k - 1)
        U, V = hp['U'], hp['Vs'][0]
        mmax = (beta + k - 1)//2
        for m in range(kap, mmax + 1):
            n = m + 1
            GU = [[U[i + j] for j in range(n)] for i in range(n)]; GV = [[V[i + j] for j in range(n)] for i in range(n)]
            r73 = D.rank_int([[3*GU[i][j] + 7*GV[i][j] for j in range(n)] for i in range(n)])
            Kc = n - kap
            lead = D.minor_poly(GU, [GV], list(range(Kc)), list(range(Kc)))
            trail = D.minor_poly(GU, [GV], list(range(kap, n)), list(range(kap, n)))
            pl = sp.Poly(sum(v*X**kk[0] for kk, v in lead.items()), X) if lead else sp.Poly(0, X)
            pt = sp.Poly(sum(v*X**kk[0] for kk, v in trail.items()), X) if trail else sp.Poly(0, X)
            if pl.is_zero and pt.is_zero: gdeg = None
            elif pl.is_zero: gdeg = pt.degree()
            elif pt.is_zero: gdeg = pl.degree()
            else: gdeg = sp.gcd(pl, pt).degree()
            ok = (r73 >= Kc) and (gdeg == 0)
            ok_all &= ok
            print(json.dumps(dict(gate='c', h=h, b=b, a=a, m=m, size=n, bound=Kc, rank_at_7_3=r73,
                                  deg_lead=None if pl.is_zero else pl.degree(), deg_trail=None if pt.is_zero else pt.degree(),
                                  gcd_deg=gdeg, pass_=ok)), file=log, flush=True)
    return ok_all

def gate_d(log):
    r = oracle.measure(7, [(oracle.fauzan(17, 1, 6), 16)])
    ok = abs(r['logP'] - 172.73) < 0.01
    print(json.dumps(dict(gate='d', K=17, N=1, beta=6, deg=r['deg'], logP=r['logP'], pass_=ok)), file=log, flush=True)
    return ok

if __name__ == "__main__":
    log = sys.stdout
    cfg_a = [(4, 8, [7, 7, 7, 7, 7, 6, 5, 4, 3]), (4, 9, [8, 8, 8, 8, 8, 8, 6, 3, 2]), (2, 8, [7, 7, 7, 6, 5, 4, 3]),
             (2, 10, [7, 7, 7, 6, 6, 6, 5, 5, 4]), (4, 10, [9, 9, 9, 9, 9, 9, 9, 1, 1])]
    t0 = time.time()
    A = gate_a(cfg_a, log); print(f"# gate a: {A}  ({time.time()-t0:.1f}s)", flush=True)
    Bk = gate_b(cfg_a + [(4, 30, [20]*5 + [19, 18, 17, 16]), (4, 20, [13]*5 + [13, 12, 11, 10, 9, 8, 7, 7])], log)
    print(f"# gate b: {Bk}", flush=True)
    Cc = gate_c([(4, 8, [7, 7, 7, 7, 7, 6, 5, 4, 3]), (4, 12, [11]*7 + [2, 2]), (2, 10, [7, 7, 7, 6, 5, 4, 3]),
                 (4, 30, [20]*5 + [19, 18, 17, 16])], log)
    print(f"# gate c: {Cc}", flush=True)
    Dd = gate_d(log); print(f"# gate d: {Dd}", flush=True)
    print(f"# 関門の全体: {'通過' if (A and Bk and Cc and Dd) else '不通過'}  ({time.time()-t0:.1f}s)", flush=True)

    assert A and Bk and Cc and Dd
