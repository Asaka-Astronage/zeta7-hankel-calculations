#!/usr/bin/env python3
"""問い4 の小さな数値：線 Re z = b+½ の Abel–Plana
  F_h(P) = r(P) + I'(P),  r(P) = −(wP)^{(h−1)}(b+½)/h!（有理数）,
  I'(P) = 2∫_0^∞ Im g(b+½+iy)/(e^{2πy}+1) dy,  g = (wP)^{(h)}/h!
(1) 恒等式を数値積分で確かめる（P=1,Y,Y²）。(2) r の Hankel の階数（≤h のはず）。
(3) 先頭の主小行列式で log|det H_F|・log|det H_{I'}|・log|det H_r の寄与| を比べる（X=ζ(h+3)、単項式の基底）。"""
import sys, json, math
from fractions import Fraction as F
from math import comb
import mpmath as mp
import pearson as D

def taylor_w_frac(x0, t, b, a, L):
    s = [F(1)] + [F(0)]*(L - 1)
    s = D.mul(s, [2*x0, F(2)] + [F(0)]*(L - 2), L)
    for c in range(-b, b + 1):
        e = D.expo(c, t, b, a)
        if e == 0: continue
        z = x0 + c; out = []; coef = F(1); ze = z**e; iz = 1/z
        for n in range(L):
            out.append(ze*coef); coef = coef*(e - n)/(n + 1)*iz
        s = D.mul(s, out, L)
    return s

def r_func(h, b, a, mmax):
    x0 = F(2*b + 1, 2); t = h + 1; L = h
    s = taylor_w_frac(x0, t, b, a, L)
    out = []
    for m in range(mmax + 1):
        p = [F(comb(2*m, i))*x0**(2*m - i) if i <= 2*m else F(0) for i in range(L)]
        out.append(-D.mul(s, p, L)[h - 1]/h)     # −(1/h!)·(h−1)!·[ε^{h−1}]
    return out

def g_complex(z, h, b, a, m):
    t = h + 1; L = h + 1
    s = [mp.mpc(0)]*L; s[0] = 2*z; s[1] = mp.mpc(2)
    for c in range(-b, b + 1):
        e = D.expo(c, t, b, a)
        if e == 0: continue
        zz = z + c; ser = []; coef = mp.mpf(1)
        for n in range(L):
            ser.append(coef*zz**(e - n)); coef = coef*(e - n)/(n + 1)
        s = [sum(s[i]*ser[j - i] for i in range(j + 1)) for j in range(L)]
    p = [comb(2*m, i)*z**(2*m - i) if i <= 2*m else 0 for i in range(L)]
    return sum(s[i]*p[h - i] for i in range(h + 1))

if __name__ == "__main__":
    cfgs = [(4, 8, [7, 7, 7, 7, 7, 6, 5, 4, 3]), (4, 30, [20]*5 + [19, 18, 17, 16]), (4, 30, [20]*9), (2, 20, [13]*4 + [12, 11, 10])]
    for h, b, a in cfgs:
        P = D.params(h, b, a); N, K = P['N'], P['K']
        fun = D.functionals(h, b, a, 2*N - 2)
        r = r_func(h, b, a, 2*N - 2)
        rec = dict(h=h, b=b, a=a, N=N, K=K)
        # (1) 恒等式
        errs = []
        for m in (0, 1, 2):
            mp.mp.dps = 400; z7 = mp.zeta(h + 3)
            C, B = fun[m]; Fv = mp.mpf(C.numerator)/C.denominator + comb(h + 2, h)*mp.mpf(B.get(3, F(0)).numerator)/B.get(3, F(1)).denominator*z7
            rv = mp.mpf(r[m].numerator)/r[m].denominator
            mp.mp.dps = 50
            c0 = mp.mpf(2*b + 1)/2
            Ip = 2*mp.quad(lambda y: mp.im(g_complex(mp.mpc(c0, y), h, b, a, m))/(mp.exp(2*mp.pi*y) + 1), [0, 1, 4, 12, mp.inf])
            mp.mp.dps = 400
            errs.append(float(abs(Fv - rv - Ip)/max(abs(Fv), abs(rv))))
            if m == 0: rec['F0'] = mp.nstr(Fv, 12); rec['r0'] = mp.nstr(rv, 12); rec['I0'] = mp.nstr(Ip, 12)
        rec['AP_rel_err_P=1,Y,Y2'] = errs
        # (2) r の Hankel の階数
        Lr = 1
        for x in r: Lr = Lr*x.denominator//math.gcd(Lr, x.denominator)
        R = [int(x*Lr) for x in r]
        rec['rank_r_hankel_NxN'] = D.rank_int([[R[i + j] for j in range(N)] for i in range(N)])
        # (3) 行列式（先頭の主小行列式、単項式）
        mp.mp.dps = 3000; z7 = mp.zeta(h + 3)
        Fm = [mp.mpf(C.numerator)/C.denominator + comb(h + 2, h)*mp.mpf(B.get(3, F(0)).numerator)/B.get(3, F(1)).denominator*z7 for C, B in fun]
        rm = [mp.mpf(x.numerator)/x.denominator for x in r]
        HF = mp.matrix(K, K); HI = mp.matrix(K, K); HR = mp.matrix(K, K)
        for i in range(K):
            for j in range(K):
                HF[i, j] = Fm[i + j]; HR[i, j] = rm[i + j]; HI[i, j] = Fm[i + j] - rm[i + j]
        dF = mp.det(HF); dI = mp.det(HI)
        rec['logdet_F'] = float(mp.log(abs(dF))); rec['logdet_Iprime'] = float(mp.log(abs(dI)))
        rec['logabs_detF_minus_detI'] = float(mp.log(abs(dF - dI))) if dF != dI else None
        rec['sign_F'] = int(mp.sign(dF)); rec['sign_I'] = int(mp.sign(dI))
        ex = D.measure(h, b, a, which=('lead',), basis='mono', with_rankB=False)
        rec['logdet_F_exact_route'] = ex['minors']['lead']['logDelta'] - K*ex['logNn']
        print(json.dumps(rec), flush=True)
