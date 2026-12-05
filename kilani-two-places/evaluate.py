import sys, json, math, time, os
from fractions import Fraction as Fr
from math import gcd
import mpmath as mp
from moments import primitive, v2int, moments_lemma, det_poly_uv
from sympy import primerange, isprime
from pathlib import Path
Z = json.loads(Path(__file__).with_name("integral-residue.json").read_text()); Bz = Z['B']; Ez = Z['E']; Sz = int(Z['S'])
PREC = Bz+64-Ez-6                       # ∫/2^6 = 奇数、mod 2^PREC で既知
I6 = (Sz >> (Ez+6)) % (1 << PREC); assert I6 & 1
PR = list(primerange(2, 200000))
def padic_eval(P, ynum, w):
    """x = ynum * 2^w（ynum は奇数、mod 2^PREC）。v2(P(x)) を返す（精度に達したら None と下界）。"""
    d = len(P)-1; MOD = 1 << PREC
    if w >= 0:
        acc = 0
        for c in reversed(P): acc = (acc*(ynum << w) + c) % MOD
        off = 0
    else:
        acc = 0; yp = 1                      # Σ q_i y^i 2^{-w(d-i)}
        for i, c in enumerate(P):
            acc = (acc + c*yp*(1 << ((-w)*(d-i)))) % MOD; yp = yp*ynum % MOD
        off = w*d
    if acc == 0: return None, PREC+off
    return v2int(acc)+off, PREC+off
def real_eval(P, xfun):
    lh = math.log(max(abs(x) for x in P)); dps = int(lh/2.3)+300; prev = None
    while True:
        mp.mp.dps = dps; z = xfun(); val = mp.mpf(0)
        for c in reversed(P): val = val*z + c
        cur = float(mp.log(abs(val))) if val != 0 else float('-inf')
        if prev is not None and abs(cur-prev) < 1e-6*max(1, abs(cur)): return cur, int(mp.sign(val)), True
        if dps > 200000: return cur, int(mp.sign(val)), False
        prev = cur; dps = int(dps*1.6)+300
def factor_small(N):
    out = {}; N = abs(N)
    for p in PR:
        if N == 1: break
        if N % p == 0:
            e = 0
            while N % p == 0: N //= p; e += 1
            out[p] = e
    return out, N
def content_breakdown(g, L):
    fg, rg = factor_small(g); fl, rl = factor_small(L)
    v = {}
    for p, e in fg.items(): v[p] = v.get(p, 0)+e
    for p, e in fl.items(): v[p] = v.get(p, 0)-e
    v = {p: e for p, e in v.items() if e}
    part = lambda sel: sum(e*math.log(p) for p, e in v.items() if sel(p))
    d = dict(v2=v.get(2, 0), log2part=part(lambda p: p == 2), log357=part(lambda p: p in (3, 5, 7)),
             log127=part(lambda p: p == 127), logbig=part(lambda p: p > 7 and p != 127),
             v357={p: v.get(p, 0) for p in (3, 5, 7)}, v127=v.get(127, 0),
             big={str(p): e for p, e in sorted(v.items()) if p > 7 and p != 127},
             cof_num_log=(math.log(rg) if rg > 1 else 0.0), cof_num_prime=(bool(isprime(rg)) if 1 < rg < 10**400 else None),
             cof_den_log=(math.log(rl) if rl > 1 else 0.0))
    d['logc'] = math.log(g)-math.log(L)
    return d
def logint(x): return float(mp.log(mp.mpf(abs(x))))
def analyse_poly(coef, tag):
    """coef：X=ζ(7) の多項式（Fraction）。実数と 2 進（X ↔ (128/127)ζ2(7)）で評価。"""
    P, g, L = primitive(coef); d = len(P)-1
    cb = content_breakdown(g, L)
    mp.mp.dps = 50
    H1 = logint(sum(abs(x) for x in P)); Hmax = logint(max(abs(x) for x in P))
    lr, sg, ok = real_eval(P, lambda: mp.zeta(7))
    y = I6*pow(3*127, -1, 1 << PREC) % (1 << PREC)          # (128/127)ζ2(7) = 2^5 * I6/(3*127)
    v, prec = padic_eval(P, y, 5)
    r = dict(tag=tag, deg=d, H1=H1, Hmax=Hmax, logP_real=lr, sign=sg, prec_ok=ok, content=cb,
             v2Q=v, v2Q_prec=prec, v2_c=cb['v2'], lead_log=logint(P[-1]), const_log=logint(P[0]) if P[0] else None)
    # Kilani の正規化：Y=ζ2(7)、Δ_K(Y) = Δ±((128/127)Y)
    coefY = [c*Fr(128, 127)**i for i, c in enumerate(coef)]
    PY, gY, LY = primitive(coefY); cbY = content_breakdown(gY, LY)
    mp.mp.dps = 50
    H1Y = logint(sum(abs(x) for x in PY))
    lrY, sgY, okY = real_eval(PY, lambda: mp.zeta(7)*127/128)
    yY = I6*pow(3, -1, 1 << PREC) % (1 << PREC)              # ζ2(7) = 2^-2 * I6/3
    vY, precY = padic_eval(PY, yY, -2)
    r['kil'] = dict(H1=H1Y, logP_real=lrY, prec_ok=okY, v2Q=vY, v2Q_prec=precY, v2_c=cbY['v2'], logc=cbY['logc'],
                    log357=cbY['log357'], logbig=cbY['logbig'], log127=cbY['log127'])
    r['v2Delta'] = None if v is None else v+cb['v2']
    r['v2Delta_kil'] = None if vY is None else vY+cbY['v2']
    return r, P
def evaluate(n, K, variant="pow6"):
    if n < 1 or n % 2 == 0 or not 1 <= K <= 3*n+1:
        raise ValueError('require positive odd n and 1 <= K <= 3n+1')
    mo = moments_lemma(n, 2*K-2, variant)                    # (b_m, a_m)
    uv = [(b, Fr(127, 128)*a) for b, a in mo]                # L±(x^m) = u + v ζ(7)
    odd_zero = all(mo[m] == (0, 0) for m in range(1, 2*K-1, 2))
    coef = det_poly_uv(uv, K)
    res = dict(variant=variant, n=n, K=K, kappa=K/n, odd_moments_zero=odd_zero)
    full, P = analyse_poly(coef, 'full'); res['full'] = full
    if odd_zero:
        nu = [uv[2*j] for j in range(K)]
        Ka = (K+1)//2; Kb = K//2
        cA = det_poly_uv(nu, Ka); cB = det_poly_uv(nu[1:], Kb) if Kb else [Fr(1)]
        prod = [Fr(0)]*(len(cA)+len(cB)-1)
        for i, x in enumerate(cA):
            for j, yv in enumerate(cB): prod[i+j] += x*yv
        assert prod == coef
        res['factor_check'] = True
        ra, PA = analyse_poly(cA, 'A'); rb, PB = analyse_poly(cB, 'B') if Kb else (None, None)
        res['A'] = ra; res['B'] = rb
    # Kilani の式の値（bits）
    v2f = lambda m: m - bin(m).count('1')
    vand = 2*sum(v2f(i) for i in range(K)); den12 = 4*K*(3*n+1); fac6 = K*6*v2f(n) if variant == 'pow6' else K*v2f(6*n)
    D = 2*K+6*n-1; A3 = 4*(3*n+1)+1+6*v2f(n)
    res['kilani_terms'] = dict(vand=vand, den12=den12, fac6=fac6, sum=vand+den12+fac6,
                               T41=vand+K*(A3-3*math.log2(D)-math.log2(D+1)), asym=(K*K+18*K*n))
    assert full["prec_ok"] and full["kil"]["prec_ok"]
    assert full["v2Q"] is not None and full["kil"]["v2Q"] is not None
    assert full["v2Delta"] == full["v2Delta_kil"]
    return res
