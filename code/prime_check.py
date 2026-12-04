#!/usr/bin/env python3
"""外側の素数（K/3<p<=K）ごとに、一般化した局所評価 gamma_out(p)（(4.14) の s・beta 版）が
行列式 Delta_K(X) の Gauss 付値 v_p^G の下界になっているかを、有限の K で厳密に確かめる。
あわせて「余り」 v_p^G - gamma_out（原文の評価より実際に余分に割れている量＝追加の相殺）を出す。
使い方: <mpmath のある python> prime_check.py s K N beta
"""
import sys
from fractions import Fraction as F
import hankel_beta as hb
from math import factorial

def delta_coeffs(s, K, N, beta):
    """hankel_beta.main と同じ構成で、Delta_K(X)=det G_K(X) の係数（有理数）を返す。"""
    h = K - N; mmax = 2*h - 2
    A = [1]
    for a in range(1, N + 1):
        for _ in range(beta - 1): A = hb.polymul(A, [a*a, 1])
    Bp = [1]
    for j in range(N + 1, K + 1): Bp = hb.polymul(Bp, [j*j, 1])
    num = [0]*mmax + A; num = [F(x) for x in num]; dB = len(Bp) - 1
    q = [F(0)]*max(0, len(num) - dB)
    for i in range(len(num) - 1, dB - 1, -1):
        c = num[i]; q[i - dB] = c
        if c:
            for k in range(dB + 1): num[i - dB + k] -= c*Bp[k]
    emax = len(q); Bn = hb.bernoulli(2*emax + 4)
    mu_t = [(-1)**e*Bn[2*e+2]*F(factorial(2*e+s), factorial(s-1)*factorial(2*e+2)) for e in range(emax + 1)]
    Aval = lambda x: sum(c*x**i for i, c in enumerate(A))
    cj = {}
    for j in range(N + 1, K + 1):
        den = 1
        for i in range(N + 1, K + 1):
            if i != j: den *= (i*i - j*j)
        cj[j] = F(Aval(-j*j), den)
    Hs = {}; acc = F(0)
    for j in range(1, K + 1): acc += F(1, j**s); Hs[j] = acc
    u = []; v = []
    for m in range(mmax + 1):
        uu = F(0); vv = F(0)
        for e in range(0, emax - (mmax - m)): uu += q[e + mmax - m]*mu_t[e]
        for j in range(N + 1, K + 1):
            w = cj[j]*(-j*j)**m
            vv += w*j**(s - 1)
            uu += w*(-j**(s - 1)*Hs[j] - F(1, s - 1) + F(1, 2*j))
        u.append(uu); v.append(vv)
    xs = list(range(h + 1))
    ys = [hb.det_frac([[u[i+j] + x*v[i+j] for j in range(h)] for i in range(h)]) for x in xs]
    dd = ys[:]; n = len(xs)
    for k in range(1, n):
        for i in range(n - 1, k - 1, -1): dd[i] = (dd[i] - dd[i-1])/(xs[i] - xs[i-k])
    coef = [F(0)]
    for k in range(n - 1, -1, -1):
        coef = [F(0)] + coef
        for i in range(len(coef) - 1): coef[i] -= xs[k]*coef[i+1]
        coef[0] += dd[k]
    while len(coef) > 1 and coef[-1] == 0: coef.pop()
    return coef

def vp(x, p):
    x = F(x)
    if x == 0: return 10**9
    n, d, k = x.numerator, x.denominator, 0
    while n % p == 0: n //= p; k += 1
    while d % p == 0: d //= p; k -= 1
    return k

def class_cost(l, delta, s, beta):
    c = F(beta, 2); w = [min(F(0), i + c*delta - F(l + s - 1, 2)) if i < l - 2 else F(0) for i in range(l - delta)]
    return -2*sum(w), sum(1 for x in w if x == 0)

def gamma_out(p, s, K, N, beta):
    cost = F(0); zeros = 0
    for a in range(1, (p - 1)//2 + 1):
        l = sum(1 for j in range(1, K + 1) if j % p in (a, p - a))
        delta = (1 if a <= N else 0) + (1 if p - a <= N else 0)
        cc, zz = class_cost(l, delta, s, beta)
        cost += cc; zeros += zz
    zc = [j for j in (p, 2*p) if j <= K]
    if len(zc) == 1: cost += 1
    elif len(zc) == 2: cost += 4; zeros += 1
    r = max(0, K + (beta - 2)*N - (s - 1)*(p - 1)//2)
    return -cost - min(r, zeros)

def fauzan_414(p, K, N):
    v = K - p*(K//p); u = max(0, N + v - p + 1); t = min(N, v) + u
    r = max(0, K + 4*N - 2*p + 2)
    if K < 2*p: return -7*(K - p) + 6*t - 1 - min(r, p - 1 - N + u)
    return -7*(K - p) + 3 + 12*N + 5*t - min(r, p + u)

if __name__ == "__main__":
    s, K, N, beta = map(int, sys.argv[1:5])
    coef = delta_coeffs(s, K, N, beta)
    primes = [p for p in range(7, K + 1) if all(p % d for d in range(2, int(p**0.5) + 1)) and 3*p > K]
    print(f"s={s} K={K} N={N} beta={beta} deg={len(coef)-1}")
    bad = 0
    for p in primes:
        cond = (p*p > 2*K) and (N < p)
        d2 = '（delta=2 の類あり）' if 2*N >= p else ''
        g = gamma_out(p, s, K, N, beta); vG = min(vp(c, p) for c in coef)
        extra = ''
        if s == 5 and beta == 6: extra = f" (4.14)={fauzan_414(p, K, N)}"
        flag = 'OK' if vG >= g else '破れ'
        if vG < g and cond: bad += 1
        print(f"  p={p:3d} 条件(4.9)={'満' if cond else '外'} gamma_out={g}{extra} v_p^G(Delta)={vG} 余り={vG - g} {flag}{d2}")
    print(f"  条件を満たす素数での破れ: {bad}")
