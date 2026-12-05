#!/usr/bin/env python3
"""一般化 Hankel 行列式。核 W_r(t) = t^c ∏(t+j²)^{a_j} / ∏_{j∈S}(t+j²) のモーメント汎関数 μ_X
（Prévost の測度 w_s のモーメント＋極の Stieltjes の寄与、X は ζ(s) の代わり）で、列のブロック付きの一般化 Hankel 行列
  M_{i,(r,k)} = μ_X(W_r t^{i+k})   (0<=i<h, ブロック r の中で 0<=k<h_r, Σh_r = h)
を作り、det M(X) を有理数で厳密に出して原始整数多項式 P にし、log|P(ζ(s))| を測る。
一本のブロックで W = D_N^β/D_K（零点 a_j=β-1 (j<=N)、極 S={N+1..K}）、h=K-N なら hankel_beta.py と同じ。

使い方（ライブラリ）:
  from oracle import Kernel, measure, fauzan
  r = measure(7, [(fauzan(40,4,8), 36)])      # -> dict(logP, deg, sign, logH, logDelta, logcontent, ...)
使い方（コマンド）:  <mpmath のある python> oracle.py s K N beta    （hankel_beta.py と同じ行を出す）
"""
import sys, math
from fractions import Fraction as F
from math import factorial, gcd
import mpmath as mp

_BERN = [F(1)]
def bernoulli_upto(n):
    B = _BERN
    for m in range(len(B), n + 1):
        s = F(0)
        for k in range(m): s += math.comb(m + 1, k)*B[k]
        B.append(-s/(m + 1))
    return B

def polymul(a, b):
    r = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x*y
    return r

class Kernel:
    """W(t) = t^c * prod_j (t+j^2)^{zeros[j]} / prod_{j in poles} (t+j^2)。zeros と poles は重ならない、極は単純。"""
    def __init__(self, zeros=None, poles=(), c=0):
        self.zeros = {int(j): int(a) for j, a in (zeros or {}).items() if a}
        self.poles = sorted(set(int(j) for j in poles))
        self.c = int(c)
        assert all(j >= 1 for j in self.poles) and all(j >= 1 for j in self.zeros)
        assert not (set(self.zeros) & set(self.poles)), "零点と極が重なる"
        assert all(a > 0 for a in self.zeros.values()) and self.c >= 0
        A = [0]*self.c + [1]
        for j, a in sorted(self.zeros.items()):
            for _ in range(a): A = polymul(A, [j*j, 1])
        self.A = A
        Bp = [1]
        for j in self.poles: Bp = polymul(Bp, [j*j, 1])
        self.B = Bp
    def __repr__(self):
        return f"Kernel(zeros={self.zeros}, poles={self.poles[0] if self.poles else ''}..{self.poles[-1] if self.poles else ''}[{len(self.poles)}], c={self.c})"

def fauzan(K, N, beta):
    if not (0 <= N < K and beta >= 1):
        raise ValueError("require 0 <= N < K and beta >= 1")
    return Kernel({a: beta - 1 for a in range(1, N + 1)}, range(N + 1, K + 1))

def moments(s, W, mmax):
    """[(u_m, v_m)] for m=0..mmax with μ_X(W t^m) = u_m + X v_m。"""
    A, Bp = W.A, W.B
    num = [F(0)]*mmax + [F(x) for x in A]; dB = len(Bp) - 1
    q = [F(0)]*max(0, len(num) - dB)
    for i in range(len(num) - 1, dB - 1, -1):
        c = num[i]
        if c:
            q[i - dB] = c
            for k in range(dB + 1): num[i - dB + k] -= c*Bp[k]
    emax = len(q)
    Bn = bernoulli_upto(2*emax + 4)
    mu_t = [(-1)**e*Bn[2*e + 2]*F(factorial(2*e + s), factorial(s - 1)*factorial(2*e + 2)) for e in range(emax + 1)]
    Aval = lambda x: sum(c*x**i for i, c in enumerate(A))
    cj = {}
    for j in W.poles:
        den = 1
        for i in W.poles:
            if i != j: den *= (i*i - j*j)
        cj[j] = F(Aval(-j*j), den)
    Hs = {}; acc = F(0); jm = max(W.poles) if W.poles else 0
    for j in range(1, jm + 1): acc += F(1, j**s); Hs[j] = acc
    out = []
    for m in range(mmax + 1):
        uu = F(0); vv = F(0)
        for e in range(0, emax - (mmax - m)): uu += q[e + mmax - m]*mu_t[e]
        for j in W.poles:
            w = cj[j]*(-j*j)**m
            vv += w*j**(s - 1)
            uu += w*(-j**(s - 1)*Hs[j] - F(1, s - 1) + F(1, 2*j))
        out.append((uu, vv))
    return out

def bareiss(M):
    """整数行列の行列式（Bareiss、破壊しない）。"""
    n = len(M); M = [row[:] for row in M]; sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            p = next((r for r in range(k + 1, n) if M[r][k] != 0), None)
            if p is None: return 0
            M[k], M[p] = M[p], M[k]; sign = -sign
        piv = M[k][k]; Mk = M[k]
        for i in range(k + 1, n):
            Mi = M[i]; mik = Mi[k]
            for j in range(k + 1, n): Mi[j] = (Mi[j]*piv - mik*Mk[j])//prev
            Mi[k] = 0
        prev = piv
    return sign*M[n - 1][n - 1]

def build(s, blocks):
    """blocks = [(Kernel, h_r)]。各列の (u, v) の列ベクトルを返す（行 i=0..h-1）。"""
    if s < 3 or s % 2 == 0 or not blocks or any(hr < 1 for _, hr in blocks):
        raise ValueError("require odd s >= 3 and nonempty blocks of positive size")
    h = sum(hr for _, hr in blocks); cols = []
    for W, hr in blocks:
        mo = moments(s, W, h + hr - 2)
        for k in range(hr): cols.append([mo[i + k] for i in range(h)])
    return h, cols

def det_poly(s, blocks):
    """det M(X) の係数（有理数、低い次数から）。列ごとに分母を払って整数の Bareiss、h+1 点で Newton 補間。"""
    h, cols = build(s, blocks)
    scale = F(1); icols = []
    for col in cols:
        L = 1
        for u, v in col:
            for x in (u, v): L = L*x.denominator//gcd(L, x.denominator)
        scale *= L
        icols.append([(int(u*L), int(v*L)) for u, v in col])
    xs = list(range(h + 1)); ys = []
    for x in xs:
        M = [[icols[k][i][0] + x*icols[k][i][1] for k in range(h)] for i in range(h)]
        ys.append(F(bareiss(M)))
    dd = ys[:]; n = len(xs)
    for k in range(1, n):
        for i in range(n - 1, k - 1, -1): dd[i] = (dd[i] - dd[i - 1])/(xs[i] - xs[i - k])
    coef = [F(0)]
    for k in range(n - 1, -1, -1):
        coef = [F(0)] + coef
        for i in range(len(coef) - 1): coef[i] -= xs[k]*coef[i + 1]
        coef[0] += dd[k]
    while len(coef) > 1 and coef[-1] == 0: coef.pop()
    return [c/scale for c in coef], h

def primitive(coef):
    """Primitive coefficients in ascending order, and positive rational content (nonzero input)."""
    L = 1
    for c in coef: L = L*c.denominator//gcd(L, c.denominator)
    ints = [int(c*L) for c in coef]; g = 0
    for x in ints: g = gcd(g, abs(x))
    P = [x//g for x in ints]
    return P, F(g, L)

def measure(s, blocks):
    coef, h = det_poly(s, blocks)
    if all(c == 0 for c in coef):
        return dict(h=h, deg=-1, zero=True, logP=None)
    P, content = primitive(coef)
    hgt = max(abs(x) for x in P)
    lh = math.log(hgt)
    # 精度：桁落ちは log 高さ＋|log P| 程度。2通りの精度で一致するまで上げる
    dps = int(lh / math.log(10)) + 300
    previous = None
    ok = False
    while True:
        with mp.workdps(dps):
            val = mp.polyval(list(reversed(P)), mp.zeta(s))
            sign = int(mp.sign(val))
            cur = float(mp.log(abs(val))) if sign else float('-inf')
        if previous and sign and sign == previous[0] and math.isfinite(cur):
            if abs(cur - previous[1]) < 1e-6 * max(1, abs(cur)):
                ok = True
                break
        if dps >= 200000:
            break
        previous = (sign, cur)
        dps = min(200000, int(dps * 1.6) + 300)
    logcontent = math.log(content.numerator) - math.log(content.denominator)
    return dict(h=h, deg=len(P)-1, zero=False, logP=cur, sign=sign, logH=lh,
                logcontent=logcontent, logDelta=cur+logcontent, precision_ok=ok)

if __name__ == "__main__":
    s, K, N, beta = map(int, sys.argv[1:5])
    r = measure(s, [(fauzan(K, N, beta), K - N)])
    print(f"s={s} K={K} N={N} beta={beta} h={r['h']} deg={r['deg']} sign={r['sign']} logP={r['logP']:.6f} "
          f"logP/K^2={r['logP']/K**2:.6f} logP/h^2={r['logP']/r['h']**2:.6f} log height={r['logH']:.1f} "
          f"logcontent={r['logcontent']:.3f} prec_ok={r['precision_ok']}")
