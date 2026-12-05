import math
from fractions import Fraction as Fr
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kernel-controls"))
from oracle import bareiss

def smul(a, b, N=4):
    c = [Fr(0)]*N
    for i, x in enumerate(a[:N]):
        if x:
            for j, y in enumerate(b[:N-i]): c[i+j] += x*y
    return c
def sinv(a, N=4):
    b = [Fr(0)]*N; b[0] = 1/a[0]
    for m in range(1, N): b[m] = -sum(a[j]*b[m-j] for j in range(1, min(m, len(a)-1)+1))/a[0]
    return b
def HS(k, M):
    if k > 0: return sum(Fr(2**M, (2*l-1)**M) for l in range(1, k+1))
    if k < 0: return -sum(Fr(2**M, (2*l-1)**M) for l in range(k+1, 1))
    return Fr(0)

# pow6 is Kilani's numerator. poch6n is a separate sensitivity control.
VARIANT = 'pow6'
def num_shifts(n, variant=None):
    variant = variant or VARIANT
    if variant not in ('pow6', 'poch6n'):
        raise ValueError('unknown numerator')
    return [j for j in range(n) for _ in range(6)] if variant == 'pow6' else list(range(6*n))
def jets(n, variant=None):
    """H_k[0..3] = [u^b] u^4 W(-k+u)（(2.3)）。"""
    H = {}
    for k in range(-n, 2*n+1):
        g = [Fr(n-2*k), Fr(2), Fr(0), Fr(0)]
        for j in num_shifts(n, variant): g = smul(g, [Fr(1, 2)+j-k, Fr(1)])
        D = [Fr(1), Fr(0), Fr(0), Fr(0)]
        for kk in range(-n, 2*n+1):
            if kk != k:
                f = [Fr(kk-k), Fr(1)]
                for _ in range(4): D = smul(D, f)
        H[k] = smul(g, sinv(D))
    return H

def node_consts(n, variant=None):
    """Lemma 2.1 の (α_{k,a}, β_{k,a})、a=0..3。"""
    H = jets(n, variant); phi = lambda i: i*(i+1)*(i+2)
    al = {}; be = {}
    for k in H:
        for a in range(4):
            al[k, a] = -phi(3)*6*2**7*H[k][1-a] if a <= 1 else Fr(0)
            be[k, a] = sum(phi(i)*(i+3)*HS(k, i+4)*H[k][4-i-a] for i in range(1, 4-a+1))
    return al, be

def moments_lemma(n, mmax, variant=None):
    """[(b_m, a_m)]：L(x^m) = b_m + a_m ζ2(7)（Kilani）。x_k = n/2 - k。"""
    al, be = node_consts(n, variant); out = []
    for m in range(mmax+1):
        A = Fr(0); B = Fr(0)
        for k in range(-n, 2*n+1):
            xk = Fr(n, 2)-k
            for a in range(0, min(3, m)+1):
                Pa = math.comb(m, a)*xk**(m-a)
                A += al[k, a]*Pa; B += be[k, a]*Pa
        out.append((B, A))
    return out

def det_poly_uv(mo, K):
    """det[u_{i+j} + X v_{i+j}]_{i,j<K} の係数（有理数、低い次数から）。oracle.det_poly と同じ手順。"""
    cols = [[mo[i+k] for i in range(K)] for k in range(K)]
    scale = Fr(1); icols = []
    for col in cols:
        L = 1
        for u, v in col:
            for x in (u, v): L = L*x.denominator//gcd(L, x.denominator)
        scale *= L
        icols.append([(int(u*L), int(v*L)) for u, v in col])
    xs = list(range(K+1)); ys = []
    for x in xs:
        M = [[icols[k][i][0]+x*icols[k][i][1] for k in range(K)] for i in range(K)]
        ys.append(Fr(bareiss(M)))
    dd = ys[:]; n = len(xs)
    for k in range(1, n):
        for i in range(n-1, k-1, -1): dd[i] = (dd[i]-dd[i-1])/(xs[i]-xs[i-k])
    coef = [Fr(0)]
    for k in range(n-1, -1, -1):
        coef = [Fr(0)]+coef
        for i in range(len(coef)-1): coef[i] -= xs[k]*coef[i+1]
        coef[0] += dd[k]
    while len(coef) > 1 and coef[-1] == 0: coef.pop()
    return [c/scale for c in coef]

def primitive(coef):
    """coef (Fraction) -> (P 整数原始, g, L) で Δ = (g/L) P。"""
    L = 1
    for c in coef: L = L*c.denominator//gcd(L, c.denominator)
    ints = [int(c*L) for c in coef]; g = 0
    for x in ints: g = gcd(g, abs(x))
    return [x//g for x in ints], g, L

def volk(m, B, C=None):
    """∫_{Z2}(t+1/2)^{-m}dt = S/2^E (mod 2^{B+64-E})。"""
    MOD = 1 << (B+64)
    if C is None: C = 2*B+40
    vals = [(pow(2, m, MOD)*pow(pow(2*i+1, m, MOD), -1, MOD)) % MOD for i in range(C+1)]
    row = vals[:]; a = []
    for c in range(C+1):
        a.append(row[0] % MOD)
        row = [(row[i+1]-row[i]) % MOD for i in range(len(row)-1)]
    E = max((c+1).bit_length() for c in range(C+1))
    S = 0
    for c in range(C+1):
        q = c+1; e = (q & -q).bit_length()-1; o = q >> e
        S += (-1)**c*a[c]*pow(o, -1, MOD)*(1 << (E-e))
    S %= MOD
    return S, E
def v2int(x):
    return (x & -x).bit_length()-1
