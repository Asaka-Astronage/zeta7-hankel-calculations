"""Pole partitions, column counts and weights for the finite block survey."""
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kernel-controls"))
from oracle import Kernel

def terms_of(block):
    return [(F(1), block)] if isinstance(block, Kernel) else block
def Z(N, beta): return {j: beta - 1 for j in range(1, N + 1)} if beta > 1 else {}
NB = [(0, 1)] + [(N, b) for N in (1, 2, 3, 4) for b in (2, 4, 6, 8)]

def splits2(h):
    a = h // 2
    return sorted({(h - a, a), (a + 1 + (h % 2), a - 1 - 0)} - {(0, 0)})

def configs(fam, h):
    out = []
    if fam == 'FZ':
        for N in range(0, 9):
            for b in ((1,) if N == 0 else range(2, 11)):
                out.append(dict(fam=fam, N=N, beta=b, blocks=[('K', Z(N, b), list(range(N + 1, h + N + 1)), 0, h)]))
    elif fam in ('NKpar', 'NVhalf'):
        for N, b in NB:
            for L in (h, h + 2):
                R = list(range(N + 1, N + L + 1))
                if fam == 'NKpar': A, B = [j for j in R if j % 2], [j for j in R if j % 2 == 0]
                else: A, B = R[:L // 2], R[L // 2:]
                for h1, h2 in splits2(h):
                    for sw in ((0, 1) if h1 != h2 else (0,)):
                        P1, P2 = (A, B) if sw == 0 else (B, A)
                        out.append(dict(fam=fam, N=N, beta=b, L=L, split=[h1, h2], sw=sw,
                                        blocks=[('K', Z(N, b), P1, 0, h1), ('K', Z(N, b), P2, 0, h2)]))
    elif fam in ('NKmod3', 'NVthird'):
        hs = [h // 3 + (1 if i < h % 3 else 0) for i in range(3)]
        for N, b in NB:
            for L in (h, h + 3):
                R = list(range(N + 1, N + L + 1))
                if fam == 'NKmod3':
                    parts = [[j for j in R if j % 3 == r] for r in range(3)]
                else:
                    t = L // 3; parts = [R[:t], R[t:2 * t], R[2 * t:]]
                parts.sort(key=len, reverse=True)
                out.append(dict(fam=fam, N=N, beta=b, L=L, split=hs,
                                blocks=[('K', Z(N, b), parts[i], 0, hs[i]) for i in range(3)]))
    elif fam in ('NKext', 'NKint', 'NVext'):
        for N, b in [(0, 1), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6), (4, 8)]:
            for h1, h2 in [(h - h // 2, h // 2), (h - h // 3, h // 3)]:
                for L1 in (h1, h):
                    R1 = list(range(N + 1, N + L1 + 1)); M = N + L1
                    for q in (h2, h2 + 2):
                        base = ('K', Z(N, b), R1, 0, h1)
                        if fam == 'NKext':
                            for wn in ('one', 'inv'):
                                terms = [(1 if wn == 'one' else ('inv', M + i), Z(N, b), R1 + [M + i], 0) for i in range(1, q + 1)]
                                out.append(dict(fam=fam, N=N, beta=b, L1=L1, q=q, w=wn, split=[h1, h2],
                                                blocks=[base, ('LIN', terms, h2)]))
                        elif fam == 'NKint':
                            zz = dict(Z(N, b)); [zz.__setitem__(M + 2 * i, 1) for i in range(1, q)]
                            poles = R1 + [M + 2 * j - 1 for j in range(1, q + 1)]
                            out.append(dict(fam=fam, N=N, beta=b, L1=L1, q=q, split=[h1, h2],
                                            blocks=[base, ('K', zz, poles, 0, h2)]))
                        else:
                            out.append(dict(fam=fam, N=N, beta=b, L1=L1, q=q, split=[h1, h2],
                                            blocks=[base, ('K', Z(N, b), R1 + list(range(M + 1, M + q + 1)), 0, h2)]))
    elif fam in ('NKmin', 'NVmin'):
        # 縮約の形から1つだけずらした「真の多ブロック」（D=h+1）：W1 = Z/∏_{N+1..N+h1}、T = 右に連続 h2+1 個
        for N, b in NB:
            for h1, h2 in [(h - h // 2, h // 2), (h - h // 3, h // 3), (h - h // 4, h // 4)]:
                R1 = list(range(N + 1, N + h1 + 1)); M = N + h1; q = h2 + 1
                base = ('K', Z(N, b), R1, 0, h1)
                if fam == 'NKmin':
                    terms = [(1, Z(N, b), R1 + [M + i], 0) for i in range(1, q + 1)]
                    out.append(dict(fam=fam, N=N, beta=b, q=q, split=[h1, h2], blocks=[base, ('LIN', terms, h2)]))
                else:
                    out.append(dict(fam=fam, N=N, beta=b, q=q, split=[h1, h2],
                                    blocks=[base, ('K', Z(N, b), R1 + list(range(M + 1, M + q + 1)), 0, h2)]))
    elif fam == 'NKin':
        for h1, h2 in [(h - h // 2, h // 2), (h - h // 3, h // 3)]:
            for N in (h2, h2 + 2):
                for b in (3, 5, 7):
                    for L1 in (h1, h):
                        R1 = list(range(N + 1, N + L1 + 1)); base = ('K', Z(N, b), R1, 0, h1)
                        terms = []
                        for j in range(1, h2 + 1):
                            zz = dict(Z(N, b)); zz[j] -= 1
                            if zz[j] == 0: del zz[j]
                            terms.append((1, zz, R1, 0))
                        out.append(dict(fam=fam, N=N, beta=b, L1=L1, split=[h1, h2],
                                        blocks=[base, ('LINZ', terms, h2)]))
    elif fam == 'NVshift':
        for N, b in [(0, 1), (2, 6), (3, 6), (4, 8)]:
            for h1, h2 in [(h - h // 2, h // 2), (h - h // 3, h // 3)]:
                for d in (h1, h1 + 2):
                    R = list(range(N + 1, N + h + 1))
                    out.append(dict(fam=fam, N=N, beta=b, d=d, split=[h1, h2],
                                    blocks=[('K', Z(N, b), R, 0, h1), ('K', Z(N, b), R, d, h2)]))
    elif fam == 'NVbeta':
        for N in (2, 3, 4):
            for b in (2, 4, 6):
                for h1, h2 in [(h - h // 2, h // 2), (h - h // 3, h // 3)]:
                    dl = -(-h1 // N)
                    R = list(range(N + 1, N + h + 1))
                    out.append(dict(fam=fam, N=N, beta=b, delta=dl, split=[h1, h2],
                                    blocks=[('K', Z(N, b), R, 0, h1), ('K', Z(N, b + dl), R, 0, h2)]))
    return out

def realize(spec, s):
    bl = []
    for blk in spec:
        if blk[0] == 'K':
            _, zz, poles, c, hr = blk; bl.append((Kernel(zz, poles, c), hr))
        else:
            _, terms, hr = blk; tt = []
            for w, zz, poles, c in terms:
                if isinstance(w, (list, tuple)) and w[0] == 'inv': w = F(1, w[1] ** (s - 1))
                tt.append((F(w), Kernel(zz, poles, c)))
            bl.append((tt, hr))
    return bl

def three_shift(h):
    out = []
    hs = sorted([h // 3 + 1, h // 3, h - 2 * (h // 3) - 1], reverse=True)
    for N, b in [(0, 1)] + [(N, b) for N in (1, 2, 3, 4) for b in (2, 4, 6, 8)]:
        R = list(range(N + 1, N + h + 1))
        for fam in ('NKmod3s', 'NVthirds'):
            if fam == 'NKmod3s': parts = [[j for j in R if j % 3 == r] for r in range(3)]
            else:
                t = h // 3; parts = [R[:t], R[t:2*t], R[2*t:]]
            parts.sort(key=len, reverse=True)
            hs = [len(parts[0]) + 1, len(parts[1]), len(parts[2]) - 1]   # 列数を極の数から1つずらす（縮約しない）
            out.append(dict(fam=fam, N=N, beta=b, L=h, split=hs,
                            blocks=[('K', Z(N, b), parts[i], 0, hs[i]) for i in range(3)]))
    return out

def common_kernel(kernels):
    """全ブロックの核（一次結合の項も含む）を W·G_r（G_r は多項式）と書く共通の W（零点は最小の重複、極は和集合、c は最小）。"""
    from collections import defaultdict
    poles = set().union(*[set(K.poles) for K in kernels])
    zz = {}
    for j in set().union(*[set(K.zeros) for K in kernels]):
        m = min(K.zeros.get(j, 0) for K in kernels)
        if m > 0 and j not in poles: zz[j] = m
    c = min(K.c for K in kernels)
    return Kernel(zz, sorted(poles), c)

def degG(K, W):
    return (sum(K.zeros.values()) - sum(W.zeros.values())) + (len(W.poles) - len(K.poles)) + (K.c - W.c)

def collapse_info(blocks):
    """blocks = [(Kernel か [(w,Kernel)], h_r)]。max_r(deg G_r + h_r) <= h なら、V=span{G_r t^k} = Poly_{<h}（det≢0 のとき）で
    det = (有理数)·Hankel_h(W)、つまり一本の核 W の Hankel 行列式に縮む。返り値: (縮むか, D=max(deg G_r + h_r), W)。
    一次結合の G_r の次数は項の次数の最大（w>0 で先頭係数が消えない場合。符号つきの重みでは上界）。"""
    ks = []
    for blk, hr in blocks:
        ks += [K for _, K in terms_of(blk)]
    W = common_kernel(ks)
    h = sum(hr for _, hr in blocks)
    D = max(max(degG(K, W) for _, K in terms_of(blk)) + hr for blk, hr in blocks)
    return D <= h, D, W
