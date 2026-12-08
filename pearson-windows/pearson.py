"""Rational moments and primitive Hankel minors in Davidson's Pearson family."""
import math, time
from fractions import Fraction as F
from math import comb, gcd, factorial
import mpmath as mp

from flint import arb, ctx, fmpq, fmpz_mat
from functools import lru_cache

def bareiss(matrix):
    return int(fmpz_mat(matrix).det())

@lru_cache(maxsize=48)
def zeta_at(weight,bits):
    with ctx.workprec(bits):
        return arb(weight).zeta()


# ---------- 重みと部分分数 ----------
def params(h, b, a):
    t = h + 1; q = len(a); k = (q - t - 2)//2
    if q != t + 2*k + 2 or k < 1: raise ValueError(f"len(a)={q} は t+2k+2 (t={t}) の形でない")
    beta = sum(a) - t*b
    d = h + k + 1; kap = d//2; N = beta//2 + 1; K = N - kap
    return dict(h=h, b=b, a=list(a), t=t, q=q, k=k, beta=beta, d=d, kappa=kap, N=N, K=K)

def check_range(h, b, a):
    """Davidson §2.5 の条件。違反を文字列で返す（無ければ None）。"""
    if h < 2 or h % 2: return "h は 2 以上の偶数"
    t = h + 1; q = len(a)
    if (q - t) % 2 or q - t < 4: return f"len(a)={q} は t+2k+2 (k≥1) でない"
    if b < h + 2: return "b < h+2"
    if any(x < 0 or x > b for x in a): return "0≤a_i≤b を破る"
    if sum(a) - t*b < h + 2: return f"β={sum(a)-t*b} < h+2"
    return None

def expo(c, t, b, a):
    return (t if abs(c) <= b else 0) - sum(1 for ai in a if ai >= abs(c))

def ser_pow(c, e, L):
    """(c+ε)^e の ε^0..ε^{L-1}（c≠0、e は整数）。"""
    out = []; coef = F(1); ce = F(c)**e; ic = F(1, c)
    for n in range(L):
        out.append(ce*coef)
        coef = coef*(e - n)/(n + 1)*ic
    return out

def mul(x, y, L):
    r = [0]*L
    for i, xi in enumerate(x[:L]):
        if xi:
            for j, yj in enumerate(y[:L - i]): r[i + j] += xi*yj
    return r

def taylor_w(x0, t, b, a, L):
    """w(x0+ε)（N=1）の Laurent：返す (v, 係数 ε^v..ε^{v+L-1})。x0 は整数。"""
    # After removing u^v, form the constant and the coefficients of
    # the logarithmic derivative of each nonvanishing linear factor.
    factors=[(x0,1)]+[(x0+c,expo(c,t,b,a)) for c in range(-b,b+1)]
    leading=fmpq(2)
    order=0
    logder=[fmpq(0) for _ in range(L)]
    for shift,power in factors:
        if not power:
            continue
        if shift==0:
            order+=power
            continue
        leading*=fmpq(shift)**power
        term=fmpq(power,shift)
        for j in range(1,L):
            logder[j]+=term
            term/=-shift
    coefficients=[leading]
    for j in range(1,L):
        coefficients.append(sum(logder[k]*coefficients[j-k] for k in range(1,j+1))/j)
    return order,[F(int(x.p),int(x.q)) for x in coefficients]

_HARM = {}
def harm_table(n, s):
    key = (n, s)
    if key not in _HARM:
        acc = F(0); tab = [F(0)]
        for i in range(1, n + 1): acc += F(1, i**s); tab.append(acc)
        _HARM[key] = tab
    return _HARM[key]

def functionals(h, b, a, mmax):
    """m=0..mmax について (C_h(Y^m), {ℓ: B_ℓ(Y^m)})。"""
    t = h + 1; amax = max(a)
    Lmax = 2*((len(a) - t - 2)//2) + 3
    nodes = []
    for j in range(-amax, amax + 1):
        v, s = taylor_w(j, t, b, a, Lmax)
        if v >= 0: continue
        order = -v; s = s[:order]
        nodes.append((j, order, [fmpq(x.numerator,x.denominator) for x in s]))
    # 調和数の表（s = ℓ+h、上限 b−j ≤ 2b）
    Hs = {}
    for (j, order, s) in nodes:
        for l in range(1, order + 1):
            if l + h not in Hs: Hs[l + h] = [fmpq(x.numerator,x.denominator) for x in harm_table(2*b, l+h)]
    out = [[fmpq(0), {}] for _ in range(mmax + 1)]
    sgn = -(-1)**h
    for (j, order, s) in nodes:
        # (j+ε)^{2m} を m について漸化的に：P_m = (j+ε)^2 · P_{m-1}
        sq = [j*j, 2*j, 1] + [0]*max(0, order - 3)
        sq = sq[:order]
        p = [1] + [0]*(order - 1)
        for m in range(mmax + 1):
            if m > 0: p = mul(p, sq, order)
            prod = mul(s, p, order)
            rec = out[m]
            for l in range(1, order + 1):
                c = prod[order - l]
                if c:
                    rec[1][l] = rec[1].get(l, 0) + c
                    rec[0] += sgn*c*comb(l + h - 1, h)*Hs[l + h][b - j]
    return [(F(int(C.p),int(C.q)), {i:F(int(x.p),int(x.q)) for i,x in B.items()}) for C,B in out]

# ---------- 基底と正規化 ----------
def E_basis_int(N):
    """E_i = d_i · T'_i(Y)、T'_i = ∏_{a<i}(Y−a²)（整数係数、低い次数から）、d_0=1、d_i=2/(2i)!。"""
    Tp = []; ds = []
    for i in range(N):
        p = [1]
        for aa in range(i):
            p = [0] + p
            for kk in range(len(p) - 1): p[kk] -= aa*aa*p[kk + 1]
        Tp.append(p); ds.append(F(1) if i == 0 else F(2, factorial(2*i)))
    return Tp, ds

def logd(i):
    """log d_i（d_0=1、d_i=2/(2i)!）。Fraction を float にするとアンダーフローするので lgamma で。"""
    return 0.0 if i == 0 else math.log(2) - math.lgamma(2*i + 1)

def log_norm_Nn(h, b, a):
    """(2.21)：N_n = ∏_{i>t}(2a_i)! / ∏_{i≤t}((M−a_i)!)²、M=b、a は降順に並べて最初の t 個。"""
    t = h + 1; aa = sorted(a, reverse=True)
    return sum(math.lgamma(2*x + 1) for x in aa[t:]) - 2*sum(math.lgamma(b - x + 1) for x in aa[:t])

# ---------- Hankel の整数化 ----------
def hankel_parts(h, b, a, need):
    """need=2N-2 までの u_m（有理部分）と v^{(ℓ)}_m = C(h+ℓ-1,h)B_ℓ(Y^m)（ℓ=3,5,..,2k+1）。共通分母 Lu で整数化。"""
    P = params(h, b, a); k = P['k']
    fun = functionals(h, b, a, need)
    ls = [2*j + 1 for j in range(1, k + 1)]
    u = [fun[m][0] for m in range(need + 1)]
    vs = [[comb(h + l - 1, h)*fun[m][1].get(l, F(0)) for m in range(need + 1)] for l in ls]
    # 純粋性：偶数の ℓ と ℓ=1 は 0、ℓ ≤ 2k+1
    bad = [(m, l) for m in range(need + 1) for l, c in fun[m][1].items() if c != 0 and (l % 2 == 0 or l == 1 or l > 2*k + 1)]
    L = 1
    for seq in [u] + vs:
        for x in seq: L = L*x.denominator//gcd(L, x.denominator)
    U = [int(x*L) for x in u]; Vs = [[int(x*L) for x in seq] for seq in vs]
    return dict(P=P, fun=fun, ls=ls, U=U, Vs=Vs, L=L, impure=bad)

def transform(Hseq, N, Tp):
    """G = T' Hank(Hseq) T'^T（整数）、N×N。"""
    H = [[Hseq[i + j] for j in range(N)] for i in range(N)]
    TH = [[sum(Tp[i][r]*H[r][j] for r in range(len(Tp[i]))) for j in range(N)] for i in range(N)]
    return [[sum(TH[i][r]*Tp[j][r] for r in range(len(Tp[j]))) for j in range(N)] for i in range(N)]

def mats(hp, basis='E'):
    N = hp['P']['N']
    if basis == 'E':
        Tp, ds = E_basis_int(N)
        GU = transform(hp['U'], N, Tp); GVs = [transform(V, N, Tp) for V in hp['Vs']]
    else:
        GU = [[hp['U'][i + j] for j in range(N)] for i in range(N)]
        GVs = [[[V[i + j] for j in range(N)] for i in range(N)] for V in hp['Vs']]
        ds = [F(1)]*N
    return GU, GVs, ds

# ---------- 補間 ----------
def minor_poly(GU, GVs, I, J):
    """det(GU + Σ X_l GV_l)[I,J] を X_1..X_k の多項式として（dict: 指数 tuple -> 整数）。各変数の次数 ≤ |I|。"""
    from flint import fmpq_poly
    K=len(I)
    points=list(range(K+1))
    base=fmpz_mat([[GU[i][j] for j in J] for i in I])
    pencils=[fmpz_mat([[g[i][j] for j in J] for i in I]) for g in GVs]
    def coefficients(axis,mat):
        if axis==len(pencils):
            return {():mat.det()}
        samples=[coefficients(axis+1,mat+x*pencils[axis]) for x in points]
        out={}
        for key in set().union(*samples):
            values=[v.get(key,0) for v in samples]
            poly=fmpq_poly([])
            basis=fmpq_poly([1])
            for j in points:
                poly+=basis*fmpq(values[0],factorial(j))
                values=[v-u for u,v in zip(values,values[1:])]
                basis*=fmpq_poly([-j,1])
            assert poly.denom()==1
            for j,c in enumerate(poly.numer()):
                if c:
                    out[(j,)+key]=c
        return out
    return {k:int(c) for k,c in coefficients(0,base).items()}

def prim(P):
    """dict 多項式の内容（正の整数×符号）と原始多項式。"""
    g = 0
    for v in P.values(): g = gcd(g, abs(v))
    if g == 0: return 0, {}
    top = max(P)               # 辞書式最大の項の符号を正に
    s = 1 if P[top] > 0 else -1
    return s*g, {kk: s*v//g for kk, v in P.items()}

def eval_log(Pp, zs):
    """log|Q(zs)|（精度を上げて一致を確かめる）。"""
    bits = max(abs(c).bit_length() for c in Pp.values())+192
    while True:
        with ctx.workprec(bits):
            points=[zeta_at(weight,bits) for weight in zs]
            powers=[[x**i for i in range(1+max(k[j] for k in Pp))] for j,x in enumerate(points)]
            value=sum(arb(c)*math.prod(powers[j][i] for j,i in enumerate(k)) for k,c in Pp.items())
            logval=abs(value).log()
            if logval.is_finite() and logval.rad()<arb("1e-10"):
                return float(logval), True
        bits *= 2

def rank_int(matrix):
    return fmpz_mat(matrix).rank()

def pivot_sets(GU, GVs, K, X0=F(7, 3)):
    """有理数 X0（全変数に同じ値）で完全ピボットの消去をして、ピボットの行と列（K 個）を返す。"""
    N = len(GU)
    M = [[F(GU[i][j]) + sum(X0*G[i][j] for G in GVs) for j in range(N)] for i in range(N)]
    rows = list(range(N)); cols = list(range(N)); I = []; J = []
    for step in range(K):
        best = None
        for i in rows:
            for j in cols:
                if M[i][j] != 0 and (best is None or abs(M[i][j]) > abs(M[best[0]][best[1]])): best = (i, j)
        if best is None: return None
        pi, pj = best; I.append(pi); J.append(pj)
        rows.remove(pi); cols.remove(pj)
        for i in rows:
            f = M[i][pj]/M[pi][pj]
            if f:
                for j in cols: M[i][j] -= f*M[pi][j]
    return sorted(I), sorted(J)

def measure(h, b, a, which=('lead', 'trail'), basis='E', with_rankB=True):
    """k 一般。各小行列式について deg・log|Q_prim(ζ)|・内容・|Δ| を返す。"""
    t0 = time.time()
    P = params(h, b, a); N, K, kap, k = P['N'], P['K'], P['kappa'], P['k']
    hp = hankel_parts(h, b, a, 2*N - 2)
    t1 = time.time()
    GU, GVs, ds = mats(hp, basis)
    zs = [h + l for l in hp['ls']]
    lNn = log_norm_Nn(h, b, a)
    res = dict(P, impure=len(hp['impure']), basis=basis, sec_fun=round(t1 - t0, 2), logNn=lNn)
    if with_rankB and k == 1:
        res['rank_B3'] = rank_int(GVs[0])
    sets = {'lead': (list(range(K)), list(range(K))), 'trail': (list(range(kap, N)), list(range(kap, N)))}
    out = {}
    for name in which:
        I, J = sets[name]
        Pd = minor_poly(GU, GVs, I, J)
        if not Pd:
            out[name] = dict(zero=True); continue
        c, Pp = prim(Pd)
        degs = [max(kk[l] for kk in Pp) for l in range(k)]
        tdeg = max(sum(kk) for kk in Pp)
        lq, ok = eval_log(Pp, zs)
        # Δ(ζ) = (∏_{I} d_i ∏_{J} d_j) · Nn^K · L^{-K} · c · Q_prim(ζ)
        lds = sum(logd(i) for i in I) + sum(logd(j) for j in J) if basis == 'E' else 0.0
        lcont = lds + K*lNn - K*math.log(hp['L']) + math.log(abs(c))
        H1 = math.log(sum(abs(v) for v in Pp.values()))
        out[name] = dict(zero=False, deg=degs if k > 1 else degs[0], totdeg=tdeg, logQ=lq, prec_ok=ok, H=H1,
                         logcontent=lcont, logDelta=lcont + lq, logQ_M2=lq/b**2, logDelta_M2=(lcont + lq)/b**2,
                         logcontent_M2=lcont/b**2, Q=Pp if k == 1 else None)
    if not any(not out[n].get('zero', True) for n in out):
        ps = pivot_sets(GU, GVs, K)
        if ps:
            I, J = ps; Pd = minor_poly(GU, GVs, I, J); c, Pp = prim(Pd)
            lq, ok = eval_log(Pp, zs)
            out['pivot'] = dict(zero=not Pd, I=I, J=J, logQ=lq, deg=max(kk[0] for kk in Pp))
    res['minors'] = out
    res['sec'] = round(time.time() - t0, 2)
    return res
