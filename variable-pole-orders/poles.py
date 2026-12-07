"""Exact moments of a reflection-symmetric rational kernel and its two Hankel blocks."""
import sys, math, json, time
from fractions import Fraction as Fr
from math import gcd, comb
import mpmath as mp

from pathlib import Path
from functools import cache
from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "mixed-hankel"))
import verify as arithmetic
LOG2 = math.log(2)

def v2i(z):
    z = abs(z); return (z & -z).bit_length() - 1
def v2f(x):
    x = Fr(x); return v2i(x.numerator) - v2i(x.denominator)

# ---------------- HS(k,M) = Σ_{l=1}^{k} 2^M/(2l−1)^M （k<0 は −Σ_{l=k+1}^{0}）
_HSc = {}
def HS(k, M):
    key = (k, M)
    if key in _HSc: return _HSc[key]
    if k == 0: v = Fr(0)
    elif k > 0: v = HS(k - 1, M) + Fr(2**M, (2*k - 1)**M)
    else: v = HS(k + 1, M) - Fr(2**M, (2*(k + 1) - 1)**M)
    _HSc[key] = v; return v

# ---------------- 配置
def full_profile(n, rpos):
    """rpos[i] = 正の半整数 x=i+1/2 の位数。鏡映で対称にし、{k: r}（x_k=n/2−k、r>0 だけ）を返す。"""
    assert n % 2 == 1
    prof = {}
    for i, r in enumerate(rpos):
        if r:
            prof[(n - 1)//2 - i] = r      # x = i+1/2
            prof[(n + 1)//2 + i] = r      # x = −(i+1/2)
    return prof

def P_tot(prof): return sum(prof.values())
def deficit(n, K, z, prof):
    """純粋性 P_tot ≥ 2K+zn+1（⇔ deg(x^{2K−2}W) ≤ −2）の不足。≤0 なら純粋。"""
    return 2*K + z*n + 1 - P_tot(prof)

def kilani_rpos(n):
    """Kilani：|x| ≤ 3n/2 の全節点が 4 位。"""
    return [4]*((3*n + 1)//2)

def band_rpos(n, rho, Rx=None, Ptarget=None, K=None, z=6, strict=True):
    """内側の帯 |x|<ρn（strict）または ≤ρn を 4 位、外側を 1 位。外側の端は
       Rx（|x| の上限、半整数）を直接、または Ptarget（P_tot をこの値にそろえる）、または純粋性の最小で決める。"""
    inner = [i for i in range(0, 20*n) if (Fr(2*i + 1, 2) < rho*n if strict else Fr(2*i + 1, 2) <= rho*n)]
    ni = len(inner)
    rpos = [4]*ni
    if Rx is not None:
        while Fr(2*len(rpos) + 1, 2) <= Rx: rpos.append(1)
        return rpos
    if Ptarget is not None:
        need = Ptarget - 8*ni
        assert need >= 0 and need % 2 == 0, (need,)
        rpos += [1]*(need//2)
        return rpos
    need = 2*K + z*n + 1 - 8*ni
    while need > 0:
        rpos.append(1); need -= 2
    return rpos

# ---------------- 局所展開と節点ごとの係数
def _smul(a, b, N):
    c = [Fr(0)]*N
    for i, x in enumerate(a[:N]):
        if x:
            for j, y in enumerate(b[:N - i]): c[i + j] += x*y
    return c
def _pow_lin_series(d, e, N):
    """(d+u)^e の u の冪級数（長さ N）。e は負でもよい。"""
    out = []; base = Fr(d)**e; coef = Fr(1)
    for j in range(N):
        out.append(base*coef/Fr(d)**j)
        coef = coef*(e - j)/(j + 1)
    return out

def local_series(n, k, prof, z):
    """u^{r_k} W(x_k+u) の冪級数（長さ r_k）。"""
    N = prof[k]; xk = Fr(n, 2) - k
    g = [2*xk, Fr(2)] + [Fr(0)]*max(0, N - 2); g = g[:N]
    if z:
        for a in range(-(n - 1)//2, (n - 1)//2 + 1):
            g = _smul(g, _pow_lin_series(xk - a, z, N), N)
    for kk, r in prof.items():
        if kk == k: continue
        g = _smul(g, _pow_lin_series(xk - (Fr(n, 2) - kk), -r, N), N)
    return g

PHI = lambda i: i*(i + 1)*(i + 2)

def node_tables(n, prof, z):
    """節点 k、ジェット a ごとの係数（P のジェット C(m,a)x_k^{m−a} に掛ける）。"""
    T = {}
    for k, r in prof.items():
        g = local_series(n, k, prof, z)   # g[r−i] = u^{−i} の係数（P=1）
        rows = []
        for a in range(r):
            U = Fr(0); V = Fr(0); Z5 = Fr(0); E = {6: [Fr(0), Fr(0)], 8: [Fr(0), Fr(0)]}
            b2 = Fr(0); a2 = Fr(0); z52 = Fr(0); r6 = Fr(0); r8 = Fr(0)
            for i in range(1, r - a + 1):
                rho = g[r - i - a]
                if rho == 0: continue
                # 実数：(d/dt)^4 u^{−i} = i(i+1)(i+2)(i+3) u^{−(i+4)}
                c = rho*i*(i + 1)*(i + 2)*(i + 3); M = i + 4
                if M % 2:
                    rat = -HS(k, M) - HS(-k, M)
                    if M == 7: V += -Fr(1, 2)*c*2*(2**7 - 1)
                    elif M == 5: Z5 += c*2*(2**5 - 1)
                    else: raise ValueError("weight>8")
                else:
                    rat = -HS(k, M) + HS(-k, M)
                    E[M][0] += -Fr(1, 2)*c*(2**M - 1)          # Σ_{l≥0} 側の ζ(M)（λ(M)·2^M=(2^M−1)ζ(M)）の係数
                    E[M][1] += Fr(1, 2)*c*(2**M - 1)*(-1)**M   # −Σ_{l≤−1} 側
                U += -Fr(1, 2)*c*rat
                # 2 進：(d/dt)^3 u^{−i} = −φ(i) u^{−(i+3)}、∫(t+1/2+k)^{−M'} = ∫(t+1/2)^{−M'} − M'·HS(k,M'+1)
                Mp = i + 3
                b2 += PHI(i)*rho*Mp*HS(k, Mp + 1)
                if Mp == 6: a2 += -PHI(i)*rho*6*2**7
                if Mp == 4: z52 += -PHI(i)*rho
            # 𝓡：正の節点だけ（x_k>0）。c_{−2} = Σ_a C(m,a)x_k^{m−a} g[r−2−a]、c_{−4} = … g[r−4−a]
            if Fr(n, 2) - k > 0:
                if r - 2 - a >= 0: r6 = 16*g[r - 2 - a]
                if r - 4 - a >= 0: r8 = Fr(136, 3)*g[r - 4 - a]
            rows.append(dict(U=U, V=V, Z5=Z5, E6p=E[6][0], E6n=E[6][1], E8p=E[8][0], E8n=E[8][1],
                             b2=b2, a2=a2, z52=z52, r6=r6, r8=r8))
        T[k] = rows
    return T

KEYS = ('U', 'V', 'Z5', 'E6p', 'E6n', 'E8p', 'E8n', 'b2', 'a2', 'z52', 'r6', 'r8')
def moment(n, prof, T, m, keys=KEYS):
    out = {key: Fr(0) for key in keys}
    for k, rows in T.items():
        xk = Fr(n, 2) - k
        for a, row in enumerate(rows):
            if a > m: break
            w = comb(m, a)*xk**(m - a)
            for key in keys:
                x = row[key]
                if x: out[key] += w*x
    return out

# ---------------- 行列式
def bareiss(matrix):
    return int(fmpz_mat(matrix).det())

def det_poly_seq(seq, size, shift=0):
    """det[u_{i+j+shift} + X v_{i+j+shift}]_{i,j<size} の係数（有理数、低い次数から）。"""
    if size == 0: return [Fr(1)]
    cols = [[seq[i + k + shift] for i in range(size)] for k in range(size)]
    scale = Fr(1); icols = []
    for col in cols:
        L = 1
        for u, v in col:
            for x in (u, v): L = L*x.denominator//gcd(L, x.denominator)
        scale *= L
        icols.append([(int(u*L), int(v*L)) for u, v in col])
    xs = list(range(size + 1)); ys = []
    for x in xs:
        M = [[icols[k][i][0] + x*icols[k][i][1] for k in range(size)] for i in range(size)]
        ys.append(Fr(bareiss(M)))
    dd = ys[:]; N = len(xs)
    for k in range(1, N):
        for i in range(N - 1, k - 1, -1): dd[i] = (dd[i] - dd[i - 1])/(xs[i] - xs[i - k])
    coef = [Fr(0)]
    for k in range(N - 1, -1, -1):
        coef = [Fr(0)] + coef
        for i in range(len(coef) - 1): coef[i] -= xs[k]*coef[i + 1]
        coef[0] += dd[k]
    while len(coef) > 1 and coef[-1] == 0: coef.pop()
    return [c/scale for c in coef]

def primitive(coef):
    """Δ = (g/L)·P、P は原始整数多項式。"""
    L = 1
    for c in coef: L = L*c.denominator//gcd(L, c.denominator)
    ints = [int(c*L) for c in coef]; g = 0
    for x in ints: g = gcd(g, abs(x))
    if g == 0: return None, 0, 1
    return [x//g for x in ints], g, L

def polymul(a, b):
    r = [0]*(len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i + j] += x*y
    return r

def rank_fr(matrix):
    if not matrix:
        return 0
    return fmpq_mat([[fmpq(v.numerator,v.denominator) for v in row] for row in matrix]).rank()

@cache
def evaluation_point(bits):
    return 32 * arithmetic.four_zeta(bits) * pow(127,-1,1 << bits) % (1 << bits)

def eval2(poly):
    bits = 17200
    while any(poly):
        modulus = 1 << bits
        point = evaluation_point(bits)
        value = 0
        for coefficient in reversed(poly):
            value = (value * point + coefficient) % modulus
        if value:
            return v2i(value), True
        if bits >= 68800:
            return bits, False
        bits *= 2
    raise ValueError("zero polynomial")

def evalreal(poly):
    return float(arithmetic.real_log(fmpz_poly(poly))), True

def polymeasure(P):
    if len(P) == 1:
        H = math.log(abs(P[0])); v, ex = v2i(P[0]), True
        return dict(deg=0, H=H, logQ=H, prec_ok=True, v2Q=v, v2exact=ex, S2=v*LOG2, Sinf=0.0, minf=-H, m2=v*LOG2 - H)
    H = math.log(sum(abs(x) for x in P))
    lq, ok = evalreal(P); v, ex = eval2(P)
    return dict(deg=len(P) - 1, H=H, logQ=lq, prec_ok=ok, v2Q=v, v2exact=ex, S2=v*LOG2, Sinf=H - lq,
                minf=-lq, m2=v*LOG2 - H)

def irreducible_cert(poly):
    try:
        arithmetic.irreducible(fmpz_poly(poly))
    except ValueError:
        return "unknown", []
    return "irreducible", []

# ---------------- 一段目：実数側・deg・rank
def stage1(n, K, z, rpos, want_IR=True, want_lemma_check=False, want_odd_check=False, verbose=False):
    t0 = time.time()
    prof = full_profile(n, rpos)
    Pt = P_tot(prof); dfc = deficit(n, K, z, prof)
    if dfc > 0:
        return dict(ok=False, reason='impure', deficit=dfc, P_tot=Pt)
    T = node_tables(n, prof, z)
    KA = (K + 1)//2; KB = K//2
    nu = []; z5ok = True; evenok = True; lemmaok = True; Eabs = Fr(0); R6 = []; R8 = []
    for j in range(K):
        mo = moment(n, prof, T, 2*j)
        if mo['Z5'] != 0: z5ok = False
        if mo['z52'] != 0: z5ok = False
        if mo['E6p'] + mo['E6n'] != 0 or mo['E8p'] + mo['E8n'] != 0: evenok = False
        Eabs = max(Eabs, abs(mo['E6p']), abs(mo['E8p']))
        if mo['U'] != mo['b2'] or mo['V'] != Fr(127, 128)*mo['a2']: lemmaok = False
        nu.append((mo['U'], mo['V'])); R6.append(mo['r6']); R8.append(mo['r8'])
    assert z5ok, "ζ(5) の係数が 0 でない（純粋な配置なので器の誤り）"
    oddok = None; Eodd = Fr(0)
    if want_odd_check:
        oddok = True
        for m in range(1, 2*K - 1, 2):
            mo = moment(n, prof, T, m, keys=('U', 'V', 'b2', 'a2', 'E6p', 'E6n', 'E8p', 'E8n'))
            if any(mo[k] != 0 for k in ('U', 'V', 'b2', 'a2')): oddok = False
            if mo['E6p'] + mo['E6n'] != 0 or mo['E8p'] + mo['E8n'] != 0: evenok = False
            Eodd = max(Eodd, abs(mo['E6p']), abs(mo['E8p']))
    assert evenok, "偶数の重さの片側の和が打ち消さない（器の誤り）"
    t1 = time.time()
    cA = det_poly_seq(nu, KA, 0); cB = det_poly_seq(nu, KB, 1)
    PA, gA, LA = primitive(cA); PB_, gB, LB = primitive(cB)
    if PA is None or PB_ is None:
        return dict(ok=False, reason="zero_determinant", zero_A=PA is None, zero_B=PB_ is None)
    Q = polymul(PA, PB_)
    cont = Fr(gA, LA)*Fr(gB, LB)
    VA = [[nu[i + j][1] for j in range(KA)] for i in range(KA)]
    VB = [[nu[i + j + 1][1] for j in range(KB)] for i in range(KB)]
    rVA = rank_fr(VA); rVB = rank_fr(VB)
    t2 = time.time()
    N4 = sum(1 for r in prof.values() if r == 4); N3 = sum(1 for r in prof.values() if r == 3)
    N2 = sum(1 for r in prof.values() if r == 2); N1 = sum(1 for r in prof.values() if r == 1)
    xmax = max((abs(Fr(n, 2) - k) for k in prof), default=Fr(0))
    out = dict(ok=True, n=n, K=K, z=z, rpos=rpos, P_tot=Pt, deficit=dfc, N4=N4, N3=N3, N2=N2, N1=N1, xmax=float(xmax),
               KA=KA, KB=KB, rankV_A=rVA, rankV_B=rVB, rankV=rVA + rVB, degQ=len(Q) - 1, degQA=len(PA) - 1, degQB=len(PB_) - 1,
               z5_zero=z5ok, even_cancel=evenok, even_onesided_max_bits=(math.log2(abs(Eabs.numerator)) - math.log2(Eabs.denominator)) if Eabs else None,
               even_onesided_max_bits_oddP=(math.log2(abs(Eodd.numerator)) - math.log2(Eodd.denominator)) if Eodd else None,
               lemma_match=lemmaok, odd_zero=oddok, v2c=v2f(cont),
               logcontent=(math.log(abs(cont.numerator)) - math.log(cont.denominator)), t_moments=t1 - t0, t_det=t2 - t1)
    out['_Q'] = Q; out['_QA'] = PA; out['_QB'] = PB_; out['_nu'] = nu; out['_R6'] = R6; out['_R8'] = R8
    if want_IR:
        out.update(IR_part(nu, R6, R8, KA, KB))
    out['t_stage1'] = time.time() - t0
    return out

def IR_part(nu, R6, R8, KA, KB):
    """−L±＝𝓘＋𝓡 の行列式（数値）と 𝓡 の階数（厳密：π² を不定元 T とし、R6+T·R8 の size+1 個の特殊化での階数の最大）。"""
    res = {}
    for name, size, sh in (("A", KA, 0), ("B", KB, 1)):
        R6m = [[R6[i + j + sh] for j in range(size)] for i in range(size)]
        R8m = [[R8[i + j + sh] for j in range(size)] for i in range(size)]
        rk = 0
        for t in range(size + 1):
            rk = max(rk, rank_fr([[a+t*b for a,b in zip(u,v)] for u,v in zip(R6m,R8m)]))
            if rk == size:
                break
        res['rankR_' + name] = rk
    prev = None; dps = 120; conv = False
    for it in range(8):
        mp.mp.dps = dps
        z7 = mp.zeta(7); p6 = mp.pi**6; p8 = mp.pi**8
        f = lambda x: mp.mpf(x.numerator)/x.denominator
        negL = [-(f(u) + f(v)*z7) for u, v in nu]
        Rv = [p6*f(a) + p8*f(b) for a, b in zip(R6, R8)]
        Iv = [a - b for a, b in zip(negL, Rv)]
        cur = {}
        for name, size, sh in (("A", KA, 0), ("B", KB, 1)):
            for lab, seq in (("L", negL), ("R", Rv), ("I", Iv)):
                if lab == "R" and res['rankR_' + name] < size:
                    cur[f'logdet{lab}_{name}'] = None; continue
                d = mp.det(mp.matrix([[seq[i + j + sh] for j in range(size)] for i in range(size)])) if size else mp.mpf(1)
                cur[f'logdet{lab}_{name}'] = float(mp.log(abs(d))) if d != 0 else float('-inf')
        if prev is not None and all((cur[k] is None) or math.isfinite(cur[k]) and abs(cur[k] - prev[k]) < 1e-7 for k in cur):
            conv = True; break
        prev = cur; dps = int(dps*1.6)
    cur['IR_dps'] = dps; cur['IR_converged'] = conv
    res.update(cur)
    return res

# ---------------- 2 進の得の内訳
def twoadic_breakdown(n, K, z, Pt, v2c, v2Q):
    s1 = sum(2*v2i(math.factorial(i)) for i in range(1, K))  # v2(0!)=0
    s2 = K*Pt; s3 = K*z*v2i(math.factorial(n))
    A3 = Pt + 1 + z*v2i(math.factorial(n)); D = 2*K + z*n - 1
    lb = s1 + K*(A3 - 3*math.log2(D) - math.log2(D + 1))
    meas = v2c + v2Q
    return dict(sum2v2fact=s1, K_Ptot=s2, Kzv2n=s3, three_sum=s1 + s2 + s3, kilani_comparison=lb, v2Delta=meas, v2c=v2c,
                meas_minus_sum=meas - (s1 + s2 + s3), meas_minus_comparison=meas - lb)
