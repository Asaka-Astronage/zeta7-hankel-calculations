"""Independent Mahler-sum and rational-moment computations; see README for the tested inputs."""
import sys, math, json, time
from fractions import Fraction as Fr

n, K, B, C = (int(a) for a in sys.argv[1:5])
RPOS = [int(a) for a in sys.argv[5].split(',')] if len(sys.argv) > 5 and sys.argv[5] != 'kilani' else [4]*((3*n+1)//2)
ZZ = int(sys.argv[6]) if len(sys.argv) > 6 else 6
PROF = {}
for _i, _r in enumerate(RPOS):
    if _r: PROF[(n-1)//2 - _i] = _r; PROF[(n+1)//2 + _i] = _r
PTOT = sum(PROF.values())
print(f'rpos={RPOS} z={ZZ} P_tot={PTOT} 純粋={PTOT >= 2*K+ZZ*n+1}', flush=True)
MOD = 1 << (B + 16)
t0 = time.time()

def v2(z):
    if z == 0: return 10**9
    if isinstance(z, Fr):
        return v2i(z.numerator) - v2i(z.denominator)
    return v2i(z)
def v2i(z):
    z = abs(z); return (z & -z).bit_length() - 1

# ---- Volkenborn 積分：truncated Mahler 級数 Σ_{c<=C} a_c (-1)^c/(c+1) = Σ_{j<=C} f(j) w_j,
#      w_j = (-1)^j Σ_{c=j}^{C} C(c,j)/(c+1)（2^SH 倍、mod MOD）
SH = 16
invc = []
for c in range(C+1):
    d = c+1; e = v2i(d); o = d >> e
    invc.append((pow(o, -1, MOD) << (SH - e)) % MOD)
wts = [0]*(C+1)
row = [1]  # C(c, j) for j<=c
for c in range(C+1):
    if c > 0:
        row = [1] + [row[j-1] + row[j] for j in range(1, c)] + [1]
    ic = invc[c]
    for j in range(c+1):
        wts[j] = (wts[j] + row[j]*ic) % MOD
    row = [x % MOD for x in row]
wts = [w if j % 2 == 0 else (-w) % MOD for j, w in enumerate(wts)]
def volk(fvals):  # fvals[j] = f(j) mod MOD, 2 進整数。戻り値は 2^SH 倍の値 mod MOD
    return sum(w*f for w, f in zip(wts, fvals)) % MOD

def sig(x):  # MOD の剰余を対称に
    x %= MOD
    return x - MOD if x > MOD//2 else x

# ---- ζ2 の値（自己検査：奇数の逆冪の積分は 0）
zint = {}
for M in (4, 5, 6, 7):
    fv = [pow(2*t+1, -M, MOD) for t in range(C+1)]
    zint[M] = volk(fv)  # = 2^SH ∫(2t+1)^{-M}
for M in (5, 7):
    print(f"self-check ∫(2t+1)^-{M}: v2 >= {min(B,v2(sig(zint[M]))-SH)} (B={B})", flush=True)
# ζ2(7) = ∫(t+1/2)^{-6}/(6·2^7) = 2^6∫(2t+1)^{-6}/(6·2^7) = ∫(2t+1)^{-6}/12
z6 = zint[6]  # 2^SH ∫(2t+1)^-6
# ζ2(7) = z6 / (2^SH * 12) = z6 * inv(3) / 2^(SH+2)
zeta_num = (z6 * pow(3, -1, MOD)) % MOD
ZE = SH + 2   # ζ2(7) ≡ zeta_num / 2^ZE  (mod 2^(B+16-ZE) 程度)
print(f"v2 ζ2(7) = {v2(sig(zeta_num)) - ZE}", flush=True)
zeta_rat = Fr(sig(zeta_num), 1 << ZE)

# ---- 経路2：部分分数（自前）
half = Fr(1, 2)
nodes = sorted(PROF)  # 極 t=-k（位数 PROF[k]）
def ser_mul(a, b, L=4):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(L)]
def ser_lin(c0, c1=1, L=4):  # c0 + c1 u
    s = [Fr(0)]*L; s[0] = Fr(c0); s[1] = Fr(c1); return s
def ser_inv_lin(c0, L=4):  # 1/(c0+u)
    return [Fr((-1)**j) / Fr(c0)**(j+1) for j in range(L)]
def ser_pow(s, e, L=4):
    r = [Fr(1)] + [Fr(0)]*(L-1)
    for _ in range(e): r = ser_mul(r, s, L)
    return r
# u^4 W(-k+u), W(t) = (2t+n) ∏_{j<n}(t+1/2+j)^6 / ∏_{m=-n}^{2n}(t+m)^4
locW = {}
for k in nodes:
    L_ = PROF[k]
    s = ser_lin(-2*k+n, 2, L_) if L_ > 1 else [Fr(-2*k+n)]
    for j in range(n):
        s = ser_mul(s, ser_pow(ser_lin(-k+half+j, 1, L_) if L_ > 1 else [Fr(-k+half+j)], ZZ, L_), L_)
    for m in nodes:
        if m == k: continue
        s = ser_mul(s, ser_pow(ser_inv_lin(m-k, L_), PROF[m], L_), L_)
    locW[k] = s
def HS(k, N):  # ∫(t+1/2+k)^{-M} = ∫(t+1/2)^{-M} - M*HS(k,M+1) を (V1) から自前で
    if k >= 0:
        return sum(Fr(2**N, (2*l+1)**N) for l in range(k))  # Σ_{ℓ=0}^{k-1} 2^N/(2ℓ+1)^N
    else:
        return -sum(Fr(2**N, (1-2*l)**N) for l in range(1, -k+1))  # ∫f(t-N)=∫f - Σ_{ℓ=1}^N f'(-ℓ)
# 確認：f=(t+1/2)^{-M}, f'(ℓ) = -M 2^{M+1}/(2ℓ+1)^{M+1}。
#  k>=0: ∫f(t+k) = ∫f + Σ_{ℓ<k} f'(ℓ) = ∫f - M Σ 2^{M+1}/(2ℓ+1)^{M+1}
#  k<0 (N=-k): ∫f(t-N) = ∫f - Σ_{ℓ=1}^N f'(-ℓ) = ∫f + M Σ 2^{M+1}/(1-2ℓ)^{M+1} = ∫f - M*HS(k,M+1)
phi = lambda i: i*(i+1)*(i+2)
def ab(m):
    # L(x^m) = Σ_k Σ_i r_{k,i} * (-φ_i) * ∫(t+1/2+k)^{-(i+3)} ; x = t + n/2, x_k = n/2 - k
    coef = {M: Fr(0) for M in (4, 5, 6, 7)}  # ∫(t+1/2)^{-M} の係数
    rat = Fr(0)
    for k in nodes:
        xk = Fr(n, 2) - k
        L_ = PROF[k]
        Ps = [Fr(math.comb(m, j)) * xk**(m-j) if j <= m else Fr(0) for j in range(L_)]
        g = ser_mul(Ps, locW[k], L_)  # u^r P W
        for i in range(1, L_+1):
            r = g[L_-i]; M = i+3
            coef[M] += -phi(i)*r
            rat += phi(i)*r*M*HS(k, M+1)
    return coef, rat
# ∫(t+1/2)^{-M} = 2^M ∫(2t+1)^{-M}；ζ2(7) = ∫(t+1/2)^{-6}/(6·2^7)
mom_a, mom_b, z5c = [], [], []
for m in range(2*K-1):
    coef, rat = ab(m)
    z5c.append(coef[4])
    mom_a.append(coef[6]*6*2**7)
    mom_b.append(rat)
print(f"ζ2(5) の係数が全部 0: {all(c == 0 for c in z5c)}; 奇数次 a,b が 0: {all(mom_a[m]==0 and mom_b[m]==0 for m in range(1,2*K-1,2))}  t={time.time()-t0:.1f}", flush=True)

# ---- 経路1：Mahler で L(x^m) を直接（ζ6, ζ8 の扱いも部分分数も使わない）
# f_m(t) = 6 [ε^3] ( x^m W )(t+1/2+ε), x = t+(n+1)/2+ε
# W(t+1/2+ε) = 2^{4(3n+1)} (2t+1+n+2ε) ∏_{j<n}(t+1+j+ε)^6 / ∏_k (2t+1+2k+2ε)^4
def mser_mul(a, b):
    return [sum(a[i]*b[kk-i] for i in range(kk+1)) % MOD for kk in range(4)]
fm = [[0]*(C+1) for _ in range(2*K-1)]
for t in range(C+1):
    s = [(2*t+1+n) % MOD, 2, 0, 0]
    for j in range(n):
        l = [t+1+j, 1, 0, 0]
        for _ in range(ZZ): s = mser_mul(s, l)
    for k in nodes:
        o = 2*t+1+2*k; io = pow(o, -1, MOD)
        inv = [io, (-2*io*io) % MOD, (4*io**3) % MOD, (-8*io**4) % MOD]  # 1/(o+2ε)
        for _ in range(PROF[k]): s = mser_mul(s, inv)
    s = [(c << PTOT) % MOD for c in s]
    x0 = t + (n+1)//2
    xp = [1, 0, 0, 0]
    for m in range(2*K-1):
        fm[m][t] = (6*mser_mul(xp, s)[3]) % MOD
        xp = mser_mul(xp, [x0, 1, 0, 0])
mu = [sig(volk(fm[m])) for m in range(2*K-1)]  # 2^SH L(x^m)
print(f"経路1 の L(x^m) を作った t={time.time()-t0:.1f}", flush=True)
# 照合：2^SH (b + a ζ2) と mu
agree = []
for m in range(2*K-1):
    lhs = (mom_b[m] + mom_a[m]*zeta_rat) * (1 << SH)
    d = lhs - mu[m]
    agree.append(v2(d) if d != 0 else 10**9)
print(f"経路1 と経路2 の一致：min v2(差) = {min(agree)-SH} bits（B={B}、モーメントの v2 は {[v2(Fr(x,1<<SH)) for x in mu[:6:2]]}...）", flush=True)

# ---- 経路1 の Hankel 行列式の v2（整数の代表で厳密 det）
def det_int(Mx):
    M = [row[:] for row in Mx]; N = len(M); sign = 1; prev = 1
    for k in range(N-1):
        if M[k][k] == 0:
            for r in range(k+1, N):
                if M[r][k] != 0:
                    M[k], M[r] = M[r], M[k]; sign = -sign; break
            else:
                return 0
        for i in range(k+1, N):
            for j in range(k+1, N):
                M[i][j] = (M[i][j]*M[k][k] - M[i][k]*M[k][j]) // prev
        prev = M[k][k]
    return sign*M[N-1][N-1]
H1 = [[mu[i+j] for j in range(K)] for i in range(K)]
d1 = det_int(H1)
vmin = min(v2(x) for x in mu if x != 0) - SH
v_d1 = v2(d1) - K*SH
# 誤差の付値は >= (B 程度の精度) + (K-1)*vmin。精度は経路1/2 の一致から読む
prec1 = min(agree) - SH
print(f"経路1：v2 Δ_K(ζ2(7)) = {v_d1}（モーメントの最小 v2={vmin}、信頼の下限 ≈ {prec1 + (K-1)*vmin}）", flush=True)

# ---- 経路2：Δ(X) を厳密に（X=ζ(7) の正規化 v=(127/128)a と Kilani の正規化 Y=ζ2(7)）
def det_fr(Mf):
    den = 1
    for row in Mf:
        for x in row: den = den*x.denominator // math.gcd(den, x.denominator)
    Mi = [[int(x*den) for x in row] for row in Mf]
    return Fr(det_int(Mi), den**len(Mf))
def interp(xs, ys):  # 係数（低次から）
    N = len(xs); coef = [Fr(0)]*N
    for i in range(N):
        basis = [Fr(1)]; dn = Fr(1)
        for j in range(N):
            if j == i: continue
            basis = [Fr(0)] + basis
            for q in range(len(basis)-1): basis[q] -= xs[j]*basis[q+1]
            dn *= (xs[i]-xs[j])
        for q in range(N): coef[q] += ys[i]*basis[q]/dn
    return coef
res = {}
for name, scale in (("X=zeta(7)", Fr(127, 128)), ("Y=zeta2(7) (Kilani)", Fr(1))):
    xs = [Fr(i) for i in range(K+1)]
    ys = [det_fr([[mom_b[i+j] + X*scale*mom_a[i+j] for j in range(K)] for i in range(K)]) for X in xs]
    cf = interp(xs, ys)
    deg = max(i for i, c in enumerate(cf) if c != 0)
    num_g = 0; den_l = 1
    for c in cf:
        if c == 0: continue
        num_g = math.gcd(num_g, c.numerator); den_l = den_l*c.denominator // math.gcd(den_l, c.denominator)
    cont = Fr(num_g, den_l)
    Q = [int(c/cont) for c in cf]
    v2c = v2(cont)
    # 評価点：X=ζ(7) の正規化では Q を (128/127)ζ2(7) で、Kilani では ζ2(7) で
    pt = zeta_rat/scale
    val = sum(Fr(q)*pt**i for i, q in enumerate(Q))
    v2Q = v2(val)
    H = math.log(sum(abs(q) for q in Q))
    res[name] = dict(deg=deg, v2c=v2c, v2Q=v2Q, v2Delta=v2c+v2Q, S2=v2Q*math.log(2), H=H, Q=Q)
    print(f"[{name}] deg={deg} v2c={v2c} v2Q(点)={v2Q} v2Δ={v2c+v2Q} S2={v2Q*math.log(2):.2f} nats H=log||Q||1={H:.2f}  t={time.time()-t0:.1f}", flush=True)
    # 安全の確認：ζ2 の近似の誤差（≈ 2^{B-ZE} 程度）より十分下か
    print(f"   精度の余裕：ζ2 は約 {prec1} bits まで一致済み。v2Q={v2Q} < その精度 → {'ok' if v2Q < prec1 - 50 else 'NG'}", flush=True)
