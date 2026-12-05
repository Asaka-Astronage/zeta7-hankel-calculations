# LSZ (arXiv:2505.05005) の漸化式 (1.1) から rho_{n,0}, rho_{n,3} を有理数で厳密に出し、
# 注 3.4 の実数側の一次形式 I_n = rho_{n,0} + rho_{n,3} (1-2^-5) zeta(5) と
# 2 進側 S_n = rho_{n,0} + rho_{n,3} zeta_2(5) を比べる。
from fractions import Fraction as F
from math import comb, gcd, log
import mpmath as mp
import sympy as sp

NMAX = 80
mp.mp.dps = 80

def v2(x):
    x = F(x)
    if x == 0: return None
    a, b, v = x.numerator, x.denominator, 0
    while a % 2 == 0: a //= 2; v += 1
    while b % 2 == 0: b //= 2; v -= 1
    return v

# ---- 0. 独立な初期値：部分分数から (3.3)(3.4) を n=0..3 で直接計算
t = sp.symbols('t')
def direct(n):
    R = sp.Integer(2)**(8*n) * (2*t+n) * sp.rf(t+sp.Rational(1,2), n)**4 / sp.rf(t, n+1)**4
    r = {}
    for k in range(n+1):
        g = sp.cancel(R*(t+k)**4)
        for i in range(1,5):
            r[(i,k)] = sp.diff(g, t, 4-i).subs(t,-k)/sp.factorial(4-i)
    rho3 = 384*sum(r[(3,k)] for k in range(n+1))
    rho0 = -sum(i*(i+1)*r[(i,k)]/(sp.Rational(2*l-1,2))**(i+2)
                for i in range(1,5) for k in range(n+1) for l in range(1,k+1))
    s1 = sum(r[(1,k)] for k in range(n+1))
    return F(int(sp.numer(rho0)), int(sp.denom(rho0))), F(int(sp.numer(rho3)), int(sp.denom(rho3))), s1, R

print("== 0. 部分分数からの直接計算 (n=0..3) ==")
dir_vals = {}
for n in range(4):
    r0, r3, s1, R = direct(n)
    dir_vals[n] = (r0, r3)
    print(f"n={n}: rho_n0={r0}  rho_n3={r3}  sum r_(n,1,k)={s1}")

# ---- 1. 漸化式 (1.1)
def step(n, xn, xm):
    return (32*(2*n+1)*(8*n**4+16*n**3+20*n**2+12*n+3)*xn - 2**16*n**5*xm) / F((n+1)**5)
r0 = [F(0), F(-1024)]; r3 = [F(768), F(73728)]
for n in range(1, NMAX):
    r0.append(step(n, r0[n], r0[n-1])); r3.append(step(n, r3[n], r3[n-1]))
print("\n== 1. 漸化式と直接計算の一致 (n=0..3) ==")
for n in range(4):
    assert (r0[n], r3[n]) == dir_vals[n][:2]
    print(n, r0[n], r3[n])

# 補題 5.2 の二重和
def rho_binom(n):
    return sum(2**(4*(n-k))*comb(2*i,i)**2*comb(2*n-2*i,n-i)*comb(2*k-2*i,k-i)*comb(2*k,k)**2*comb(2*n-2*k,n-k)
               for k in range(n+1) for i in range(k+1))
ok = all(r3[n] == 768*rho_binom(n) for n in range(0, 31))
assert ok
print("rho_n3 = 768*二重和 (n<=30):", ok, " rho_0..3 =", [rho_binom(n) for n in range(4)])
# 行列式の式 補題 4.2(b)
ok = all(r0[n]*r3[n+1]-r0[n+1]*r3[n] == F(3*2**(16*n+18), (n+1)**5) for n in range(NMAX))
assert ok
print("Casorati = 3*2^(16n+18)/(n+1)^5 (n<%d):"%NMAX, ok)

# 分母
def lcm_upto(n):
    L = 1
    for k in range(1, n+1): L = L*k//gcd(L,k)
    return L
print("\n== 2. 分母 ==")
print("rho_n3 が整数 (n<=%d):"%NMAX, all(x.denominator==1 for x in r3))
print("d_n^5 rho_n0 が整数 (1<=n<=%d):"%NMAX, all((lcm_upto(n)**5*r0[n]).denominator==1 for n in range(1,NMAX+1)))

# ---- 3. 実数側
z5 = mp.zeta(5)*mp.mpf(31)/32
def I(n): return mp.mpf(r0[n].numerator)/r0[n].denominator + mp.mpf(r3[n].numerator)*z5
print("\n== 3. 実数側 I_n = rho_n0 + rho_n3*(31/32)zeta(5)  (rho は厳密、zeta(5) は %d 桁) =="%mp.mp.dps)
# 独立な検算：直接の級数 sum_m R_n''(m+1/2)
for n in range(0,4):
    R = direct(n)[3]
    R2 = sp.lambdify(t, sp.diff(R, t, 2), 'mpmath')
    s = mp.nsum(lambda m: R2(m+mp.mpf(1)/2), [0, mp.inf])
    assert mp.almosteq(s, I(n), rel_eps=mp.mpf("1e-45"))
    print(f"  n={n}: 級数の直接和 = {mp.nstr(s,25)}   I_n = {mp.nstr(I(n),25)}")
print(" n | log|I_n|/n | I_n/256^n | n^3 I_n/256^n | rho_n3/256^n * n | -rho_n0/rho_n3-(31/32)z5 | *n^2 | log|d_n^5 I_n|/n")
for n in list(range(1,13))+list(range(15,NMAX+1,5)):
    In = I(n); s = In/mp.mpf(256)**n
    err = -In/mp.mpf(r3[n].numerator)
    dn = lcm_upto(n)
    print(f"{n:3d} | {mp.nstr(mp.log(abs(In))/n,8):>10} | {mp.nstr(s,8):>13} | {mp.nstr(s*n**3,8):>11} | {mp.nstr(mp.mpf(r3[n].numerator)/mp.mpf(256)**n*n,8):>10} | {mp.nstr(err,6):>12} | {mp.nstr(err*n**2,8):>10} | {mp.nstr((5*mp.log(dn)+mp.log(abs(In)))/n,8)}")
print("log 256 =", mp.nstr(mp.log(256),10), "  符号:", "全部同符号" if all(I(n)*I(1)>0 for n in range(1,NMAX+1)) else "符号が変わる")
# 局所指数：n^a の a を I_n と rho_n3 について推定
for name, seq in (("I_n", [I(n) for n in range(NMAX+1)]), ("rho_n3", [mp.mpf(x.numerator) for x in r3])):
    n = NMAX-1
    a = mp.log(abs(seq[n+1]/seq[n])/256)/mp.log(mp.mpf(n+1)/n)
    print(f"  {name}: 256^n n^a の a の推定 (n={n}) = {mp.nstr(a,8)}")

# ---- 4. 2 進側
print("\n== 4. 2 進側 ==")
# zeta_2(5) を定義 (2.1) から独立に（低精度）： (1/16) lim 2^-N sum_{k<2^N} [(1+4k)^-4+(3+4k)^-4]
N = 18; M = 2**(N+40)
tot = sum(pow(1+4*k,-4,M)+pow(3+4*k,-4,M) for k in range(2**N)) % M
assert tot % 2**N == 0
val_def = F(tot, 2**N)/16   # 2 進数として mod 2^(~N-?) で意味を持つ
# 高精度の zeta_2(5)：-rho_{N,0}/rho_{N,3} (n=NMAX)
PREC = 16*NMAX - 40
def to_2adic(x, prec):
    x = F(x); v = v2(x)
    if v is None: return 0, prec
    y = x / F(2)**v
    return (y.numerator * pow(y.denominator, -1, 2**prec)) % 2**prec, v   # unit part, valuation
approx = -r0[NMAX]/r3[NMAX]
u, v = to_2adic(approx, PREC)
print("v2(zeta_2(5) の近似) =", v, " (zeta_2(5) = 2^v * unit)")
# 定義との一致
d = approx - val_def
print("定義 (2.1) の N=%d の和との差の 2 進付値 v2 ="%N, v2(d), " (N に近ければ一致)")
print(" n | v2(S_n) (S_n=rho_n0+rho_n3*zeta_2(5), zeta_2(5) は n=%d の近似) | 16n | v2(rho_n3) | v2(rho_n0)"%NMAX)
for n in list(range(0,13))+list(range(15,NMAX-9,5)):
    Sn = r0[n] + r3[n]*approx      # = (Casorati の望遠鏡和) 厳密な有理数、2 進で S_n に 16*NMAX 程度まで一致
    print(f"{n:3d} | {v2(Sn)} | {16*n} | {v2(r3[n])} | {v2(r0[n])}")

# ---- 5. 収支
print("\n== 5. 収支 (n あたりの指数、nats) ==")
for n in (20,40,60,NMAX-10):
    dn = lcm_upto(n); In = I(n)
    Sn = r0[n] + r3[n]*approx
    hgt = (5*log(dn) + float(mp.log(mp.mpf(abs(r3[n].numerator)))))/n
    print(f"n={n}: 高さ log(d_n^5|rho_n3|)/n = {hgt:.4f} ; 2進 -log|d_n^5 S_n|_2/n = {(v2(Sn)+5*v2(F(dn)))*log(2)/n:.4f} ; 実数 log|d_n^5 I_n|/n = {float((5*mp.log(dn)+mp.log(abs(In)))/n):.4f}")
print("理論値: 高さ 8 log2 + 5 =", 8*log(2)+5, "; 2 進 16 log 2 =", 16*log(2))
