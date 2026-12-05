# 追加の厳密計算：
# (A) 実数側の「最良の組合せ」(1.1) の劣勢解：L = lim -rho_n0/rho_n3（実数）と rho_n0 + L rho_n3 の大きさ
# (B) 同じ R_n の 3 階微分で作る 1 と zeta_2(7) の一次形式（有限計算。LSZ には無い）
#     S7_n := int_{Z_2} R_n'''(t+1/2) dt = rho7_n0 - 120 rho_n3 zeta_2(7)
#     実数側： sum_{m>=0} R_n''''(m+1/2) = 同じ係数の 1 と (1-2^-7) zeta(7) の一次形式
from fractions import Fraction as F
from math import gcd, log
import mpmath as mp
mp.mp.dps = 80

def v2(x):
    x = F(x)
    if x == 0: return None
    a, b, v = x.numerator, x.denominator, 0
    while a % 2 == 0: a //= 2; v += 1
    while b % 2 == 0: b //= 2; v -= 1
    return v
def lcm_upto(n):
    L = 1
    for k in range(1, n+1): L = L*k//gcd(L,k)
    return L

def mul(a, b, N=4):
    c = [F(0)]*N
    for i, x in enumerate(a):
        if x == 0: continue
        for j, y in enumerate(b):
            if i+j < N: c[i+j] += x*y
    return c
def inv_lin(a, N=4):   # 1/(a+u) = sum (-1)^j u^j / a^(j+1)
    return [F((-1)**j, 1)/F(a)**(j+1) for j in range(N)]

def pf(n):
    """r[i][k]: R_n(t) = sum r_{i,k}/(t+k)^i, R_n = 2^{8n}(2t+n)(t+1/2)_n^4/(t)_{n+1}^4"""
    r = {}
    for k in range(n+1):
        g = [F(2**(8*n))*F(n-2*k), F(2**(8*n))*2, F(0), F(0)]       # 2t+n at t=-k+u
        for j in range(n):
            lin = [F(1,2)+j-k, F(1), F(0), F(0)]
            l2 = mul(lin, lin); g = mul(g, mul(l2, l2))
        for j in range(n+1):
            if j == k: continue
            iv = inv_lin(j-k); i2 = mul(iv, iv); g = mul(g, mul(i2, i2))
        for i in range(1, 5): r[(i,k)] = g[4-i]
    return r

NM = 40
rho0, rho3, rho7 = [], [], []
for n in range(NM+1):
    r = pf(n)
    rho3.append(384*sum(r[(3,k)] for k in range(n+1)))
    # H[i+2] 型の部分和
    a0 = F(0); a7 = F(0)
    for k in range(n+1):
        for i in range(1,5):
            s5 = sum(F(1)/F(2*l-1,2)**(i+2) for l in range(1,k+1))
            s7 = sum(F(1)/F(2*l-1,2)**(i+4) for l in range(1,k+1))
            a0 -= i*(i+1)*r[(i,k)]*s5
            a7 += i*(i+1)*(i+2)*(i+3)*r[(i,k)]*s7
    rho0.append(a0); rho7.append(a7)
    assert sum(r[(1,k)] for k in range(n+1)) == 0
    assert sum(r[(2,k)] for k in range(n+1)) == 0 and sum(r[(4,k)] for k in range(n+1)) == 0
# 照合：LSZ の値
assert rho0[1] == -1024 and rho3[1] == 73728 and rho3[0] == 768
def step(n, xn, xm):
    return (32*(2*n+1)*(8*n**4+16*n**3+20*n**2+12*n+3)*xn - 2**16*n**5*xm) / F((n+1)**5)
print("照合: 部分分数の rho_n0, rho_n3 が (1.1) を満たす (n<%d):"%NM,
      all(rho0[n+1]==step(n,rho0[n],rho0[n-1]) and rho3[n+1]==step(n,rho3[n],rho3[n-1]) for n in range(1,NM)))
print("rho7_n0 は (1.1) を満たすか:", all(rho7[n+1]==step(n,rho7[n],rho7[n-1]) for n in range(1,NM)))

# ---- (A)
print("\n== (A) 実数側の劣勢解 ==")
r0 = [F(0), F(-1024)]; r3 = [F(768), F(73728)]
NA = 3200
for n in range(1, NA):
    r0.append(step(n, r0[n], r0[n-1])); r3.append(step(n, r3[n], r3[n-1]))
# L = -lim rho0/rho3 = sum of Casorati/(rho3_n rho3_{n+1}) の望遠鏡。収束は n^-2 なので Richardson
def q(n): return -mp.mpf(r0[n].numerator)/r0[n].denominator/mp.mpf(r3[n].numerator)
seq = [q(n) for n in range(NA+1)]
print("  -rho_n0/rho_n3 (実数): n=50,100,200,400:", [mp.nstr(seq[n],15) for n in (50,100,200,400)])

# 劣勢解の指数は -3 と予想（指数方程式 a^2+4a+3=0、a=-1,-3）。尾 = sum_{m>=n} C_m/(rho3_m rho3_{m+1}) ~ c/n^2
# 加速：尾を直接足す（Casorati は厳密）。m を NA まで足し、残りを c/n^2 型で外挿

# Inverse-power extrapolation at nine and eight points.
pts = (400,600,800,1200,1600,2000,2400,2800,3200)
A = mp.matrix([[1]+[mp.mpf(1)/n**j for j in range(2,10)] for n in pts])
sol = mp.lu_solve(A, mp.matrix([seq[n] for n in pts])); L = sol[0]
pts2 = (400,800,1200,1600,2000,2400,2800,3200)
A2 = mp.matrix([[1]+[mp.mpf(1)/n**j for j in range(2,9)] for n in pts2])
L2 = mp.lu_solve(A2, mp.matrix([seq[n] for n in pts2]))[0]
print("  L (9 点) =", mp.nstr(L,30)); print("  L (8 点) =", mp.nstr(L2,30))
print("  L = lim (外挿, 1/n^2 から 1/n^9 の 9 点) =", mp.nstr(L, 15), "  係数 c2 =", mp.nstr(sol[1],8))
z5 = mp.zeta(5)*31/32
print("  (31/32)zeta(5) =", mp.nstr(z5,15), "  (31/32)zeta(5) - L =", mp.nstr(z5-L,12))
for n in (50,100,200,400):
    rec = (seq[n]-L)*mp.mpf(r3[n].numerator)/mp.mpf(256)**n   # = -(rho0 + L rho3)/256^n
    print(f"  n={n}: |rho_n0 + L rho_n3|/256^n * n^3 = {mp.nstr(abs(rec)*n**3,8)}   I_n/rho_n3 = {mp.nstr(z5-seq[n],12)}")
# ---- (B)
print("\n== (B) 同じ R_n の 3 階微分： 1 と zeta_2(7) の一次形式（有限計算） ==")
z7 = mp.zeta(7)*127/128
print(" n | v2(rho7_n0) | v2(120 rho_n3) | v2(比の差分 n,n+1) | 16n | d_n^7 rho7_n0 整数? | 分母の最小 e (d_n^e) | 実数形 J_n/(120 rho_n3)")
for n in range(1, NM):
    d = rho7[n]/(120*rho3[n]) - rho7[n+1]/(120*rho3[n+1])
    dn = lcm_upto(n)
    e = next((e for e in range(0, 12) if (dn**e*rho7[n]).denominator == 1), None)
    if n <= 8: print('     分母の素因数分解 rho7_n0:', __import__('sympy').factorint(rho7[n].denominator), ' d_2n^e の最小 e:', next((e for e in range(0,14) if (lcm_upto(2*n)**e*rho7[n]).denominator==1), None))
    # 実数側：sum R''''(m+1/2) = sum r_{i,k}(i)_4 [zeta(i+4,1/2) - sum_{l<=k}(l-1/2)^-(i+4)]
    #        = -rho7_n0 + 120*rho_n3*... 符号は下の直接式で
    J = -mp.mpf(rho7[n].numerator)/rho7[n].denominator + mp.mpf((120*rho3[n]).numerator)*z7
    if n <= 12 or n % 5 == 0:
        print(f"{n:3d} | {v2(rho7[n])} | {v2(120*rho3[n])} | {v2(d)} | {16*n} | {(dn**7*rho7[n]).denominator==1} | {e} | {mp.nstr(J/mp.mpf((120*rho3[n]).numerator),10)}")
# 2 進の一次形式の付値の推定： S7_n = rho7_n0 - 120 rho_n3 * xi, xi = lim rho7/(120 rho3)（2 進）
xi = rho7[NM]/(120*rho3[NM])
print(" n | v2(rho7_n0 - 120 rho_n3 * xi_40) | 16n")
for n in list(range(1,13))+[15,20,25,30]:
    print(f"{n:3d} | {v2(rho7[n]-120*rho3[n]*xi)} | {16*n}")
# 実数側の直接和との符号の確認 (n=1)
import sympy as sp
t = sp.symbols('t'); n = 1
R = sp.Integer(2)**(8*n)*(2*t+n)*sp.rf(t+sp.Rational(1,2),n)**4/sp.rf(t,n+1)**4
R4 = sp.lambdify(t, sp.diff(R,t,4), 'mpmath')
s = mp.nsum(lambda m: R4(m+mp.mpf(1)/2), [0, mp.inf])
J1 = -mp.mpf(rho7[1].numerator)/rho7[1].denominator + mp.mpf((120*rho3[1]).numerator)*z7
print("n=1: sum R''''(m+1/2) =", mp.nstr(s,20), "  -rho7_10 + 120 rho_13 (127/128) zeta(7) =", mp.nstr(J1,20))
print("収支の見立て: 高さ 8 log2 + 7 =", 8*log(2)+7, " 対 2 進 16 log2 =", 16*log(2))

# ---- (B') 分母の大きさの実測
print("\n== (B') 分母の実測：log(分母)/n ==")
print(" n | log den(rho_n0)/n (重み5) | log den(rho7_n0)/n (重み7) | うち p<=n の部分 /n | n<p<2n の部分 /n | 高さ7 = log(den*|120 rho_n3|)/n | 2進 v2(S7_n)*log2/n")
import sympy as sp
for n in (10, 15, 20, 25, 30, 35, 39):
    den7 = rho7[n].denominator; den5 = rho0[n].denominator
    fac = sp.factorint(den7)
    lo = sum(e*log(p) for p, e in fac.items() if p <= n); hi = sum(e*log(p) for p, e in fac.items() if p > n)
    h7 = (log(den7) + float(mp.log(mp.mpf(abs((120*rho3[n]).numerator)))))/n
    v = v2(rho7[n]-120*rho3[n]*xi) if n <= 30 else None
    print(f"{n:3d} | {log(den5)/n:.4f} | {log(den7)/n:.4f} | {lo/n:.4f} | {hi/n:.4f} | {h7:.4f} | {('%.4f' % (v*log(2)/n)) if v else '-'}")
    if n in (10, 20): print("     n<p<2n の素数の指数:", {p: e for p, e in fac.items() if p > n})
