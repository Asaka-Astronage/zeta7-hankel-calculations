import sys, math, mpmath as mp
from fractions import Fraction as Fr
from moments import *
mp.mp.dps = 60
# --- 独立の部分分数：P·W を極ごとに直接展開
def pmul(a, b):
    r = [Fr(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] += x*y
    return r
def shift4(a, c):
    out = [Fr(0)]*len(a)
    for i in range(len(a)-1, -1, -1):
        out = pmul(out, [Fr(c), Fr(1)])[:len(a)]
        out[0] += a[i]
    return out[:4]
def analyse(n, e, variant):
    num = [Fr(n), Fr(2)]
    for j in num_shifts(n, variant): num = pmul(num, [Fr(1, 2)+j, Fr(1)])
    for _ in range(e): num = pmul(num, [Fr(n, 2), Fr(1)])
    nodes = range(-n, 2*n+1); coef = {M: Fr(0) for M in range(5, 9)}; rat = Fr(0)
    for k in nodes:
        gs = shift4(num, -k); D = [Fr(1)]
        for kk in nodes:
            if kk != k:
                for _ in range(4): D = pmul(D, [Fr(kk-k), Fr(1)])[:4]
        G = smul(gs+[Fr(0)]*4, sinv(D+[Fr(0)]*4))
        for i in range(1, 5):
            r = G[4-i]; M = i+4; c = -i*(i+1)*(i+2)*(i+3)*r
            coef[M] += c*(2**M-1); rat += -c*HS(k, M)
    return coef, rat
def direct_pm(n, e, variant, L=400):
    def f(tt):
        v = (tt+mp.mpf(n)/2)**e*(2*tt+n)
        for j in num_shifts(n, variant): v *= tt+mp.mpf(1)/2+j
        for k in range(-n, 2*n+1): v /= (tt+k)**4
        return v
    t1 = [mp.diff(f, l+mp.mpf(1)/2, 4) for l in range(0, L)]; t2 = [mp.diff(f, -l+mp.mpf(1)/2, 4) for l in range(1, L+1)]
    return (-mp.fsum(t1)+mp.fsum(t2))/2, mp.fsum(abs(x) for x in t1+t2)/2
for variant in ('pow6', 'poch6n'):
    print('######## W の分子の読み =', variant, '')
    ok1 = True; ok2 = True
    print("== 検算 (i)：L± の直接和（両側 |l|<=400）と『偶数を落とした部分分数』")
    for n in (1, 3):
        for e in (0, 1, 2, 5):
            coef, rat = analyse(n, e, variant)
            vA = mp.mpf(rat.numerator)/rat.denominator + mp.mpf(coef[7].numerator)/coef[7].denominator*mp.zeta(7) + mp.mpf(coef[5].numerator)/coef[5].denominator*mp.zeta(5)
            d, sc = direct_pm(n, e, variant); rel = abs(vA-d)/sc   # 尺度＝項の絶対値の和（奇数次で値が厳密に 0 になる場合があるため）
            # 打ち切りの尾：f'''' ~ l^{deg-4}。deg(PW)=e-6n-3
            ok = rel < mp.mpf(10)**(-12); ok1 &= ok
            print(f"n={n} P=x^{e}: ζ5係数={coef[5]} 部分分数(偶数落とし)={mp.nstr(vA,20)} 直接和={mp.nstr(d,20)} |差|/Σ|項|={mp.nstr(rel,3)} Σ|項|={mp.nstr(sc,6)} {'OK' if ok else 'NG'}", flush=True)
    print("== 検算 (ii)：L± の (rat, ζ7係数) と Lemma 2.1 の (β, α)：b=rat、(127/128)a=ζ7係数（Fraction で厳密に等しいか）")
    for n in (1, 3, 5):
        mo = moments_lemma(n, 6, variant)
        for e in (0, 1, 2, 5, 6):
            coef, rat = analyse(n, e, variant); b, a = mo[e]
            ok = (rat == b) and (coef[7] == Fr(127, 128)*a) and coef[5] == 0; ok2 &= ok
            print(f"n={n} P=x^{e}: b==rat {rat==b}  ζ7係数==(127/128)a {coef[7]==Fr(127,128)*a}  ζ5==0 {coef[5]==0}  a={float(a):.6g} b={float(b):.6g}", flush=True)
    print("検算(i):", "通過" if ok1 else "不通過", " 検算(ii):", "通過" if ok2 else "不通過")

    assert ok1 and ok2
print("== 検算 (iv)：oracle h=16 (N,β)=(1,6)")
from oracle import measure, fauzan
r = measure(7, [(fauzan(17, 1, 6), 16)])
print({k: r[k] for k in ('deg', 'logP', 'logcontent', 'precision_ok')}, "通過" if abs(r['logP']-172.73) < 0.01 and r['deg'] == 16 else "不通過")
