import sys, math, mpmath as mp
from fractions import Fraction as Fr
from moments import *
mp.mp.dps = 400
z = mp.zeta(7)
f = lambda q: mp.mpf(q.numerator)/q.denominator
for n, K in ((3, 10), (5, 16), (7, 22)):
    mo = moments_lemma(n, 2*K-2, 'pow6')
    uv = [(b, Fr(127, 128)*a) for b, a in mo]
    canc = []; ratio = []
    for m in range(0, 2*K-1, 2):
        u, v = uv[m]; val = f(u)+f(v)*z
        canc.append(float(mp.log(abs(f(u))+abs(f(v))*z)-mp.log(abs(val))))
        ratio.append(float(-f(u)/f(v)))
    print(f"n={n} K={K}: 一次形式の打ち消し log((|u|+|v|ζ)/|u+vζ|)：最大 {max(canc):.3g}、和 {sum(canc):.3g}（偶数の m={0}..{2*K-2}）")
    print(f"   −u/v（もし一次形式が ζ(7) を近似するなら 1.008 に近いはず）：最小 |·| {min(abs(r) for r in ratio):.4g}、最大 |·| {max(abs(r) for r in ratio):.4g}、先頭 {[round(r,3) for r in ratio[:4]]}")
    print(f"   log|u_m|, log|v_m| (m=0,2,4): {[ (round(float(mp.log(abs(f(uv[m][0])))),2), round(float(mp.log(abs(f(uv[m][1])))),2)) for m in (0,2,4)]}")
    # 行列式の段
    tot_h = 0; tot_d = 0; tot_l1 = 0
    for blk, off, Kb in (('A', 0, (K+1)//2), ('B', 1, K//2)):
        nu = [uv[2*j] for j in range(K)][off:]
        M = mp.matrix(Kb, Kb)
        for i in range(Kb):
            for j in range(Kb): M[i, j] = f(nu[i+j][0])+f(nu[i+j][1])*z
        ld = mp.log(abs(mp.det(M)))
        had = sum(mp.log(mp.sqrt(sum(M[i, j]**2 for j in range(Kb)))) for i in range(Kb))
        coef = det_poly_uv(nu, Kb)
        l1 = mp.log(sum(abs(f(c))*z**i for i, c in enumerate(coef)))
        val = sum(f(c)*z**i for i, c in enumerate(coef))
        print(f"   塊 {blk}（大きさ {Kb}）：log|det|={float(ld):.2f}（係数から {float(mp.log(abs(val))):.2f}） Hadamard の上界−log|det|={float(had-ld):.2f}  log Σ|係数|ζ^i − log|det|={float(l1-ld):.3f}")
        # 2 進の同じ量（Hadamard に当たるもの）は evaluate.py の S2 を見る
