#!/usr/bin/env python3
"""Fauzan（Zenodo 22826419 v1）の算術側の収支 A_M を有理数で厳密に作り直す検査器。

使い方:  python3 arith_budget.py [s] [beta] [alpha] [M ...]
  s     : ゼータの引数（奇数。5 が Fauzan、7 が本番）
  beta  : 分子のべき D_N(t)^beta（Fauzan は beta=s+1=6）
  alpha : N/K（Fauzan は 3/40）。lambda=h/K=1-alpha に固定（このとき R(x) の2次の係数が消えて区分的に1次になる）
  M     : 切断（既定 200）

原文の式との対応（Fauzan v1, DOI 10.5281/zenodo.22826419）
  内側（K/M<p<=K/3）: Gamma (5.4) 754-766 行、N(x) (5.5) 770-773 行、R=-Gamma-N (5.6)
  外側（p>K/3）     : (4.12)-(4.14) 646-701 行、R0・d (5.8)-(5.9) 801-812 行、Iout (5.10) 832 行
  中の素数（sqrt(5K)<p<=K/M）: (3.12) 507 行と (5.11) 844 行の 6*lambda/M
  A_M の束ね         : (5.11) 844 行、(5.16)-(5.20) 916-935 行、付録 B.3 1629-1641 行

s と beta への一般化（実装の適用条件は README 参照。根拠は各関数の注記）:
  (4.2) の -4 は -(s-1)（分配公式 (3.7) の p^{-(s-1)}）、6 l_N は beta*l_N。
  b_a = (beta/2) l_N(a)、H = lambda + beta*alpha/2、Gamma の -5 は -s。
  外側の重み (4.12): 残った類 i + (beta/2)δ - (l+s-1)/2、普通の類の費用 (s+2)(l-2)。
  多項式モーメント mu(t^e) は e < ((s-1)/2)(p-1)-1 で整数（(2.2) の因子 (2e+3)…(2e+s)）なので
  階数 r_p <= K + (beta-2)N - ((s-1)/2)(p-1)（s=5, beta=6 で (4.10) の K+4N-2p+2 に一致）。
  中の素数の係数 6 は s+1（Lemma 3.3：P の損 2L0+(s-1)、極の損 L0+s）。
"""
import sys
from fractions import Fraction as Fr

def fl(x):
    x = Fr(x); return x.numerator // x.denominator
def fp(x):
    return Fr(x) - fl(x)
def d0(u):
    return min(u, 1 - u)
def pos(x):
    return x if x > 0 else Fr(0)

class Budget:
    def __init__(self, s=5, beta=6, alpha=Fr(3, 40), lam=None):
        self.s, self.beta, self.al = s, Fr(beta), Fr(alpha)
        self.lam = Fr(lam) if lam is not None else 1 - self.al
        self.c = self.beta / 2                      # b_a = c * l_N(a)
        self.H = self.lam + self.c * self.al        # (2.1) H = 1+2alpha = lambda+3alpha（s=5）
        # R=-Gamma-N の x^2 の係数：-(lambda(2lambda+2beta*alpha-2)) - (2lambda-2beta*lambda*alpha-2lambda^2)
        q2 = -(self.lam*(2*self.lam + 2*self.beta*self.al - 2)) \
             - (2*self.lam - 2*self.beta*self.lam*self.al - 2*self.lam**2)
        self.quad_cancels = (q2 == 0)
        self.violations = set()
        if not (self.al < Fr(1, 3)):     # 外側で N<p（零の類の極 p が除かれない、除く極は a と p-a だけ）
            self.violations.add(('外側 N<p が破れる', float(self.al)))
        self.delta2 = (2*self.al >= Fr(1, 3))   # 2N>=p の素数があり、delta=2 の拡張を使う

    # ---------- 内側 ----------
    def ell(self, x, z):
        return fl(x - z) + fl(x + z) + 1
    def Gamma(self, x):
        s, c, al = self.s, self.c, self.al
        T = fl(2*self.H*x); sp = self.H*x - Fr(T, 2); q = fl(2*x); nplus = (2*x - q) / 2
        zs = sorted({Fr(0), Fr(1, 2), d0(fp(x)), d0(fp(al*x))})
        tot = Fr(0)
        for z0, z1 in zip(zs, zs[1:]):
            if z1 <= z0: continue
            zm = (z0 + z1) / 2
            l = self.ell(x, zm); b = c * self.ell(al*x, zm)
            if T - b < 0:   # (4.4) の後：次元 L_a = T - b_a + eps_a が負になると (5.4) は使えない
                self.violations.add(('内側 L_a<0', float(x)))
            tot += (z1 - z0) * (T - b) * (T + b - l - s)
        return tot + sp*(2*T - q - s) + pos(sp - nplus)
    def J(self, u):
        m = fl(2*u); return m*u - Fr(m*(m + 1), 4)
    def Nf(self, x):
        lam = self.lam
        return 2*lam*x*fl(x) - 2*self.beta*lam*x*fl(self.al*x) - 2*self.J(lam*x)
    def R(self, x):
        return -self.Gamma(x) - self.Nf(x)

    def inner_breaks(self, lo, hi):
        al, lam, H = self.al, self.lam, self.H
        cs = {Fr(2), 2*al, 2*lam, 2*H, abs(2*(H - 1)), 2*(1 - al), 2*(1 + al), 4*al}
        pts = {Fr(lo), Fr(hi)}
        for cc in cs:
            if cc == 0: continue
            k0, k1 = fl(lo*cc), fl(hi*cc) + 1
            for k in range(k0, k1 + 1):
                x = Fr(k) / cc
                if lo < x < hi: pts.add(x)
        return sorted(pts)

    def inner_integral(self, lo, hi, per_unit=False):
        """∫_lo^hi R(x)/x^3 dx を区分ごとに厳密に。各区間で 2 次式を3点で決め、4点目で検証。"""
        pts = self.inner_breaks(lo, hi)
        tot = Fr(0); units = {}
        for l, r in zip(pts, pts[1:]):
            xs = [(3*l + r)/4, (l + r)/2, (l + 3*r)/4, (7*l + r)/8]
            ys = [self.R(x) for x in xs]
            a, b, c2 = quad_fit(xs[:3], ys[:3])
            if a + b*xs[3] + c2*xs[3]**2 != ys[3]:
                raise RuntimeError(f"R は区間 [{l},{r}] で2次式でない（区切りの漏れ）")
            if c2 != 0:
                raise RuntimeError("2次の係数が残る（lambda != 1-alpha）。対数の項は未対応")
            v = a*(1/(2*l*l) - 1/(2*r*r)) + b*(1/l - 1/r)
            tot += v
            if per_unit:
                u = fl(l); units[u] = units.get(u, Fr(0)) + v
        return (tot, units) if per_unit else tot

    # ---------- 外側 ----------
    def class_weights(self, l, delta):
        """類の重み (4.12) を delta（除いた極の数 0,1,2）で一般化。行は l-delta 本。
        i<l-2: min(0, i + (beta/2)delta - (l+s-1)/2)、i>=l-2: 0（j>p の極が全部消える行）。
        delta=2（2N>=p で a と p-a の両方が N 以下）は追加の項（有限検査の範囲は README 参照）。"""
        s, c = self.s, self.c
        return [min(Fr(0), i + c*delta - Fr(l + s - 1, 2)) if i < l - 2 else Fr(0) for i in range(l - delta)]
    def cost(self, l, delta):
        w = self.class_weights(l, delta); return -2*sum(w), sum(1 for x in w if x == 0)
    def cost_rem(self, l):
        return self.cost(l, 1)
    def cost_ord(self, l):
        return self.cost(l, 0)

    def outer_parts(self, y):
        """y=p/K で -gamma_out/K の極限（費用の和, 零の重みの数, 階数）。1/3<y<1。"""
        al, s, beta = self.al, self.s, self.beta
        if y >= 1: return Fr(0), Fr(0), Fr(0)
        if y > Fr(1, 2): base, v = 2, 1 - y
        elif y > Fr(1, 3): base, v = 4, 1 - 2*y
        else: raise ValueError
        cuts = sorted({Fr(0), y/2} | {t for t in (al, v, y - v, y - al) if 0 < t < y/2})
        cost = Fr(0); zeros = Fr(0)
        for a0, a1 in zip(cuts, cuts[1:]):
            am = (a0 + a1)/2
            l = base + (1 if am < v else 0) + (1 if am > y - v else 0)
            delta = (1 if am < al else 0) + (1 if am > y - al else 0)   # a<=N と p-a<=N
            cc, zz = self.cost(l, delta)
            cost += (a1 - a0)*cc; zeros += (a1 - a0)*zz
        rank = pos(1 + (beta - 2)*al - Fr(s - 1, 2)*y)
        return cost, zeros, rank

    def Tout(self, y):
        lam = self.lam
        cost, zeros, rank = (self.outer_parts(y) if y < 1 else (Fr(0), Fr(0), Fr(0)))
        scal = -2*lam*fl(1/y) + sum(pos(2*lam - j*y) for j in range(1, 8))
        return cost + min(rank, zeros) + scal

    def outer_breaks(self):
        al, lam, s, beta = self.al, self.lam, self.s, self.beta
        lo, hi = Fr(1, 3), 2*lam
        c = {lo, hi, Fr(1, 2), Fr(1)}
        c |= {2*lam/j for j in range(1, 8)}
        # 外側の区分の端：基本の1次関数（y の式）の全ての対の交点（取りこぼし対策で一般化）
        rr = Fr(s - 1, 2)
        basic = [(Fr(0), Fr(0)), (al, Fr(0)), (Fr(0), Fr(1, 2)), (Fr(1), Fr(-1)), (Fr(-1), Fr(2)),
                 (Fr(1), Fr(-2)), (Fr(-1), Fr(3)), (-al, Fr(1)), (1 + (beta - 2)*al, -rr),
                 (Fr(0), Fr(1)), (Fr(1), Fr(0))]
        for (a0, a1) in basic:
            for (b0, b1) in basic:
                if a1 != b1:
                    c.add((b0 - a0)/(a1 - b1))
        pts = sorted(x for x in c if lo <= x <= hi)
        # 各区間で rank と zeros の交点を足す（両方とも区間内で1次）
        extra = set()
        for l, r in zip(pts, pts[1:]):
            if r >= 1 or l < lo: continue
            f = lambda y: (lambda t: t[2] - t[1])(self.outer_parts(y))
            y1, y2 = (2*l + r)/3, (l + 2*r)/3
            g1, g2 = f(y1), f(y2)
            if g1 != g2:
                yr = y1 - g1*(y2 - y1)/(g2 - g1)
                if l < yr < r: extra.add(yr)
            # rank の 0 点で折れる場合
        return sorted(set(pts) | extra)

    def Iout(self, table=False):
        pts = self.outer_breaks(); tot = Fr(0); rows = []
        for l, r in zip(pts, pts[1:]):
            xs = [(3*l + r)/4, (l + r)/2, (l + 3*r)/4]
            ys = [self.Tout(x) for x in xs]
            slope = (ys[2] - ys[0])/(xs[2] - xs[0]); b = ys[0] - slope*xs[0]
            if b + slope*xs[1] != ys[1]:
                raise RuntimeError(f"T は [{l},{r}] で1次でない")
            tot += b*(r - l) + slope*(r*r - l*l)/2
            rows.append((l, r, b, slope))
        return (tot, rows) if table else tot

    # ---------- 束ね ----------
    def A_exact(self, M, Iout=None, inner=None):
        """(5.11) の右辺そのもの：Iout + (s+1)lambda/M + ∫_3^M R/x^3。"""
        Io = self.Iout() if Iout is None else Iout
        In = self.inner_integral(3, M) if inner is None else inner
        return Io + Fr(self.s + 1)*self.lam/M + In

def quad_fit(xs, ys):
    (x0, x1, x2), (y0, y1, y2) = xs, ys
    d01 = (y1 - y0)/(x1 - x0); d12 = (y2 - y1)/(x2 - x1)
    c2 = (d12 - d01)/(x2 - x0); b = d01 - c2*(x0 + x1); a = y0 - b*x0 - c2*x0*x0
    return a, b, c2

def fauzan_check():
    """s=5, beta=6, alpha=3/40 で原文の有理数を全部照合する。"""
    B = Budget(5, 6, Fr(3, 40))
    out = []
    ok = lambda name, mine, paper: out.append(f"{'一致' if mine == paper else '不一致'}  {name}: 計算={mine}  原文={paper}")
    assert B.quad_cancels
    Io, rows = B.Iout(table=True)
    ok("Iout (5.10)", Io, Fr(127751, 96000))
    In20, units = B.inner_integral(3, 20, per_unit=True)
    ok("∫_3^20 R/x^3 (5.18)", In20, Fr(322437603634266857629, 7535670527041937280000))
    table3 = {3: Fr(26807,161280), 4: Fr(37383,704000), 5: Fr(37523,8236800), 6: Fr(-120923,6552000),
              7: Fr(-10025233,356428800), 8: Fr(-110029309,3348864000), 9: Fr(-2278419487,64465632000),
              10: Fr(-282415081,7724640000), 11: Fr(-3236921227,87524236800), 12: Fr(-3350220001,90899827200),
              13: Fr(7424224373,2217983040000), 14: Fr(16775764609,955086612480), 15: Fr(369043847,30810528000),
              16: Fr(651380108633,86461373856000), 17: Fr(472851276229,119820121344000),
              18: Fr(4930060867,4724197793280), 19: Fr(-15199801,11563552000)}
    bad = [j for j in table3 if units.get(j) != table3[j]]
    out.append(f"{'一致' if not bad else '不一致'}  表3（単位区間ごと、17行）: 食い違い {bad}")
    lam = B.lam
    Astar = Io + In20 - Fr(2689, 48000)
    ok("A* (5.19)", Astar, Fr(9928298118277006344769, 7535670527041937280000))
    AM = lambda M: Astar + 7*lam/M - (Fr(2923, 240) - Fr(1, 4))/M**2 + Fr(32, M**3)
    ok("A_200 (B.3)", AM(200), Fr(127125602969131786927559, 94195881588024216000000))
    ok("A_100000 (B.3)", AM(100000), Fr(7756864096839411316755964319057, 5887242599251513500000000000000))
    U = Fr(-2733991, 2000000)
    ok("-1600(A200+U)-139/5 (B.3)", -1600*(AM(200) + U) - Fr(139, 5), Fr(3089837638249482469, 58872425992515135000))
    ok("-1600(A1e5+U)-7907/100 (B.3)", -1600*(AM(100000) + U) - Fr(7907, 100),
       Fr(29873543950273155160680943, 3679526624532195937500000000))
    return B, Io, In20, Astar, AM, out, rows

if __name__ == "__main__":
    if len(sys.argv) == 1:
        B, Io, In20, Astar, AM, out, rows = fauzan_check()
        print("== Fauzan の原文の有理数の照合（s=5, beta=6, alpha=3/40）==")
        print("\n".join(out))
        print("表4（外側の1次の区分 y, b, c）：")
        for l, r, b, c in rows: print(f"  [{l}, {r}]  b={b}  c={c}")
        In200 = B.inner_integral(3, 200)
        Aex = B.A_exact(200, Io, In200)
        U = Fr(-2733991, 2000000)
        print(f"∫_20^200 R/x^3 厳密 = {float(In200 - In20):.6f}（Fauzan の上界 -2689/48000 - 下界(5.17) の差では {float(AM(200) - Astar - 7*B.lam/200 + 6*B.lam/200 + Fr(2689,48000) - Fr(2689,48000)):.6f}）")
        print(f"A_200 厳密（(5.11) の右辺そのもの）= {float(Aex):.6f}  原文の A_200 = {float(AM(200)):.6f}")
        print(f"A_200+U：原文 {float(AM(200)+U):.6f}、厳密な内側積分で {float(Aex+U):.6f}")
    else:
        s = int(sys.argv[1]); beta = int(sys.argv[2]); al = Fr(sys.argv[3]); Ms = [int(m) for m in sys.argv[4:]] or [200]
        B = Budget(s, beta, al)
        Io, rows = B.Iout(table=True)
        print(f"s={s} beta={beta} alpha={al} lambda={B.lam} H={B.H} 2次が消える={B.quad_cancels}")
        print(f"Iout = {Io} = {float(Io):.6f}")
        for l, r, b, c in rows: print(f"  [{l}, {r}]  b={b}  c={c}")
        for M in Ms:
            In = B.inner_integral(3, M)
            A = B.A_exact(M, Io, In)
            print(f"M={M}: ∫_3^M R/x^3 = {float(In):.6f}, (s+1)λ/M = {float((s+1)*B.lam/M):.6f}, A_M = {float(A):.6f}")
