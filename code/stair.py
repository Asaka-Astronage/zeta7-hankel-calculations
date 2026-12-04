#!/usr/bin/env python3
"""階段状の分子 W(t)=prod_k prod_{N_{k-1}<j<=N_k} (t+j^2)^{beta_k} での Fauzan 型の収支。。
steps = [(alpha_1, beta_1), (alpha_2, beta_2), ...]（alpha は増加、N_k = alpha_k K）。h = K - N_last。
一段（[(alpha, beta)]）なら arith_budget.Budget・real_side と同じ値になることを自己検査する。
実行: python3 stair.py s "a1:b1,a2:b2" [...]
"""
import sys, math
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import minimize
from arith_budget import Budget, fl, fp, d0, pos
import real_side as rs

class Stair(Budget):
    def __init__(self, s, steps):
        self.steps = [(Fr(a), Fr(b)) for a, b in steps]
        aN = self.steps[-1][0]
        super().__init__(s, self.steps[-1][1], aN)          # lam = 1 - alpha_last
        self.al = aN
        # B = sum beta_k (alpha_k - alpha_{k-1})：分子の次数 / K
        prev = Fr(0); Bsum = Fr(0)
        for a, b in self.steps: Bsum += b*(a - prev); prev = a
        self.Bsum = Bsum
        self.H = self.lam + Bsum/2
        self.violations = set()
        if not (aN < Fr(1, 3)): self.violations.add(('外側 N<p が破れる', float(aN)))
        self.delta2 = (2*aN >= Fr(1, 3))
    def beta_of(self, u):
        """K を単位にした位置 u（0<u<=alpha_last）での分子のべき。"""
        for a, b in self.steps:
            if u < a: return b
        return Fr(0)
    # ---- 内側 ----
    def b_inner(self, x, z):
        tot = Fr(0); prevl = 0
        for a, b in self.steps:
            l = self.ell(a*x, z); tot += b*(l - prevl); prevl = l
        return tot/2
    def Gamma(self, x):
        s = self.s
        T = fl(2*self.H*x); sp = self.H*x - Fr(T, 2); q = fl(2*x); nplus = (2*x - q)/2
        zs = {Fr(0), Fr(1, 2), d0(fp(x))} | {d0(fp(a*x)) for a, _ in self.steps}
        zs = sorted(zs); tot = Fr(0)
        for z0, z1 in zip(zs, zs[1:]):
            if z1 <= z0: continue
            zm = (z0 + z1)/2
            l = self.ell(x, zm); b = self.b_inner(x, zm)
            if T - b < 0: self.violations.add(('内側 L_a<0', float(x)))
            if b.denominator != 1: self.violations.add(('内側 b_a が整数でない', float(x)))
            tot += (z1 - z0)*(T - b)*(T + b - l - s)
        return tot + sp*(2*T - q - s) + pos(sp - nplus)
    def Nf(self, x):
        lam = self.lam; tot = 2*lam*x*fl(x); prev = 0
        for a, b in self.steps:
            m = fl(a*x); tot -= 2*b*lam*x*(m - prev); prev = m
        return tot - 2*self.J(lam*x)
    def inner_breaks(self, lo, hi):
        lam, H = self.lam, self.H
        cs = {Fr(2), 2*lam, 2*H, abs(2*(H - 1))}
        als = [a for a, _ in self.steps]
        for a in als: cs |= {2*a, 2*(1 - a), 2*(1 + a), 4*a}
        for a in als:
            for b in als:
                if a != b: cs |= {2*(a + b), 2*abs(a - b)}
        pts = {Fr(lo), Fr(hi)}
        for cc in cs:
            if cc == 0: continue
            for k in range(fl(lo*cc), fl(hi*cc) + 2):
                x = Fr(k)/cc
                if lo < x < hi: pts.add(x)
        return sorted(pts)
    # ---- 外側 ----
    def class_cost_stair(self, l, removed_betas):
        s = self.s; delta = len(removed_betas); c = sum(removed_betas, Fr(0))/2
        w = [min(Fr(0), i + c - Fr(l + s - 1, 2)) if i < l - 2 else Fr(0) for i in range(l - delta)]
        return -2*sum(w), sum(1 for x in w if x == 0)
    def outer_parts(self, y):
        s = self.s
        if y >= 1: return Fr(0), Fr(0), Fr(0)
        if y > Fr(1, 2): base, v = 2, 1 - y
        elif y > Fr(1, 3): base, v = 4, 1 - 2*y
        else: raise ValueError
        cuts = {Fr(0), y/2, v, y - v}
        for a, _ in self.steps: cuts |= {a, y - a}
        cuts = sorted(t for t in cuts if 0 <= t <= y/2)
        cost = Fr(0); zeros = Fr(0)
        for a0, a1 in zip(cuts, cuts[1:]):
            if a1 <= a0: continue
            am = (a0 + a1)/2
            l = base + (1 if am < v else 0) + (1 if am > y - v else 0)
            rb = [self.beta_of(u) for u in (am, y - am) if u < self.al]
            cc, zz = self.class_cost_stair(l, rb)
            cost += (a1 - a0)*cc; zeros += (a1 - a0)*zz
        # 階数：多項式部分の次数 i+j+B K - K、整数性の閾値 ((s-1)/2)(p-1)-1 → rank <= 2h - r(p-1) + B K - K
        rank = pos(2*self.lam + self.Bsum - 1 - Fr(s - 1, 2)*y)
        return cost, zeros, rank
    def outer_breaks(self):
        lam, s = self.lam, self.s
        lo, hi = Fr(1, 3), 2*lam
        c = {lo, hi, Fr(1, 2), Fr(1)} | {2*lam/j for j in range(1, 8)}
        rr = Fr(s - 1, 2)
        basic = [(Fr(0), Fr(0)), (Fr(0), Fr(1, 2)), (Fr(1), Fr(-1)), (Fr(-1), Fr(2)), (Fr(1), Fr(-2)),
                 (Fr(-1), Fr(3)), (2*lam + self.Bsum - 1, -rr), (Fr(0), Fr(1)), (Fr(1), Fr(0))]
        for a, _ in self.steps: basic += [(a, Fr(0)), (-a, Fr(1))]
        for (a0, a1) in basic:
            for (b0, b1) in basic:
                if a1 != b1: c.add((b0 - a0)/(a1 - b1))
        pts = sorted(x for x in c if lo <= x <= hi)
        extra = set()
        for l, r in zip(pts, pts[1:]):
            if r > 1: continue
            f = lambda y: (lambda t: t[2] - t[1])(self.outer_parts(y))
            y1, y2 = (2*l + r)/3, (l + 2*r)/3
            g1, g2 = f(y1), f(y2)
            if g1 != g2:
                yr = y1 - g1*(y2 - y1)/(g2 - g1)
                if l < yr < r: extra.add(yr)
        return sorted(set(pts) | extra)

# ---- 実数側 ----
def V_stair(t, steps):
    t = np.asarray(t, float); st = np.sqrt(t)
    def I0(a):   # ∫_0^a log(t+u^2) du
        if a == 0: return np.zeros_like(t)
        with np.errstate(divide='ignore', invalid='ignore'):
            at = np.where(st > 0, np.arctan(a/np.where(st > 0, st, 1)), math.pi/2)
        return a*np.log(t + a*a) - 2*a + 2*st*at
    v = 2*math.pi*st + I0(1.0); prev = 0.0
    for a, b in steps:
        v = v - b*(I0(a) - I0(prev)); prev = a
    return v

def Cstar_stair(steps, lam):
    xl = lambda a: a*math.log(a) - a if a > 0 else 0.0
    tot = -2*lam + 3*lam*lam - 2*lam*lam*math.log(2*lam); prev = 0.0
    for a, b in steps:
        tot -= 2*lam*b*(xl(a) - xl(prev)); prev = a
    return tot

def equilibrium_stair(steps, lam, L=1.4, n=300):
    k = np.arange(n + 1); x = L*(k/n)**2; A, B = x[:-1], x[1:]; w = B - A
    Ai, Bi, Aj, Bj = A[:, None], B[:, None], A[None, :], B[None, :]
    K = (rs.Gf(Bi - Aj) + rs.Gf(Ai - Bj) - rs.Gf(Bi - Bj) - rs.Gf(Ai - Aj))/(w[:, None]*w[None, :])
    s = np.linspace(0, 1, 33)
    Vm = np.array([np.trapezoid(V_stair(A[i] + s*w[i], steps), s) for i in range(n)])
    res = minimize(lambda m: -(m @ K @ m) + Vm @ m, np.full(n, lam/n), jac=lambda m: -2*(K @ m) + Vm,
                   method='SLSQP', bounds=[(0, None)]*n,
                   constraints=[{'type': 'eq', 'fun': lambda m: m.sum() - lam, 'jac': lambda m: np.ones(n)}],
                   options={'maxiter': 2000, 'ftol': 1e-14})
    m = res.x; J = -res.fun; I = m @ K @ m
    t = np.concatenate([np.linspace(0, L, 60001), np.linspace(L, 40, 20001)])
    Ut = sum(m[i]/w[i]*(rs.Hf(t - A[i]) - rs.Hf(t - B[i])) for i in range(n))
    M0 = (2*Ut - V_stair(t, steps)).max(); Cs = Cstar_stair(steps, lam)
    return Cs + J, Cs + lam*M0 - I

def budget(s, steps, Mb=600):
    S = Stair(s, steps)
    Io = S.Iout(); In = S.inner_integral(3, Mb)
    Ainf = float(Io + In) - float(S.lam)/Mb
    lo, hi = equilibrium_stair([(float(a), float(b)) for a, b in S.steps], float(S.lam))
    return S, float(Io), float(In), Ainf, lo, hi

if __name__ == "__main__":
    s = int(sys.argv[1])
    # 自己検査：一段なら scan と一致するはず
    for spec in sys.argv[2:]:
        steps = [tuple(Fr(v) for v in st.split(':')) for st in spec.split(',')]
        S, Io, In, Ainf, lo, hi = budget(s, steps)
        fl_ = (" ※δ=2拡張" if S.delta2 else "") + ("" if not S.violations else " ※無効:" + ",".join(sorted({v[0] for v in S.violations})))
        print(f"{spec:28s} Iout={Io:.4f} ∫in={In:+.4f} A_inf={Ainf:.4f} U∈[{lo:+.4f},{hi:+.4f}] 収支={Ainf+hi:+.4f}{fl_}", flush=True)
