import sys
from fractions import Fraction as Fr
from math import comb
import mpmath as mp
import poles as L
mp.mp.dps = 60

def parts(n, rpos, m, z=6):
    prof = L.full_profile(n, rpos); out = []
    for k, r in prof.items():
        g = L.local_series(n, k, prof, z); xk = Fr(n, 2) - k
        for i in range(1, r + 1):
            rho = sum(comb(m, a)*xk**(m - a)*g[r - i - a] for a in range(0, min(m, r - i) + 1))
            out.append((xk, i, rho))
    return out

def fderiv(pp, x, d):
    s = mp.mpc(0)
    for xk, i, rho in pp:
        c = mp.mpf(rho.numerator)/rho.denominator
        coef = (-1)**d*mp.rf(i, d)   # d/dx^d (x−a)^{−i} = (−1)^d (i)_d (x−a)^{−i−d}
        s += c*coef*(x - mp.mpf(xk.numerator)/xk.denominator)**(-i - d)
    return s

def run(n, rpos, label, cs, jmax=2):
    prof = L.full_profile(n, rpos); T = L.node_tables(n, prof, 6)
    for j in range(jmax + 1):
        m = 2*j
        mo = L.moment(n, prof, T, m)
        negL = -(mp.mpf(mo['U'].numerator)/mo['U'].denominator + mp.mpf(mo['V'].numerator)/mo['V'].denominator*mp.zeta(7))
        pp = parts(n, rpos, m)
        loc = {}
        for xk, i, rho in pp: loc.setdefault(xk, {})[i] = rho
        for c in cs:
            Rc = mp.mpf(0)
            for xk, d in loc.items():
                if xk > c:
                    cm2 = d.get(2, Fr(0)); cm4 = d.get(4, Fr(0))
                    Rc += 16*mp.pi**6*mp.mpf(cm2.numerator)/cm2.denominator + mp.mpf(136)/3*mp.pi**8*mp.mpf(cm4.numerator)/cm4.denominator
            cc = mp.mpf(c.numerator)/c.denominator
            f = lambda y: (fderiv(pp, cc + 1j*y, 4)*mp.cot(mp.pi*(cc + 1j*y))).real
            Jc = -mp.quad(f, [-mp.inf, -20, -5, -1, 0, 1, 5, 20, mp.inf])/2
            f3 = fderiv(pp, cc, 3).real
            err = abs(negL - (Rc + Jc))/abs(negL)
            print(f"[{label}] n={n} P=x^{m} c={c}: −L±={mp.nstr(negL, 12)}  𝓡_c={mp.nstr(Rc, 12)}  J_c={mp.nstr(Jc, 12)}  "
                  f"|J_c/−L±|={mp.nstr(abs(Jc/negL), 3)}  相対誤差={mp.nstr(err, 3)}  −f'''(c)={mp.nstr(-f3, 8)}", flush=True)

if __name__ == "__main__":
    # Kilani n=3：節点 |x|≤9/2 が全部 4 位。c=0.25（全部の正の節点が右：𝓡_c=𝓡）と c=1.25（x=1/2 が左に移る）
    run(3, L.kilani_rpos(3), "Kilani", [Fr(1, 4), Fr(5, 4)])
    # 混合配置 n=5, K=16, ρ=1/2（4 位は |x|<5/2 の ±1/2,±3/2、外側は 1 位で P_tot=64）：c=2.25 なら線の右は 1 位だけで 𝓡_c=0
    run(5, L.band_rpos(5, Fr(1, 2), Ptarget=64), "band ρ=1/2", [Fr(1, 4), Fr(9, 4)], jmax=1)
