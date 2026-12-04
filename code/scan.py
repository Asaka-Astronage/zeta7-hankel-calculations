#!/usr/bin/env python3
"""(s, beta, alpha) の格子で 収支 = A_inf（算術、厳密な ∫_3^Mbig ＋ 尾の見積り）＋ U_opt（実数、平衡測度）を出す。
実行: python3 scan.py <s> <beta,...> <alpha,...>"""
import sys
from fractions import Fraction as Fr
from arith_budget import Budget
from real_side import equilibrium
s = int(sys.argv[1]); betas = [int(b) for b in sys.argv[2].split(',')]; als = [Fr(a) for a in sys.argv[3].split(',')]
Mb = 600
print(f"s={s}  A_inf ≈ Iout + ∫_3^{Mb} R/x^3 + (mean R/x^2 の尾 ≈ -lambda/{Mb})、U_opt は平衡測度の上下の界")
print("beta alpha | Iout  ∫inner  A_200  A_inf | U_lo  U_hi | A_200+U_hi  A_inf+U_hi")
for al in als:
    for be in betas:
        B = Budget(s, be, al)
        try:
            Io = B.Iout(); In = B.inner_integral(3, Mb); In200 = B.inner_integral(3, 200)
        except Exception as e:
            raise ValueError(f"arithmetic evaluation failed for beta={be}, alpha={al}") from e
        A200 = B.A_exact(200, Io, In200)
        Ainf = float(Io + In) - float(B.lam)/Mb
        lo, hi, J, Cs = equilibrium(be, al=float(al), lam=float(B.lam), verbose=False)
        flag = (" ※δ=2拡張" if B.delta2 else "") + ("" if not B.violations else " ※無効:" + ",".join(sorted({v[0] for v in B.violations})))
        print(f"{be:3d} {str(al):6s} | {float(Io):.4f} {float(In):+.4f} {float(A200):.4f} {Ainf:.4f} | {lo:+.4f} {hi:+.4f} | {float(A200)+hi:+.4f} {Ainf+hi:+.4f}{flag}", flush=True)
