#!/usr/bin/env python3
"""ap.py の (1) 恒等式の照合を、積分の区切りを細かくして（dps 60、maxdegree 10）やり直す。"""
import sys, json
from fractions import Fraction as F
from math import comb
import mpmath as mp
import pearson as D
from ap import r_func, g_complex
pts = [0] + [0.25*i for i in range(1, 17)] + [5, 6, 8, 10, 13, 16, 20, 25, 32, mp.inf]
for h, b, a in [(4, 30, [20]*5 + [19, 18, 17, 16]), (4, 30, [20]*9), (2, 20, [13]*4 + [12, 11, 10])]:
    P = D.params(h, b, a); fun = D.functionals(h, b, a, 2); r = r_func(h, b, a, 2); errs = []
    for m in (0, 1, 2):
        mp.mp.dps = 400; z = mp.zeta(h + 3); C, B = fun[m]
        Fv = mp.mpf(C.numerator)/C.denominator + comb(h + 2, h)*mp.mpf(B.get(3, F(0)).numerator)/B.get(3, F(1)).denominator*z
        rv = mp.mpf(r[m].numerator)/r[m].denominator
        mp.mp.dps = 60; c0 = mp.mpf(2*b + 1)/2
        Ip = 2*mp.quad(lambda y: mp.im(g_complex(mp.mpc(c0, y), h, b, a, m))/(mp.exp(2*mp.pi*y) + 1), [mp.mpf(p) if p != mp.inf else p for p in pts], maxdegree=10)
        mp.mp.dps = 400
        errs.append(float(abs(Fv - rv - Ip)/max(abs(Fv), abs(rv))))
    print(json.dumps(dict(h=h, b=b, a=a, AP_rel_err_fine=errs)), flush=True)
