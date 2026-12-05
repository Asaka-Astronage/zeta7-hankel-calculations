import sys, json, math
from fractions import Fraction as Fr
from moments import *
B = 600; MOD = 1 << (B+64); C = B+200
Z = json.loads(__import__("pathlib").Path(__file__).with_name("integral-residue.json").read_text()); Ez = Z['E']; Sz = int(Z['S'])
def tomod(fr, MOD):          # 奇数の分母だけ
    return fr.numerator*pow(fr.denominator, -1, MOD) % MOD
for variant in ('pow6', 'poch6n'):
  for n in (1, 3):
    H = jets(n, variant); mo = moments_lemma(n, 6, variant)
    for e in (0, 1, 2, 4):
        # 主部の係数 r_{k,i}
        terms = []; sh = 0
        for k in range(-n, 2*n+1):
            xk = Fr(n, 2)-k
            for i in range(1, 5):
                r = sum((math.comb(e, b)*xk**(e-b) if b <= e else 0)*H[k][4-i-b] for b in range(0, 4-i+1))
                c = -i*(i+1)*(i+2)*r*2**(i+3)            # (PW)'''(t+1/2) の項 c/(2t+2k+1)^{i+3}
                terms.append((k, i+3, c))
                d = c.denominator; sh = max(sh, (d & -d).bit_length()-1)
        vals = []
        for t in range(C+1):
            s = 0
            for k, m, c in terms:
                s += tomod(c*2**sh, MOD)*pow(pow(2*t+2*k+1, m, MOD), -1, MOD)
            vals.append(s % MOD)
        row = vals; a = []
        for c in range(C+1):
            a.append(row[0]); row = [(row[i+1]-row[i]) % MOD for i in range(len(row)-1)]
        E = max((c+1).bit_length() for c in range(C+1)); S = 0
        for c in range(C+1):
            q = c+1; ee = (q & -q).bit_length()-1; o = q >> ee
            S += (-1)**c*a[c]*pow(o, -1, MOD)*(1 << (E-ee))
        S %= MOD                                         # L(P) = S / 2^{E+sh}
        b_, a_ = mo[e]
        # b + a ζ2(7), ζ2(7) = Sz/(2^Ez * 6 * 2^7)。全体に 2^T を掛けて整数で比べる
        T = 40+Ez+8+sh+E
        for fr in (b_, a_):
            d = fr.denominator; T += (d & -d).bit_length()-1
        rhs = (tomod(b_*2**T, MOD) + tomod(a_*Fr(2**T, 3*2**(Ez+8)), MOD)*(Sz % MOD)) % MOD
        lhs = S*(1 << (T-E-sh)) % MOD
        diff = (lhs-rhs) % MOD
        assert diff == 0, (variant, n, e, diff)
        vd = '∞（mod 2^%d で一致）' % (B+64) if diff == 0 else str(v2int(diff))
        print(f"[{variant}] n={n} P=x^{e}: v2(直接の L·2^T)={v2int(lhs) if lhs else '∞'}  v2(差)={vd}  T={T}", flush=True)
