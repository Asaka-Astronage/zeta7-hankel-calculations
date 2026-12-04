# 内側 L_a = T - b_a + eps >= 0 の余裕。有限の T は 2Hx-21/20 < T < 2Hx、b_max=(beta/2)(floor(2 alpha x)+1)。
# 整数 T-b_max > m(x) := 2Hx - 21/20 - b_max なので、inf m > -1 なら L_a >= 0。
from fractions import Fraction as Fr
import math
def inf_m(beta, al):
    lam=1-al; H=lam+Fr(beta,2)*al; best=None
    # m は b_max の跳びの直後 (x=k/(2al)) と x=3 で最小
    cands=[Fr(3)]+[Fr(k)/(2*al) for k in range(1,400) if Fr(k)/(2*al)>=3]
    for x in cands:
        bm=Fr(beta,2)*(math.floor(2*al*x)+1)
        m=2*H*x-Fr(21,20)-bm
        if best is None or m<best[0]: best=(m,x)
    return best
for beta in (4,6,8,10,12,16):
    row=[]
    for a in ("3/40","1/10","1/8","3/20","33/200","1/6","7/40","1/5","1/4","3/10"):
        m,x=inf_m(beta,Fr(a)); row.append(f"{a}:{float(m):+.2f}{'' if m>-1 else '×'}")
    print(beta,"  ".join(row))
