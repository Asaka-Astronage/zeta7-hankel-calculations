"""Recompute the local valuations of the rational content, grouped by prime band."""
from pathlib import Path
import sys, math, csv, gzip
from fractions import Fraction as Fr
sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "code"))
import prime_check as pc
import arith_budget as ab
def primes_upto(n):
    s = bytearray([1])*(n + 1); s[0:2] = b'\0\0'
    for i in range(2, int(n**0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def vint(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k, n

def leg(n, p):
    t = 0; q = p
    while q <= n: t += n//q; q *= p
    return t

def vS(p, K, N, h, beta):
    return 2*h*leg(K, p) - 2*beta*h*leg(N, p) - 2*sum(leg(2*i, p) for i in range(1, h)) + (h - 1)*(2 if p == 2 else 0)

def flog(p, X):
    k = 0; q = p
    while q <= X: k += 1; q *= p
    return k

def E312(p, s, K, N, h, beta):
    X = max(2*K, 2*beta*N + 4*h + 2)
    return -(s + 1)*h*flog(p, X) - h*leg(s - 1, p) - vS(p, K, N, h, beta)

def ell(A, a, p):
    return sum(1 for j in range(1, A + 1) if j % p in (a % p, (-a) % p))

def Gin(p, s, K, N, h, beta):
    m = (p - 1)//2
    if m == 0: return None, 'p=2'
    lK = {a: ell(K, a, p) for a in range(1, m + 1)}
    lN = {a: ell(N, a, p) for a in range(1, m + 1)}
    tot_b = Fr(beta, 2)*sum(lN.values())
    T, E = divmod(h + tot_b, m)   # tot_b は整数（β 偶数）
    T = int(T); E = int(E)
    order = sorted(range(1, m + 1), key=lambda a: -lK[a])
    eps = {a: (1 if i < E else 0) for i, a in enumerate(order)}
    g = 0; flag = ''
    for a in range(1, m + 1):
        b = Fr(beta, 2)*lN[a]; L = T + eps[a] - b
        if L < 0: flag = 'L_a<0'
        g += L*(T + eps[a] + b - lK[a] - s)
    g = int(g) if Fr(g).denominator == 1 else g
    return g, flag

def pGam(p, s, K, N, h, beta):
    B = ab.Budget(s, beta, Fr(N, K), lam=Fr(h, K))
    return p*B.Gamma(Fr(K, p))

def band(p, K, M):
    if p*p <= K: return 0
    if p*M <= K: return 1
    if 3*p <= K: return 2
    if 2*p <= K: return 3
    if p <= K: return 4
    return 5
BANDS = ['p<=√K', '√K<p<=K/M', 'K/M<p<=K/3', 'K/3<p<=K/2', 'K/2<p<=K', 'K<p']

def analyse(r, M, verbose=True):
    s, K, N, beta, h = r['s'], r['K'], r['N'], r['beta'], r['h']
    num, den = int(r['cnum']), int(r['cden'])
    num = abs(num)
    rows = []; tot = [0.0]*6; totv = [0.0]*6; tote = [0.0]*6
    for p in primes_upto(max(20*K, 4*h + 10)):
        a, num = vint(num, p); b, den = vint(den, p); v = a - b
        bd = band(p, K, M)
        e312 = E312(p, s, K, N, h, beta)
        gi, fl_ = (Gin(p, s, K, N, h, beta) if (3*p <= K and p > 2) else (None, ''))
        pg = float(pGam(p, s, K, N, h, beta)) if (3*p <= K and p > 2) else None
        go = pc.gamma_out(p, s, K, N, beta) if (3*p > K and p <= K) else (0 if p > K else None)
        est = e312 if bd <= 1 else (gi if bd == 2 else go)
        est = int(est) if est is not None and Fr(est).denominator == 1 else est
        if bd == 2 and est is None: est = e312
        if p > K and v == 0 and p > 2*h + 5: continue
        rows.append(dict(p=p, band=bd, v=v, E312=e312, Gin=gi, Ginflag=fl_, pGam=pg, Gout=go, vS=vS(p, K, N, h, beta), est=est,
                         rem=v - est))
        tot[bd] += (v - est)*math.log(p); totv[bd] += v*math.log(p); tote[bd] += est*math.log(p)
    left = (num, den)
    return rows, tot, totv, tote, left



if __name__ == "__main__":
    from reproduce import table
    keys = ["s", "K", "N", "beta", "p", "band", "v", "est", "rem"]
    writer = csv.DictWriter(sys.stdout, keys, lineterminator="\n")
    writer.writeheader()
    for r in table("fixed-ratios"):
        record = {k: int(r[k]) for k in ("s", "K", "N", "beta", "h")}
        record.update(cnum=r["content_num"], cden=r["content_den"])
        rows, _, _, _, left = analyse(record, 4, False)
        assert left == (1, 1), left
        for local in rows:
            combined = {**record, **local}
            writer.writerow({k: combined[k] for k in keys})
