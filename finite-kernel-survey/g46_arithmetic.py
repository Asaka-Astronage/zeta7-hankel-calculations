import sys, os, json
from fractions import Fraction as Fr
from math import floor
H, L = 70, 46
# (i) 階乗の尾: ∫_L^∞ Σ_j (2H - jP)_+ dP / (H L) = Σ_{j: jL<2H} (2H-jL)^2/(2j) / (HL)
def fac_tail(H, L):
    s = Fr(0); j = 1
    while j*L < 2*H:
        s += Fr((2*H-j*L)**2, 2*j); j += 1
    return s/(H*L)
t = fac_tail(H, L)
print("factorial tail = %s = %.8f  (目標 1.55114)" % (t, float(t)))

# (ii) 小素数の帯
zeros = [(31, 41), (31, 42), (31, 43), (30, 44), (29, 45)]
poleR = [(16, 1), (17, 1), (18, 1), (19, 1), (20, 1), (21, 1), (23, 4)]
def T1(a, b, u): return floor(b-u) - floor(a-u)
def v_of(u, x):
    mp = sum(m*(T1(-R*x, R*x, u) - floor(2*R*x)) for R, m in poleR)
    mz = sum(T1(-w*x, -a*x, u) + T1(a*x, w*x, u) - 2*floor((w-a)*x) for a, w in zeros)
    return max(0, 4+mp-mz)
def fg(x):
    pts = {Fr(0), Fr(1)}
    for R, m in poleR:
        for e in (R*x, -R*x): pts.add(e - floor(e))
    for a, w in zeros:
        for e in (a*x, -a*x, w*x, -w*x): pts.add(e - floor(e))
    pts = sorted(pts)
    f = g = Fr(0)
    for p, q in zip(pts[:-1], pts[1:]):
        v = v_of((p+q)/2, x)
        f += (q-p)*v; g += (q-p)*(((v-1)**2)//4)
    return f, g
def hurw(e, q, terms=20):
    return sum(Fr(1)/(q+j)**e for j in range(terms)) + Fr(1)/((e-1)*(q+terms-1)**(e-1))
cert = json.load(open(sys.argv[1]))
rooms = cert['arithmetic']['small']
tot = Fr(0); mism = 0
for r in rooms:
    a, b = Fr(r['a']), Fr(r['b'])
    f, g = fg((a+b)/2)
    if f != Fr(r['f']) or g != Fr(r['g']): mism += 1
    q = a+2 if a < Fr(9, 11) else a+1
    tot += (b-a)/L*(f*hurw(2, q) + (f+g)/(2*H)*hurw(3, q))
assert len(rooms)==2124 and mism==0
print("rooms=%d, 自前の f,g が certificate の f,g と違う部屋=%d" % (len(rooms), mism))
print("small band (0,11/20] = %.12f  (目標 0.04991; Hesse 0.049910587979)" % float(tot))
