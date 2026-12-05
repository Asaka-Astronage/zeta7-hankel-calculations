import numpy as np, configs
from scipy.special import zeta
def fg(x, cfg):
    L = cfg['L']; cc = cfg['U'] + L/2.0
    ends = []
    for d in cfg['poles']:
        R = L/2.0 - d
        ends.append((-R*x, R*x, +1, np.floor(2*R*x)))
    for a, b in cfg['zeros']:
        al, om = cc-b, cc-a
        ends.append((al*x, om*x, -1, np.floor((om-al)*x)))
        ends.append((-om*x, -al*x, -1, np.floor((om-al)*x)))
    pts = sorted(set([0.0, 1.0] + [e % 1.0 for lo, hi, s, fl in ends for e in (lo, hi)]))
    f = g = 0.0
    for p, q in zip(pts[:-1], pts[1:]):
        if q-p < 1e-13: continue
        u = (p+q)/2
        v = 4 + sum(s*((np.floor(hi-u) - np.floor(lo-u)) - fl) for lo, hi, s, fl in ends)
        v = max(0.0, v)
        f += (q-p)*v; g += (q-p)*np.floor((v-1)**2/4)
    return f, g
def band(cfg, M=3000):
    tot = 0.0
    for i in range(M):
        x = (i+0.5)/M
        f, g = fg(x, cfg)
        q = x + (2 if x < 9/11 else 1)
        tot += (f*zeta(2, q) + (f+g)/(2*cfg['H'])*zeta(3, q))/M
    return tot/cfg['L']
