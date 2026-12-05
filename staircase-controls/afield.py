import numpy as np

def blocks(cfg):
    L = cfg['L']; cc = cfg['U'] + L/2.0
    bl = []
    for (a, b) in cfg['zeros']:
        lo, hi = (a-cc)/L, (b-cc)/L
        bl.append((lo, hi, +1.0)); bl.append((-hi, -lo, +1.0))
    for d in cfg['poles']:
        hw = (L/2.0-d)/L
        bl.append((-hw, hw, -1.0))
    return bl

def x0_of(cfg):
    if 'x0' in cfg: return cfg['x0']
    return (cfg['U'] + cfg['L']/2.0)/cfg['L']

def x0_range(cfg):
    """実軸の交点が動ける範囲：5 本以上の零点ブロックが覆う所（和の消える項）。u=(cc - 番地)/L"""
    L = cfg['L']; cc = cfg['U'] + L/2.0
    ev = sorted(set([a for a, b in cfg['zeros']] + [b for a, b in cfg['zeros']]))
    lo = hi = None
    for p, q in zip(ev[:-1], ev[1:]):
        m = (p+q)/2.0
        if sum(1 for a, b in cfg['zeros'] if a < m < b) >= 5:
            if a_ok(p): pass
            lo = (cc-q)/L if lo is None else min(lo, (cc-q)/L)
            hi = (cc-p)/L if hi is None else max(hi, (cc-p)/L)
    return lo, min(hi, cc/L)

def a_ok(p): return True

def rho_of(cfg):
    return cfg['H']/float(cfg['L'])

def balance(cfg):
    """4H <= sum W - 2 sum l の余り（n あたり）。0 以上なら R=O(t^-2) 以下。"""
    L = cfg['L']
    return sum(L-2*d for d in cfg['poles']) - 2*sum(b-a for a, b in cfg['zeros']) - 4*cfg['H']

def _prim(X, y):
    r2 = X*X + y*y
    with np.errstate(divide='ignore', invalid='ignore'):
        lg = np.where(r2 > 0, 0.5*X*np.log(np.where(r2 > 0, r2, 1.0)), 0.0)
        at = np.where(y > 0, y*np.arctan(X/np.where(y > 0, y, 1.0)), 0.0)
    return lg - X + at

def Phi(u, cfg):
    u = np.asarray(u, dtype=complex)
    x, y = u.real, np.abs(u.imag)
    out = -2*np.pi*y
    for lo, hi, eps in blocks(cfg):
        out = out + eps*(_prim(x+hi, y) - _prim(x+lo, y))
    return out

def Bfac(cfg):
    s = 0.0
    for lo, hi, eps in blocks(cfg):
        d = hi-lo
        s -= eps*d*(np.log(d)-1.0)
    return s

def lam_const(cfg):
    r = rho_of(cfg)
    return r*(3-2*np.log(2*r))

def Umat(wpts, circ):
    """行列 G[k,i] = (1/2)[log max(r_i,|w_k-b_i|) + log max(r_i,|w_k-conj b_i|)]"""
    wpts = np.asarray(wpts, dtype=complex).ravel()
    b = circ[:, 0] + 1j*circ[:, 1]; r = circ[:, 2]
    d1 = np.maximum(np.abs(wpts[:, None]-b[None, :]), r[None, :])
    d2 = np.maximum(np.abs(wpts[:, None]-np.conj(b)[None, :]), r[None, :])
    return 0.5*(np.log(d1)+np.log(d2))

def Emat(circ):
    """Jensen の下界 E[i,j]=(1/2)[log max(ri,rj,|bi-bj|)+log max(ri,rj,|bi-conj bj|)]。I_mu >= w^T E w"""
    b = circ[:, 0] + 1j*circ[:, 1]; r = circ[:, 2]
    rr = np.maximum(r[:, None], r[None, :])
    d1 = np.maximum(np.abs(b[:, None]-b[None, :]), rr)
    d2 = np.maximum(np.abs(b[:, None]-np.conj(b)[None, :]), rr)
    return 0.5*(np.log(d1)+np.log(d2))

def polyline(knots, per_edge=4001, ray_to=40.0, ray_pts=4001):
    """上半分の折れ線＋縦の半直線の標本点"""
    k = np.asarray(knots, dtype=complex)
    pts = []
    t = np.linspace(0, 1, per_edge)
    for a, b in zip(k[:-1], k[1:]):
        pts.append(a + (b-a)*t)
    if ray_to is not None and ray_to > k[-1].imag:
        pts.append(k[-1].real + 1j*np.linspace(k[-1].imag, ray_to, ray_pts))
    return np.concatenate(pts)

def A_field(cfg, knots, circ, per_edge=4001, ray_to=40.0, verbose=False):
    u = polyline(knots, per_edge, ray_to)
    w = circ[:, 3]
    F = Phi(u, cfg) + 2*rho_of(cfg)*(Umat(u*u, circ) @ w)
    i = int(np.argmax(F))
    I = float(w @ Emat(circ) @ w)
    const = lam_const(cfg) + Bfac(cfg) - rho_of(cfg)*I
    if verbose:
        print("  lam=%.6f Bfac=%.6f I_mu(lower)=%.6f const=%.6f" % (lam_const(cfg), Bfac(cfg), I, const))
        print("  sup F=%.6f at u=%.5f%+.5fi" % (F[i], u[i].real, u[i].imag))
    return const + F[i], dict(const=const, sup=F[i], u=u[i], I=I)

G46 = dict(L=46, U=18, H=70, poles=[0, 0, 0, 0, 2, 3, 4, 5, 6, 7],
           zeros=[(0, 10), (-1, 10), (-2, 10), (-3, 11), (-4, 12)])
