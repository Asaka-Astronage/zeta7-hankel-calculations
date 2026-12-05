import sys, os
import numpy as np

def pre(cfg):
    L = float(cfg['L']); cc = cfg['U'] + L/2.0
    R = np.array([L/2.0 - d for d in cfg['poles']], dtype=float)
    al = np.array([cc - b for a, b in cfg['zeros']], dtype=float)
    om = np.array([cc - a for a, b in cfg['zeros']], dtype=float)
    S = float(cfg['S']) if 'S' in cfg else float(min(b for a, b in cfg['zeros']))
    return dict(L=L, cc=cc, R=R, al=al, om=om, ell=om-al, S=S, hc=cc-S, H=float(cfg['H']), Rmax=float(R.max()), mmax=len(R))

def F_of_P(pc, P, modes=('five', 'hyb', 'hybs'), detail=False):
    R, al, om, ell, hc, H, Rmax, mmax = pc['R'], pc['al'], pc['om'], pc['ell'], pc['hc'], pc['H'], pc['Rmax'], pc['mmax']
    ends = np.concatenate([R, al, om, [hc]])
    res = np.concatenate([np.mod(ends, P), np.mod(-ends, P)])
    k = np.arange(0, int(np.ceil(Rmax/P)) + 1)
    g = (res[:, None] + k[None, :]*P).ravel()
    g = g[(g > 0) & (g < Rmax)]
    b = np.unique(np.round(np.concatenate([[0.0, Rmax], R, g]), 12))
    b = b[(b >= 0) & (b <= Rmax)]
    wd = np.diff(b); keep = wd > 1e-10
    rho = ((b[:-1] + b[1:])/2)[keep]; wd = wd[keep]
    fl = np.floor
    m = (rho[:, None] < R[None, :]).sum(1)
    pcnt = (fl((R[None, :]-rho[:, None])/P) - fl((-R[None, :]-rho[:, None])/P)).sum(1)
    nd = (pcnt - m).astype(int)
    z = (fl((om[None, :]-rho[:, None])/P) - fl((al[None, :]-rho[:, None])/P)
         + fl((-al[None, :]-rho[:, None])/P) - fl((-om[None, :]-rho[:, None])/P)).sum(1).astype(int)
    beta = int(fl(2*R/P).sum() - 2*fl(ell/P).sum())
    v0 = z - nd + beta
    rr = fl((hc + rho)/P); ll = fl((hc - rho)/P)
    Jo = rr > 0; Je = ll != rr
    NEG = -10**6
    ck = np.full((mmax, len(rho)), NEG, dtype=np.int64)
    for kk in range(mmax):
        for e in range(1, mmax - kk + 1):
            ok = m >= kk + e
            o = m - e - kk
            iota = np.where(nd > 0, o, np.minimum(o, z))
            J = Jo if (e % 2 == 1) else Je
            sc = -v0 + iota + (e + 4)*J
            ck[kk] = np.where(ok, np.maximum(ck[kk], sc), ck[kk])
    p1 = np.full_like(ck, NEG); p2 = np.full_like(ck, NEG)
    run1 = np.full(len(rho), NEG, dtype=np.int64); run2 = np.full(len(rho), NEG, dtype=np.int64)
    for a in range(mmax - 1, -1, -1):
        run1 = np.maximum(run1, ck[a]); run2 = np.maximum(run2, ck[a] + a)
        valid = m > a
        p1[a] = np.where(valid, run1, NEG); p2[a] = np.where(valid, run2 - 2*a, NEG)
    regular = (~Jo) & (~Je)
    avec = np.arange(mmax)[:, None]
    widths = np.broadcast_to(wd[None, :], ck.shape)
    K = int(np.floor(2*H/P))
    qs = sorted(set(list(range(0, min(K, mmax - 1) + 1)) + [K]))
    out = {}
    for mode in modes:
        p = p2 if mode == 'five' else np.where(regular[None, :], p1, p2)
        best = None
        for q in qs:
            row = sum(2*H - j*P for j in range(q + 1, K + 1))
            w = p + 2*np.minimum(avec, q)
            sel = (w > 0) if mode != 'hybs' else (p > NEG//2)   # hybs: 符号つき（正の床の得も数える。h 本ちょうど）
            ww = w[sel].astype(float); wi = widths[sel]
            if len(ww):
                o_ = np.argsort(-ww, kind='stable'); ww = ww[o_]; wi = wi[o_]
                cum = np.cumsum(wi); take = np.clip(H - (cum - wi), 0, wi)
                slot = float((ww*take).sum())
            else:
                slot = 0.0
            tot = row + slot
            if best is None or tot < best[0] - 1e-12: best = (tot, q, row, slot)
        out[mode] = best
    if detail:
        return out, dict(rho=rho, wd=wd, m=m, nd=nd, z=z, beta=beta, v0=v0, Jo=Jo, Je=Je, p1=p1, p2=p2, K=K)
    return out

def nodes(pc, edges, per_unit_log=1200):
    """P の節点：帯の境を必ず節点に入れ、各帯の中は幾何（対数等間隔）"""
    nd = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        n = max(8, int(np.ceil(np.log(hi/lo)*per_unit_log)))
        nd.append(np.exp(np.linspace(np.log(lo), np.log(hi), n + 1))[:-1])
    nd.append([edges[-1]])
    return np.concatenate(nd)

def Pend(pc):
    return max(2*pc['H'], pc['hc'] + pc['Rmax'], pc['L']) + 1.0

def _chunk(args):
    cfg, Ps, modes = args
    pc = pre(cfg)
    return [[F_of_P(pc, P, modes)[mo] for mo in modes] for P in Ps]

def integrate(cfg, edges, pool=None, per_unit_log=1200, modes=('five', 'hyb', 'hybs')):
    """帯ごとの ∫F dP/(HL)（中点則）。戻り値: {mode: [帯ごとの (合計, 行の費用の分, スロットの分)]}"""
    pc = pre(cfg)
    nd = nodes(pc, edges, per_unit_log)
    mid = (nd[:-1] + nd[1:])/2; dP = np.diff(nd)
    chunks = np.array_split(np.arange(len(mid)), 64)
    args = [(cfg, mid[c], modes) for c in chunks if len(c)]
    rs = pool.map(_chunk, args) if pool is not None else [_chunk(a) for a in args]
    vals = np.array([v for r in rs for v in r], dtype=float)    # (nP, nmode, 4)
    N = pc['H']*pc['L']
    out = {}
    for i, mo in enumerate(modes):
        bands = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (mid > lo) & (mid < hi)
            bands.append((float((vals[s, i, 0]*dP[s]).sum()/N), float((vals[s, i, 2]*dP[s]).sum()/N), float((vals[s, i, 3]*dP[s]).sum()/N)))
        out[mo] = bands
    return out, mid, vals

def small_band(cfg, M=3000):
    """(0,11/20]：原文 498–520 行・five_paper 373–397 行の形（f, g と Hurwitz）。数値（中点則、部屋の左端の重みは使わない）"""
    import small_band_ref
    return float(small_band_ref.band(cfg, M))

def edges_for(cfg):
    pc = pre(cfg); L = pc['L']
    if L == 46: e = [11/20., 25., 31., 46.]
    else: e = [11/20., L]
    return e + [Pend(pc)]

def C_coarse(cfg, pool=None, per_unit_log=1200, modes=('five', 'hyb', 'hybs')):
    ed = edges_for(cfg)
    bands, mid, vals = integrate(cfg, ed, pool, per_unit_log, modes)
    sm = small_band(cfg)
    r = dict(edges=ed, small=sm, bands=bands, S=pre(cfg)['S'])
    for mo in modes:
        r['C_' + mo] = sm + sum(b[0] for b in bands[mo])
    return r

def F_class(pc, P, detail=False):
    R, al, om, ell, hc, H, Rmax, mmax = pc['R'], pc['al'], pc['om'], pc['ell'], pc['hc'], pc['H'], pc['Rmax'], pc['mmax']
    ends = np.concatenate([R, al, om, [hc]])
    res = np.mod(np.concatenate([ends, -ends]), P)
    res = np.minimum(res, P - res)
    b = np.unique(np.round(np.concatenate([[0.0, P/2.0], res]), 12))
    wd = np.diff(b); keep = wd > 1e-10
    t = ((b[:-1] + b[1:])/2)[keep]; wd = wd[keep]
    fl = np.floor
    m = (t[:, None] < R[None, :]).sum(1)
    M = (fl((R[None, :]-t[:, None])/P) - fl((-R[None, :]-t[:, None])/P)).sum(1).astype(int)
    nd = M - m
    z = (fl((om[None, :]-t[:, None])/P) - fl((al[None, :]-t[:, None])/P)
         + fl((-al[None, :]-t[:, None])/P) - fl((-om[None, :]-t[:, None])/P)).sum(1).astype(int)
    beta = int(fl(2*R/P).sum() - 2*fl(ell/P).sum())
    v0 = z - nd + beta
    Jo = fl((hc + t)/P) > 0; Je = fl((hc - t)/P) != fl((hc + t)/P)
    NEG = -10**6
    ns = len(t)
    ck = np.full((mmax, ns), NEG, dtype=np.int64)
    for kk in range(mmax):
        for e in range(1, mmax - kk + 1):
            ok = m >= kk + e
            o = m - e - kk
            iota = np.where(nd > 0, o, np.minimum(o, z))
            J = Jo if (e % 2 == 1) else Je
            ck[kk] = np.where(ok, np.maximum(ck[kk], -v0 + iota + (e + 4)*J), ck[kk])
    regular = (~Jo) & (~Je)
    Gmax = int(max(M.max(), mmax))
    base = np.full((Gmax, ns), NEG, dtype=np.int64)
    run1 = np.full(ns, NEG, dtype=np.int64); run2 = np.full(ns, NEG, dtype=np.int64)
    for a in range(mmax - 1, -1, -1):
        run1 = np.maximum(run1, ck[a]); run2 = np.maximum(run2, ck[a] + a)
        base[a] = np.where(m > a, np.where(regular & (not pc.get('five_single', False)), run1, run2 - 2*a), NEG)
    gv = np.arange(Gmax)[:, None]
    multi = nd > 0
    V = M + 4 - z - beta
    cls = np.where(gv < M[None, :], V[None, :] - 2*gv, NEG)
    base = np.where(multi[None, :], cls, base)
    widths = np.broadcast_to(wd[None, :], base.shape)
    if pc.get('bags', False):
        m2 = ((P - t)[:, None] < R[None, :]).sum(1)
        b1 = np.where(gv < m[None, :], V[None, :] - 2*gv, NEG); b2 = np.where(gv < m2[None, :], V[None, :] - 2*gv, NEG)
        base = np.concatenate([np.where(multi[None, :], b1, base), np.where(multi[None, :], b2, NEG)], axis=1)
        widths = np.concatenate([widths, widths], axis=1)
    K = int(np.floor(2*H/P))
    if K <= 40: qs = list(range(K + 1))
    else: qs = sorted(set(list(range(31)) + [int(round(x)) for x in np.linspace(30, K, 40)]))
    alive = base > NEG//2
    out = []
    for signed in (False, True):
        best = None
        for q in qs:
            row = sum(2*H - j*P for j in range(q + 1, K + 1))
            w = base + 2*np.minimum(gv, q)
            sel = alive if signed else (alive & (w > 0))
            ww = w[sel].astype(float); wi = widths[sel]
            if len(ww):
                o_ = np.argsort(-ww, kind='stable'); ww = ww[o_]; wi = wi[o_]
                cum = np.cumsum(wi); take = np.clip(H - (cum - wi), 0, wi)
                slot = float((ww*take).sum())
            else:
                slot = 0.0
            tot = row + slot
            if best is None or tot < best[0] - 1e-12: best = (tot, q, row, slot)
        out.append(best)
    if detail:
        return out, dict(t=t, wd=wd, m=m, M=M, z=z, beta=beta, V=V, multi=multi, Jo=Jo, Je=Je, K=K)
    return out

MODES2 = ('cls', 'clss')
def _chunk2(args):
    cfg, Ps = args
    pc = pre(cfg)
    return [F_class(pc, P) for P in Ps]

def integrate2(cfg, edges, pool=None, per_unit_log=1200):
    pc = pre(cfg)
    nd = nodes(pc, edges, per_unit_log)
    mid = (nd[:-1] + nd[1:])/2; dP = np.diff(nd)
    chunks = np.array_split(np.arange(len(mid)), 96)
    args = [(cfg, mid[c]) for c in chunks if len(c)]
    rs = pool.map(_chunk2, args, chunksize=1) if pool is not None else [_chunk2(a) for a in args]
    vals = np.array([v for r in rs for v in r], dtype=float)    # (nP, 2, 4)
    N = pc['H']*pc['L']
    out = {}
    for i, mo in enumerate(MODES2):
        out[mo] = [(float((vals[(mid > lo) & (mid < hi), i, 0]*dP[(mid > lo) & (mid < hi)]).sum()/N),
                    float((vals[(mid > lo) & (mid < hi), i, 2]*dP[(mid > lo) & (mid < hi)]).sum()/N),
                    float((vals[(mid > lo) & (mid < hi), i, 3]*dP[(mid > lo) & (mid < hi)]).sum()/N)) for lo, hi in zip(edges[:-1], edges[1:])]
    return out, mid, vals

def C_coarse2(cfg, pool=None, per_unit_log=1200, edges=None):
    ed = edges or edges_for(cfg)
    bands, mid, vals = integrate2(cfg, ed, pool, per_unit_log)
    sm = small_band(cfg)
    r = dict(edges=ed, small=sm, bands=bands, S=pre(cfg)['S'])
    for mo in MODES2:
        r['C_' + mo] = sm + sum(b[0] for b in bands[mo])
    return r
