import numpy as np, time
from scipy.optimize import minimize, linprog
import afield as af

def solve_weights(cfg, upts, circ, w0=None, maxiter=300, verbose=False):
    """min_w  max_k [Phi(u_k) + 2 rho (G w)_k] - rho w^T E w,  w>=0, sum w=1  （SLSQP）"""
    rho = af.rho_of(cfg)
    ph = af.Phi(upts, cfg)
    G = af.Umat(upts*upts, circ)
    E = af.Emat(circ)
    m = circ.shape[0]
    if w0 is None: w0 = np.full(m, 1.0/m)
    w0 = np.maximum(w0, 0); w0 = w0/w0.sum()
    t0 = float(np.max(ph + 2*rho*(G @ w0)))
    x0 = np.concatenate([w0, [t0]])
    Jc = np.hstack([-2*rho*G, np.ones((len(ph), 1))])
    cons = [dict(type='ineq', fun=lambda x: x[-1] - ph - 2*rho*(G @ x[:-1]), jac=lambda x: Jc),
            dict(type='eq', fun=lambda x: np.array([x[:-1].sum()-1.0]),
                 jac=lambda x: np.concatenate([np.ones(m), [0.0]])[None, :])]
    obj = lambda x: x[-1] - rho*(x[:-1] @ E @ x[:-1])
    grad = lambda x: np.concatenate([-2*rho*(E @ x[:-1]), [1.0]])
    res = minimize(obj, x0, jac=grad, constraints=cons, bounds=[(0, None)]*m+[(None, None)],
                   method='SLSQP', options=dict(maxiter=maxiter, ftol=1e-10))
    w = np.maximum(res.x[:-1], 0); w = w/w.sum()
    val = float(np.max(ph + 2*rho*(G @ w)) - rho*(w @ E @ w))
    if verbose: print("  SLSQP: it=%d status=%d val(sup-rho I)=%.6f" % (res.nit, res.status, val))
    return w, val

def solve_weights_cp(cfg, upts, circ, w0=None, iters=400, tol=2e-5, verbose=False):
    """同じ問題を Kelley の切除平面（LP, HiGHS）で解く。下界つき（固定した円と標本点の問題に対する）。"""
    rho = af.rho_of(cfg)
    ph = af.Phi(upts, cfg); G = af.Umat(upts*upts, circ); E = af.Emat(circ)
    m = circ.shape[0]; K = len(ph)
    if w0 is None: w0 = np.full(m, 1.0/m)
    w = np.maximum(w0, 0); w = w/w.sum()
    A1 = np.hstack([2*rho*G, -np.ones((K, 1)), np.zeros((K, 1))]); b1 = -ph
    cuts_A = []; cuts_b = []
    best = np.inf; bestw = w; lb = -np.inf
    for it in range(iters):
        q = -rho*(w @ E @ w); gq = -2*rho*(E @ w)
        val = float(np.max(ph + 2*rho*(G @ w)) + q)
        if val < best: best, bestw = val, w.copy()
        cuts_A.append(np.concatenate([gq, [0.0, -1.0]])); cuts_b.append(-(q - gq @ w))
        A = np.vstack([A1, np.array(cuts_A)]); b = np.concatenate([b1, cuts_b])
        r = linprog(np.concatenate([np.zeros(m), [1.0, 1.0]]), A_ub=A, b_ub=b,
                    A_eq=np.concatenate([np.ones(m), [0, 0]])[None, :], b_eq=[1.0],
                    bounds=[(0, None)]*m+[(None, None), (-50, None)], method='highs')
        if r.status != 0: break
        lb = r.fun; wn = r.x[:m]
        if best - lb < tol: break
        w = 0.5*bestw + 0.5*wn
    if verbose: print("  CP: it=%d best=%.6f lb=%.6f gap=%.2e" % (it+1, best, lb, best-lb))
    return bestw, best, lb

def total(cfg, val):
    return af.lam_const(cfg) + af.Bfac(cfg) + val

def chain_circles(knots, r0=0.008, ymax_u=1.6, dense=400):
    """折れ線 Γ（上半分）の像 w=u^2 に沿って、半径 r0 の互いに接する円を並べる。
    Im w < r0 の所は中心を実軸に落とす。戻り値 (m,4)（重みは 0）。"""
    k = np.asarray(knots, dtype=complex)
    pts = []
    t = np.linspace(0, 1, dense, endpoint=False)
    for a, b in zip(k[:-1], k[1:]):
        pts.append(a + (b-a)*t)
    u = np.concatenate(pts + [k[-1:]])
    u = u[u.imag <= ymax_u]
    w = u*u
    s = np.concatenate([[0], np.cumsum(np.abs(np.diff(w)))])
    n = max(2, int(s[-1]/(2*r0)))
    sc = (np.arange(n)+0.5)*(s[-1]/n)
    wc = np.interp(sc, s, w.real) + 1j*np.interp(sc, s, w.imag)
    r = s[-1]/n/2
    im = np.where(wc.imag < r, 0.0, wc.imag)
    return np.column_stack([wc.real, im, np.full(n, r), np.zeros(n)])

def make_knots(x0, xs, ys):
    return np.concatenate([[x0+0j], np.asarray(xs) + 1j*np.asarray(ys)])

def V_curve(cfg, knots, r0=0.008, per_edge=31, w0=None, dense_eval=801, ymax_u=1.6, ray_to=40.0):
    """路を固定：円の鎖→重みの凸最適化→密な標本で体の sup。A（数値）と円を返す。"""
    circ = chain_circles(knots, r0=r0, ymax_u=ymax_u)
    u = af.polyline(knots, per_edge=per_edge, ray_to=12.0, ray_pts=40)
    w, val = solve_weights(cfg, u, circ, w0=w0)
    circ[:, 3] = w
    A, info = af.A_field(cfg, knots, circ, per_edge=dense_eval, ray_to=ray_to)
    return A, circ, info
