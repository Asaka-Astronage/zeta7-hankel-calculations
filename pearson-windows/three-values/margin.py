"""Davidson arXiv:2612.06858 §2.6 の物差しを数値の関数にする：余裕 P − A（M² の規模）〔数値〕。

A（(2.24)–(2.27)）：節点 s ごとに、中心 ξ_ℓ の上の確率ベクトル w を選び
    max_y [ G(y) − 2πy + s Σ_ℓ w_ℓ K_ℓ(y) ]
を最小化する（行列ゲームの LP。自前の表形式の単体法＋y の切除平面）。
w を固定して 10 倍細かい y の格子と尾の格子（y ≤ Y_tail）で max を取り直した値を V(s) にする（監査 D1・D2）。
A = Σ 台形(V; 節点) − 2C² log(2C) + 3C²。A_coarse は粗い格子の LP の値（楽観の向き）。

P（(2.28)–(2.32)）：u = p/M、v = c/M の連続の極限。各 u で v ∈ (0, u/2) は O(q) 個の区間で一定なので
区間の長さの和で ∫ dv を正確に出す。価格 T は整数（F(T) は凹）で三分探索。
P = ∫_ε^{u_max} L(u) du − (2q+h+6)Cε。u は [ε, u0] で対数の等間隔、[u0, u_max] で等間隔の中点則。

主張の種類はすべて〔数値〕（証明書ではない）。
"""
import numpy as np, math, time

TWO_PI = 2 * math.pi


# ---------------------------------------------------------------- 入力
def setup(h, k, A1, lower):
    h = int(h); k = int(k)
    if h < 2 or h % 2: raise ValueError("h は 2 以上の偶数")
    if k < 1: raise ValueError("k ≥ 1")
    lower = sorted((float(x) for x in lower), reverse=True)
    if len(lower) != 2 * k + 2: raise ValueError(f"lower は 2k+2={2*k+2} 個")
    t = h + 1
    q = t + 2 * k + 2
    top = [float(A1)] * t if np.ndim(A1) == 0 else sorted(map(float, A1), reverse=True)
    if len(top) != t or not all(0 < x < 1 for x in top):
        raise ValueError("Supply h+1 upper endpoints strictly between 0 and 1")
    if any(not (0 <= x <= top[-1]) for x in lower):
        raise ValueError("Every lower endpoint must lie between zero and the smallest upper endpoint")
    al = np.array(top + lower, float)
    C = (al.sum() - t) / 2.0
    if not (C > 0): raise ValueError("β ≤ 0（C ≤ 0）")
    return t, q, al, C


# ---------------------------------------------------------------- A 側
def _flog(x):
    x = np.asarray(x, float)
    return np.where(x > 0, x * np.log(np.where(x > 0, x, 1.0)) - x, 0.0)


def _prim(U, y):
    """∫ log|U + i y| dU の原始関数（y=0 で連続）。"""
    U = np.asarray(U, float); y = np.asarray(y, float)
    r2 = U * U + y * y
    lg = np.log(np.where(r2 > 0, r2, 1.0))
    ys = np.where(y > 0, y, 1.0)
    at = np.where(y > 0, y * np.arctan(U / ys), 0.0)
    return 0.5 * U * lg - U + at


def G_of_y(y, eta, t, al):
    lo = al[t:]
    S = float(_flog(2 * lo).sum() - 2 * _flog(1 - al[:t]).sum())
    base = 1 + eta * y
    I = lambda a: _prim(base + a, y) - _prim(base - a, y)
    G = S + t * I(1.0)
    for a in al:
        G = G - I(a)
    return G, S


def Zy(y, eta):
    return (1 + (eta + 1j) * y) ** 2


def Kmat(y, eta, xi, tau):
    Z = Zy(y, eta)
    d1 = np.abs(Z[:, None] - xi[None, :]); d2 = np.abs(Z[:, None] - np.conj(xi)[None, :])
    return np.log(np.maximum(d1, tau)) + np.log(np.maximum(d2, tau))


def centers(eta, n_curve=100, yc_max=1.5, offs=(0.0,), n_real=8):
    """中心の配置：Γ = {Z_y : 0 ≤ y ≤ yc_max} の上（y = yc_max·x^1.3、x 等間隔で原点の近くを詰める）と、
    その法線方向に off·max(|Z'_y|,1)·(yc_max/n_curve) ずらした点（既定は ずらし 0 のみ）、実軸の [0.6, 1.0] の n_real 点（Z_0 = 1 の近く）。
    既定（100+8 = 108 個、yc_max=1.5）は t_cent2.log の比較で選んだ（中心を増やしても A は 0.01 以内）。"""
    ys = yc_max * np.linspace(0, 1, n_curve) ** 1.3
    Z = Zy(ys, eta)
    dZ = 2 * (1 + (eta + 1j) * ys) * (eta + 1j)
    nrm = 1j * dZ / np.abs(dZ)
    pts = []
    for o in offs:
        pts.append(Z + o * nrm * np.maximum(np.abs(dZ), 1.0) * (yc_max / n_curve))
    xi = np.concatenate(pts)
    if n_real:
        xi = np.concatenate([xi, np.linspace(0.6, 1.0, n_real) + 0j])
    return xi


def simplex_max_ones(B, maxit=5000):
    """max 1ᵀx  s.t. B x ≤ 1, x ≥ 0（B > 0）。表形式の単体法（Dantzig、右辺を少し揺らして退化を避ける）。"""
    m, n = B.shape
    T = np.zeros((m + 1, n + m + 1))
    T[:m, :n] = B
    T[:m, n:n + m] = np.eye(m)
    T[:m, -1] = 1.0 + 1e-10 * np.arange(m) / max(m, 1)
    T[m, :n] = -1.0
    basis = np.arange(n, n + m)
    for it in range(maxit):
        col = int(np.argmin(T[m, :-1]))
        if T[m, col] >= -1e-11:
            break
        cv = T[:m, col]
        pos = cv > 1e-12
        if not pos.any():
            raise RuntimeError("非有界")
        rat = np.full(m, np.inf); rat[pos] = T[:m, -1][pos] / cv[pos]
        row = int(np.argmin(rat))
        T[row] /= T[row, col]
        f = T[:, col].copy(); f[row] = 0.0
        T -= np.outer(f, T[row])
        basis[row] = col
    x = np.zeros(n)
    sel = basis < n
    x[basis[sel]] = T[:m, -1][sel]
    return x, T[m, -1]


def solve_knot(a, K, s, act0, tol=1e-9, max_rounds=60, add=12):
    """min_w max_y a_y + s (K w)_y を、y の部分集合 act の LP と切除平面で解く。返す：w、粗い格子での値、act。"""
    ny, L = K.shape
    if s <= 0:
        w = np.full(L, 1.0 / L)
        return w, float(a.max()), act0
    act = np.array(sorted(set(act0)), int)
    for rnd in range(max_rounds):
        B = a[act, None] + s * K[act]
        c = 1.0 - B.min()
        x, obj = simplex_max_ones(B + c)
        w = x / x.sum()
        vact = 1.0 / x.sum() - c
        f = a + s * (K @ w)
        fmax = float(f.max())
        if fmax <= vact + tol:
            break
        # 局所最大のうち vact を越えるものを足す
        lm = np.where((f >= np.roll(f, 1)) & (f >= np.roll(f, -1)) & (f > vact + tol))[0]
        if len(lm) == 0:
            lm = np.array([int(np.argmax(f))])
        lm = lm[np.argsort(-f[lm])][:add]
        new = np.setdiff1d(lm, act)
        if len(new) == 0:
            break
        act = np.union1d(act, new)
    # 活きている行だけ残す（次の節点の温め直し）
    f = a + s * (K @ w)
    keep = act[f[act] >= fmax - 0.5]
    return w, fmax, keep


def A_eval(h, k, A1, lower, eta=0.6, tau=0.02, n_knots=40, ny=700, ymax=7.0, refine=10,
           ytail=60.0, ntail=2000, cent=None, return_detail=False):
    t, q, al, C = setup(h, k, A1, lower)
    if not (0.3 <= eta <= 2.5): raise ValueError("η は [0.3, 2.5]")
    y = np.linspace(0, ymax, ny)
    G, S = G_of_y(y, eta, t, al); a = G - TWO_PI * y
    xi = centers(eta, **(cent or {}))
    K = Kmat(y, eta, xi, tau)
    # 取り直し用の細かい格子（D1）と尾（D2）
    yf = np.linspace(0, ymax, (ny - 1) * refine + 1)
    Gf, _ = G_of_y(yf, eta, t, al); af = Gf - TWO_PI * yf; Kf = Kmat(yf, eta, xi, tau)
    yt = np.linspace(ymax, ytail, ntail)
    Gt, _ = G_of_y(yt, eta, t, al); at = Gt - TWO_PI * yt; Kt = Kmat(yt, eta, xi, tau)
    knots = np.concatenate([[0.0], C * (2 * np.arange(n_knots) + 1) / (2 * n_knots), [C]])
    Vc = np.zeros(len(knots)); V = np.zeros(len(knots)); tailgap = np.inf; tail_dec = True
    # 初めの活きた集合：a の局所最大と端
    act = list(np.where((a >= np.roll(a, 1)) & (a >= np.roll(a, -1)))[0]) + [0, ny - 1, int(np.argmax(a))]
    W = []
    for j, s in enumerate(knots):
        w, vc, act = solve_knot(a, K, s, act)
        if s > 0 and len(act) < 3:
            act = np.union1d(act, np.argsort(-(a + s * (K @ w)))[:5])
        Vc[j] = vc
        ff = af + s * (Kf @ w); ft = at + s * (Kt @ w)
        V[j] = max(float(ff.max()), float(ft.max()))
        tailgap = min(tailgap, V[j] - float(ft.max()))
        tail_dec = tail_dec and bool(ft[-1] < ft[-50])
        W.append(w)
    extra = -2 * C * C * math.log(2 * C) + 3 * C * C
    A = float(np.trapezoid(V, knots) + extra)
    Ac = float(np.trapezoid(Vc, knots) + extra)
    out = dict(A=A, A_coarse=Ac, C=C, S=S, V0=float(V[0]), extra=extra, knots=len(knots), centers=len(xi),
               ygrid=[0.0, ymax, ny, (ny - 1) * refine + 1], ytail=[ymax, ytail, ntail], tau=tau,
               tail_gap=float(tailgap), tail_decreasing=tail_dec)
    if return_detail:
        out.update(knot_s=knots, V=V, Vc=Vc, W=np.array(W), xi=xi)
    return out


# ---------------------------------------------------------------- P 側
def _L_of_u(u, t, q, al, C):
    """u（配列）ごとの L(u)。戻り値：L、最適の T、F の最大。"""
    n = len(u)
    a1 = al[0]; lo = al[t:]; astar = lo.max()
    U = u[:, None]
    D = np.unique(np.concatenate([al, [1.0]]))
    r = np.mod(D[None, :], U)
    bp = np.minimum(r, U - r)
    bp = np.clip(bp, 0.0, U / 2)
    bp = np.sort(np.concatenate([np.zeros((n, 1)), bp, U / 2], axis=1), axis=1)
    wv = np.diff(bp, axis=1)                    # 区間の長さ（v の単位）
    v = (bp[:, 1:] + bp[:, :-1]) / 2
    cnt = lambda a: np.floor((a + v) / U) + np.floor((a - v) / U) + 1.0
    c1 = cnt(1.0)
    vals, mult = np.unique(al, return_counts=True)
    csum = np.zeros_like(v)
    for a, m in zip(vals, mult):
        csum += m * cnt(a)
    vlo, mlo = np.unique(lo, return_counts=True)
    b = np.zeros_like(v)
    for a, m in zip(vlo, mlo):
        b += m * cnt(a)
    nu = np.floor(2 * lo[None, :] / U).sum(1) - 2 * np.floor((1 - al[:t])[None, :] / U).sum(1)
    lam = nu[:, None] + t * c1 - csum
    Up = np.floor((astar + v) / U); Um = np.floor((astar - v) / U)
    good = (a1 + v + Um * U < U) & (a1 - v + Up * U < U)
    single = good & (Up + Um <= 0)
    lamp = np.where(good, lam, lam - t)
    nuv = np.broadcast_to(nu[:, None], v.shape)
    cross = nuv - lam
    wv = np.where(b > 0, wv, 0.0)

    def F(T):
        Tm = T[:, None].astype(float)
        vert = (Tm - lamp) / 2
        best = np.zeros_like(v)
        for m in (b, np.floor(vert), np.floor(vert) + 1, cross):
            m = np.clip(m, 0, b)
            val = Tm * m - (m * m + lamp * m)
            val = np.where(single, np.minimum(val, (Tm - nuv) * m), val)
            best = np.maximum(best, val)
        return T * C - (wv * best).sum(1)

    big = np.where(b > 0, np.maximum(lamp + 2 * b, np.where(single, nuv, -np.inf)), -np.inf)
    lo_T = np.floor(np.min(np.where(b > 0, lamp, np.inf), axis=1)) - 2
    lo_T = np.where(np.isfinite(lo_T), lo_T, 0).astype(np.int64)
    hi_T = (np.ceil(np.max(big, axis=1)) + 2)
    hi_T = np.where(np.isfinite(hi_T), hi_T, 0).astype(np.int64)
    lo_T = np.minimum(lo_T, 0); hi_T = np.maximum(hi_T, lo_T + 2)
    for _ in range(200):
        act = hi_T - lo_T > 2
        if not act.any(): break
        m1 = lo_T + (hi_T - lo_T) // 3; m2 = hi_T - (hi_T - lo_T) // 3
        f1 = F(m1); f2 = F(m2)
        lt = f1 < f2; gt = f1 > f2; eq = ~(lt | gt)
        lo_T = np.where(act & lt, m1 + 1, np.where(act & eq, m1, lo_T))
        hi_T = np.where(act & gt, m2 - 1, np.where(act & eq, m2, hi_T))
        # 等しいとき m1==lo かつ m2==hi なら縮まないので、両端を詰める
        stuck = act & eq & (m1 == lo_T) & (m2 == hi_T)
        if stuck.any():
            fl = F(lo_T); fh = F(hi_T)
            lo_T = np.where(stuck & (fl <= fh), lo_T + 1, lo_T)
            hi_T = np.where(stuck & (fl > fh), hi_T - 1, hi_T)
    cand = np.stack([F(lo_T + d) for d in (0, 1, 2)], 1)
    i = np.argmax(cand, 1)
    Fmax = cand[np.arange(n), i]; Topt = lo_T + i
    j0 = np.floor(2 * C / u)
    fact = 2 * C * j0 - u * j0 * (j0 + 1) / 2
    return Fmax - fact, Topt, Fmax


def u_grid(eps, umax, n1=3000, n2=6000, u0=0.1):
    e1 = np.geomspace(eps, u0, n1 + 1)
    e2 = np.linspace(u0, umax, n2 + 1)
    edges = np.concatenate([e1, e2[1:]])
    return (edges[1:] + edges[:-1]) / 2, np.diff(edges)


def P_eval(h, k, A1, lower, eps=1/2000, n1=4000, n2=8000, u0=0.1, chunk=4000, return_detail=False):
    t, q, al, C = setup(h, k, A1, lower)
    umax = max(2 * C, 2.0) + 0.05
    mids, du = u_grid(eps, umax, n1, n2, u0)
    Ls = np.concatenate([_L_of_u(mids[i:i + chunk], t, q, al, C)[0] for i in range(0, len(mids), chunk)])
    integ = float(np.sum(Ls * du))
    pen = (2 * q + h + 6) * C * eps
    ut = np.linspace(umax, 3 * umax, 200)
    Lt = _L_of_u(ut, t, q, al, C)[0]
    out = dict(P=integ - pen, P_int=integ, P_pen=pen, eps=eps, ugrid=[eps, u0, umax, n1, n2],
               L_beyond_max_abs=float(np.abs(Lt).max()), L_min=float(Ls.min()), L_max=float(Ls.max()))
    if return_detail:
        out.update(u=mids, du=du, L=Ls)
    return out


# ---------------------------------------------------------------- 余裕
def margin(h, k, A1, lower, eta=0.6, eps=1/2000, Aopt=None, Popt=None):
    t0 = time.time()
    Ar = A_eval(h, k, A1, lower, eta=eta, **(Aopt or {}))
    t1 = time.time()
    Pr = P_eval(h, k, A1, lower, eps=eps, **(Popt or {}))
    t2 = time.time()
    t, q, al, C = setup(h, k, A1, lower)
    return dict(ok=True, h=h, k=k, A1=A1, lower=sorted(lower, reverse=True), eta=eta,
                A=Ar["A"], A_coarse=Ar["A_coarse"], P=Pr["P"], P_int=Pr["P_int"], P_pen=Pr["P_pen"],
                margin=Pr["P"] - Ar["A"], C=C, beta_over_M=2 * C, eps=eps, knots=Ar["knots"], centers=Ar["centers"],
                ygrid=Ar["ygrid"], tau=Ar["tau"], ytail=Ar["ytail"], tail_gap=Ar["tail_gap"],
                tail_decreasing=Ar["tail_decreasing"], ugrid=Pr["ugrid"], L_beyond_max_abs=Pr["L_beyond_max_abs"],
                V0=Ar["V0"], secA=t1 - t0, secP=t2 - t1, sec=t2 - t0)


PAPER = {
    "s33": dict(h=2, k=2, A1=0.67, lower=[.63, .60, .56, .52, .49, .45], eps=1/500,
                A=-479614583225774315472478503 / 128000000000000000000000000, P=-356563923 / 100000000, gap=0.18134),
    "s4": dict(h=4, k=4, A1=0.67, lower=[.63, .60, .58, .57, .54, .52, .49, .47, .44, .42], eps=1/2000,
               A=-577853339 / 50000000, P=-288 / 25, gap=0.03706678),
    "s5": dict(h=6, k=7, A1=0.67, lower=[.63, .61, .60, .58, .58, .57, .55, .54, .52, .51, .49, .48, .46, .45, .43, .42],
               eps=1/500, A=-21258342209004040687510465543 / 512000000000000000000000000,
               P=-330598496543 / 8100000000, gap=0.70557),
}
