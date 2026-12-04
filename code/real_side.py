#!/usr/bin/env python3
"""Fauzan の実数側 U（Lemma 6.1、(6.1)-(6.4)、付録 A）を再現し、平衡測度で最良の値を測る。
実行は numpy・scipy のある環境で:  python3 real_side.py [beta ...]

実数側の K^2 の係数は  U = lambda*M0 - I(rho) + C*  （(6.4)、M0 = sup_{t>=0} 2U^rho - V）。
外場 (6.1)・(A.5) は分子のべき beta にだけ依り、s（ゼータの引数）には依らない:
  V(t) = log(1+t) - beta*alpha*log(t+alpha^2) - 2 + 2beta*alpha + 2sqrt(t)(pi + atan(1/sqrt t) - beta*atan(alpha/sqrt t))
  C*   = -2lambda + 2beta*alpha*lambda(1-log alpha) + 3lambda^2 - 2lambda^2 log(2lambda)   （(6.3) の 12 = 2beta）
最良の比較測度は重み V・質量 lambda の平衡測度で、そのときの値 lambda*F - I(rho*) = max_rho [I(rho) - ∫V drho]
は log Delta_K(zeta)/K^2 の真の漸近（の K^2 log K を除いた部分）。どの rho でも U(rho) >= C* + max J。
ここでは密度を区分定数で離散化して max J の下からの近似（J(rho_h)）と、同じ rho_h の U(rho_h)（上からの界）を出す。
"""
import sys, math
from decimal import Decimal as D, getcontext
import numpy as np
from scipy.optimize import minimize
getcontext().prec = 50

AL = 3/40; LAM = 37/40

def V(t, beta, al=AL):
    t = np.asarray(t, float); st = np.sqrt(t)
    with np.errstate(divide='ignore', invalid='ignore'):
        a1 = np.where(st > 0, np.arctan(1/np.where(st > 0, st, 1)), math.pi/2)
        a2 = np.where(st > 0, np.arctan(al/np.where(st > 0, st, 1)), math.pi/2)
    return np.log1p(t) - beta*al*np.log(t + al*al) - 2 + 2*beta*al + 2*st*(math.pi + a1 - beta*a2)

def Cstar(beta, al=AL, lam=LAM):
    al, lam = D(str(al)) if not isinstance(al, D) else al, D(str(lam)) if not isinstance(lam, D) else lam
    return -2*lam + 2*beta*al*lam*(1 - al.ln()) + 3*lam*lam - 2*lam*lam*(2*lam).ln()

# ---- Fauzan の16本の逆正弦測度（表1、1209-1249 行）----
T1 = [(3906748086,8992695531,10515596180),(2312248264,15340997855,29471737793),(1402286665,25730180724,42934365099),
      (881725356,41909578246,58204231966),(578197906,65851089563,69037621310),(396324613,99481037884,78873099189),
      (283911191,144325727458,84856120711),(212206188,201105762729,88396082127),(165097686,269345996903,88303382125),
      (133347132,347089554156,85472321255),(111522114,430806704415,78899184238),(96349355,515561896511,70353471918),
      (85815639,595448778546,58838976615),(78667711,664241383483,44421321106),(74129565,716160577112,30462865791),
      (71741310,746637295669,5959622577)]

def fauzan_rho():
    E = D(10)**12
    a = [D(x)/E for x, _, _ in T1]; b = [D(y)/E for _, y, _ in T1]; c = [D(z)/E for _, _, z in T1]
    S = D(0); I = D(0)
    for j in range(16):
        S1 = S + c[j]; I += (S1*S1 - S*S)*((b[j] - a[j])/4).ln(); S = S1
    return a, b, c, S, I

def U_arcsine(t, a, b):
    t = np.asarray(t, float); m = (a + b)/2; r = (b - a)/2
    out = np.full(t.shape, math.log(r/2))
    o = (t < a) | (t > b)
    tt = t[o]; out[o] = np.log((np.abs(tt - m) + np.sqrt((tt - a)*(tt - b)))/2)
    return out

def fauzan_report(beta=6):
    a, b, c, S, I = fauzan_rho()
    Cs = Cstar(beta)
    t = np.concatenate([np.linspace(0, 2, 400001), np.linspace(2, 50, 20001)])
    U = sum(float(c[j])*U_arcsine(t, float(a[j]), float(b[j])) for j in range(16))
    g = 2*U - V(t, beta)
    M0 = g.max(); tm = t[g.argmax()]
    lam = D(37)/D(40)
    print(f"[Fauzan の rho, beta={beta}] 質量 {S}（37/40={S == lam}）")
    print(f"  I(rho) (A.2) = {I:.13f}   原文 (A.10): -2.126593445148 < I < -2.126593445147")
    print(f"  C*(beta={beta}) = {Cs:.13f}   原文 (A.10)（beta=6）: 2.653035990340 < C* < 2.653035990341")
    print(f"  max_t (2U^rho - V) を格子で = {M0:.6f}（t={tm:.4f}）  原文 M0 = -1329/200 = -6.645")
    Ufz = float(lam)*(-1329/200) - float(I) + float(Cs)
    Ugrid = float(lam)*M0 - float(I) + float(Cs)
    print(f"  lambda*M0 - I + C* = {Ufz:.10f}（M0=-1329/200）、格子の max で {Ugrid:.6f}。原文 U = -1.3669955645… < -2733991/2000000")
    return Ufz, Ugrid

# ---- 平衡測度（区分定数密度）----
def Gf(w):
    w = np.abs(w)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(w > 0, w*w*np.log(np.where(w > 0, w, 1))/2 - 0.75*w*w, 0.0)
def Hf(w):
    aw = np.abs(w)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(aw > 0, w*np.log(np.where(aw > 0, aw, 1)) - w, 0.0)

def equilibrium(beta, L=1.2, n=300, lam=LAM, al=AL, verbose=True):
    k = np.arange(n + 1); x = L*(k/n)**2            # 0 の近くを細かく（硬い端）
    A, B = x[:-1], x[1:]; w = B - A
    # 区間どうしの ∫∫ log|t-u| dt du（幅で割って「単位質量あたり」に）
    Ai, Bi, Aj, Bj = A[:, None], B[:, None], A[None, :], B[None, :]
    K = (Gf(Bi - Aj) + Gf(Ai - Bj) - Gf(Bi - Bj) - Gf(Ai - Aj)) / (w[:, None]*w[None, :])
    # ∫ V（区間ごとの平均、Simpson 16 分割）
    s = np.linspace(0, 1, 33)
    Vm = np.array([np.trapezoid(V(A[i] + s*w[i], beta, al), s) for i in range(n)])   # 12/05 修正：al を渡す（以前は既定の 3/40 のまま）
    def negJ(m): return -(m @ K @ m) + Vm @ m
    def grad(m): return -2*(K @ m) + Vm
    m0 = np.full(n, lam/n)
    res = minimize(negJ, m0, jac=grad, method='SLSQP', bounds=[(0, None)]*n,
                   constraints=[{'type': 'eq', 'fun': lambda m: m.sum() - lam, 'jac': lambda m: np.ones(n)}],
                   options={'maxiter': 2000, 'ftol': 1e-14})
    m = res.x; J = -res.fun
    I = m @ K @ m
    # 上からの界：この rho_h（区分定数密度）の sup_t 2U - V（t>=0、密な格子）
    t = np.concatenate([np.linspace(0, L, 60001), np.linspace(L, 40, 20001)])
    Ut = sum(m[i]/w[i]*(Hf(t - A[i]) - Hf(t - B[i])) for i in range(n))
    g = 2*Ut - V(t, beta, al); M0 = g.max()
    Cs = float(Cstar(beta, al, lam))   # 12/05 修正：al・lam を渡す
    lo = Cs + J; hi = Cs + lam*M0 - I
    supp = x[np.argmax(np.cumsum(m) > lam*(1 - 1e-6))]
    if verbose:
        print(f"[平衡測度 beta={beta}] 収束={res.success} n={n} 台の右端≈{supp:.4f}")
        print(f"  C* = {Cs:.6f}、max J の下からの近似 {J:.6f}、U の範囲 {lo:.5f} <= U_opt <= {hi:.5f}")
    return lo, hi, J, Cs

if __name__ == "__main__":
    betas = [int(b) for b in sys.argv[1:]] or [6, 8]
    fauzan_report(6)
    for b in betas:
        equilibrium(b)
