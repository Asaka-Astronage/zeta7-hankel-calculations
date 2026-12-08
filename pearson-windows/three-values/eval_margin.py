#!/usr/bin/env python3
"""評価器（問い4）：Davidson §2.6 の余裕 P − A（M² の規模）を、端点の比と勾配 η から返す〔数値〕。

使い方：
  python eval_margin.py -            # 標準入力の JSON（1 行 1 配置）
  python eval_margin.py '{"h":4,"k":3,"A1":0.67,"lower":[0.63,0.6,0.57,0.54,0.51,0.48,0.45,0.42],"eta":0.6}'
入力の鍵：h（偶数、既定 4）、k（既定 3）、A1（共通の上端または h+1 個の上端の配列）、lower（下の 2k+2 個の比）、eta（既定 0.6、[0.3, 2.5]）、
  任意：eps（既定 1/2000）、mode（"fast" 既定 | "fine"：中心・節点・y・u を増やした確かめ用）。
条件：0 < A1 < 1、0 ≤ lower ≤ 最小の上端、2C = β/M ≥ 0.1。外れたら {"ok": false, "reason": ...}。
出力：{ok, A, A_coarse, P, P_int, P_pen, margin, C, beta_over_M, eps, knots, centers, ygrid, tau, sec, 秒, ...}
  A は w を固定して 10 倍細かい y の格子と尾（y ≤ 60）で取り直した値（A_coarse は LP の粗い格子の値で楽観の向き）。
  P = P_int − P_pen、P_int = ∫_ε^{u_max} L(u) du（中点則）、P_pen = (2q+h+6)Cε。
"""
import sys, json, time, math
import margin as Mg

FINE_A = dict(n_knots=80, ny=1400, refine=10, cent=dict(n_curve=200, yc_max=1.5, offs=(0.0,), n_real=16))
FINE_P = dict(n1=12000, n2=40000)


def evaluate(cfg):
    t0 = time.time()
    try:
        h = cfg.get("h", 4)
        k = cfg.get("k", 3)
        if type(h) is not int or type(k) is not int:
            raise ValueError("h and k must be integers")
        upper = cfg["A1"]
        A1 = list(map(float, upper)) if isinstance(upper, list) else float(upper)
        lower = [float(x) for x in cfg["lower"]]
        eta = float(cfg.get("eta", 0.6)); eps = float(cfg.get("eps", 1 / 2000))
        if not all(math.isfinite(x) for x in [eta, eps, *lower]):
            raise ValueError("inputs must be finite")
        mode = cfg.get("mode", "fast")
        if mode not in ("fast", "fine"): raise ValueError("mode は fast|fine")
        if not (0.3 <= eta <= 2.5): raise ValueError("η は [0.3, 2.5]")
        if not (0 < eps <= 0.05): raise ValueError("0 < eps ≤ 0.05")
        t, q, al, C = Mg.setup(h, k, A1, lower)
        if 2 * C < 0.1: raise ValueError(f"2C={2*C:.4f} < 0.1")
    except Exception as e:
        return {"ok": False, "reason": f"{type(e).__name__}: {e}", "cfg": cfg}
    try:
        if mode == "fast":
            r = Mg.margin(h, k, A1, lower, eta=eta, eps=eps)
        else:
            r = Mg.margin(h, k, A1, lower, eta=eta, eps=eps, Aopt=FINE_A, Popt=FINE_P)
    except Exception as e:
        return {"ok": False, "reason": f"{type(e).__name__}: {e}", "cfg": cfg}
    r["mode"] = mode
    r["秒"] = r["sec"] = time.time() - t0
    return r


def main():
    if len(sys.argv) > 1 and sys.argv[1] != "-":
        lines = [sys.argv[1]]
    else:
        lines = sys.stdin
    for l in lines:
        l = l.strip()
        if not l: continue
        try:
            cfg = json.loads(l)
        except Exception as e:
            print(json.dumps({"ok": False, "reason": f"JSON: {e}"}, ensure_ascii=False), flush=True); continue
        print(json.dumps(evaluate(cfg), ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
