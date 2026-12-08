"""Evaluate a leading, trailing or pivot minor; input is one JSON object per line."""
import sys, json, math, time
import pearson as D
from pathlib import Path
from fractions import Fraction

controls=Path(__file__).resolve().parents[1]/"variable-pole-orders"/"fauzan-controls.json"
FZ={r["h"]:r["logQ"] for r in json.loads(controls.read_text())}

def evaluate(cfg):
    t0 = time.time()
    try:
        h,b=cfg['h'],cfg['b']
        if type(h) is not int or type(b) is not int: raise ValueError('integer h and b required')
        if 'a' in cfg:
            a = cfg['a']
            if not isinstance(a,list) or any(type(x) is not int for x in a): raise ValueError('integer endpoint list required')
        elif 'ratios' in cfg: a = [math.floor(Fraction(str(r))*b + Fraction(1,2)) for r in cfg['ratios']]
        else: return dict(ok=False, error="a か ratios が要る")
    except Exception as e:
        return dict(ok=False, error=f"入力の形: {e}")
    err = D.check_range(h, b, a)
    if err: return dict(ok=False, error=err, h=h, b=b, a=a)
    if len(a) != h + 5: return dict(ok=False, error=f"k=1 でない（len(a)={len(a)}、h+5={h+5} が要る）", h=h, b=b, a=a)
    P = D.params(h, b, a)
    Kmax=cfg.get('Kmax',40)
    if type(Kmax) is not int or Kmax<1: return dict(ok=False,error='Kmax must be a positive integer')
    if P['K'] < 1: return dict(ok=False, error=f"K={P['K']}<1", h=h, b=b, a=a)
    if P['K'] > Kmax: return dict(ok=False, error=f"K={P['K']}>Kmax={Kmax}", h=h, b=b, a=a)
    which = cfg.get('minor', 'lead')
    if which not in ('lead', 'trail', 'pivot'): return dict(ok=False, error="minor は lead|trail|pivot")
    try:
        hp = D.hankel_parts(h, b, a, 2*P['N'] - 2)
        if hp['impure']: return dict(ok=False, error=f"純粋でない（{len(hp['impure'])} 個の B_ℓ）")
        GU, GVs, ds = D.mats(hp, 'E')
        N, K, kap = P['N'], P['K'], P['kappa']
        if which == 'lead': I = J = list(range(K))
        elif which == 'trail': I = J = list(range(kap, N))
        else:
            ps = D.pivot_sets(GU, GVs, K)
            if ps is None: return dict(ok=False, error="X0=7/3 で階数 < K")
            I, J = ps
        Pd = D.minor_poly(GU, GVs, I, J)
        if not Pd: return dict(ok=False, error=f"小行列式 {which} が恒等的に 0")
        c, Pp = D.prim(Pd)
        deg = max(kk[0] for kk in Pp)
        lq, ok = D.eval_log(Pp, [h + 3])
        lNn = D.log_norm_Nn(h, b, a)
        lds = sum(D.logd(i) for i in I) + sum(D.logd(j) for j in J)
        lc_raw = lds - K*math.log(hp['L']) + math.log(abs(c))
        lc = lc_raw + K*lNn
        out = dict(ok=True, h=h, b=b, a=a, beta=P['beta'], N=N, K=K, kappa=kap, minor=which, I=I, J=J,
                   rank_B3=D.rank_int(GVs[0]), deg=deg, degQ_over_K=deg/K, H=math.log(sum(abs(v) for v in Pp.values())),
                   logQ=lq, prec_ok=ok, logQ_M2=lq/b**2, logQ_deg2=(lq/deg**2 if deg else None),
                   logcontent_221=lc, logcontent_raw=lc_raw, logDelta_221=lc + lq, logDelta_221_M2=(lc + lq)/b**2)
        if h == 4 and deg in FZ:
            out['fz'] = FZ[deg]; out['fz_diff'] = lq - FZ[deg]
            out['score'] = out['fz_diff']/(deg*math.log(deg)) if deg >= 8 else None
        else:
            out['fz'] = out['fz_diff'] = out['score'] = None
        out['sec'] = round(time.time() - t0, 3)
        return out
    except Exception as e:
        return dict(ok=False, error=f"{type(e).__name__}: {e}")

if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else sys.stdin.read()
    lines = [l for l in src.strip().splitlines() if l.strip()]
    for l in lines:
        try: cfg = json.loads(l)
        except Exception as e:
            print(json.dumps(dict(ok=False, error=f"JSON: {e}"))); continue
        print(json.dumps(evaluate(cfg), ensure_ascii=False), flush=True)
