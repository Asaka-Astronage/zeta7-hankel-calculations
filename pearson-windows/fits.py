"""Fit the five named endpoint families at seven scales; print leave-one-out ranges."""
import gzip
from pathlib import Path
import sys, json, math
import numpy as np

def fit2(xs, ys, f1, f2):
    A = np.array([[f1(x), f2(x)] for x in xs]); y = np.array(ys)
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    return sol

def report(name, pts, minor):
    pts = sorted(pts, key=lambda r: r['b'])
    if len(pts) < 5:
        print(f"{name}: 点が {len(pts)} 個（5 未満）で当てはめない"); return None
    Ms = [r['b'] for r in pts]; ys = [r[minor]['logQ'] for r in pts]; ds = [r[minor]['deg'] for r in pts]
    out = {}
    for tag, xs, f1, f2 in (('M', Ms, lambda M: M*M, lambda M: M*math.log(M)), ('deg', ds, lambda d: d*d, lambda d: d*math.log(d))):
        if tag == 'deg' and len(set(ds)) < len(ds):
            out[tag] = None; continue
        a, c = fit2(xs, ys, f1, f2)
        loo = []
        for i in range(len(xs)):
            xx = xs[:i] + xs[i + 1:]; yy = ys[:i] + ys[i + 1:]
            loo.append(fit2(xx, yy, f1, f2)[0])
        out[tag] = dict(a=a, c=c, loo_min=min(loo), loo_max=max(loo))
    print(json.dumps(dict(family=name, minor=minor, n=len(pts), Ms=Ms, degs=ds, fit=out)), flush=True)
    return out

if __name__=="__main__":
    data=json.load(gzip.open(Path(__file__).with_name("results.json.gz")))
    for suite in ("k1_h4","k1_h2"):
        rows=data[suite]
        for label in sorted({r["label"] for r in rows}):
            family=[r for r in rows if r["label"]==label]
            for minor in ("lead","trail"):
                report(label,family,minor)
