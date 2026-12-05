from reproduce import table
import numpy as np
from fractions import Fraction as Fr
MODELS = {
    'aK2+cK':          [lambda k: k**2, lambda k: k],
    'aK2+bKlogK':      [lambda k: k**2, lambda k: k*np.log(k)],
    'aK2+d':           [lambda k: k**2, lambda k: k**0],
    'aK2+cK+d':        [lambda k: k**2, lambda k: k, lambda k: k**0],
    'aK2+bKlogK+cK':   [lambda k: k**2, lambda k: k*np.log(k), lambda k: k],
    'aK2+bKlogK+d':    [lambda k: k**2, lambda k: k*np.log(k), lambda k: k**0],
    'aK2+cK^1.5':      [lambda k: k**2, lambda k: k**1.5],
}

def fit(K, y, cols):
    A = np.stack([c(K) for c in cols], 1)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A@coef
    return coef, res

if __name__ == "__main__":
    data = {}
    for r in table("fixed-ratios"):
        order, beta, k, n = (int(r[key]) for key in ("s","beta","K","N"))
        data.setdefault((order,beta,Fr(n,k)),{})[k]=float(r["log_abs_P"])
    for (s, beta, al), d in sorted(data.items()):
        K = np.array(sorted(d), float); y = np.array([d[k] for k in sorted(d)])
        if len(K) < 3: continue
        print(f"== s={s} β={beta} α={al}  K={list(K.astype(int))}")
        print("   log|P|/K^2 = " + ", ".join(f"{k:.0f}:{v/k**2:.4f}" for k, v in zip(K, y)))
        print("   log|P|/h^2 = " + ", ".join(f"{k:.0f}:{v/(k*(1-float(al)))**2:.4f}" for k, v in zip(K, y)))
        print("   log|P|/h   = " + ", ".join(f"{k:.0f}:{v/(k*(1-float(al))):.2f}" for k, v in zip(K, y)))
        aa = []
        for name, cols in MODELS.items():
            if len(cols) >= len(K): continue
            coef, res = fit(K, y, cols)
            # 1点抜き
            loo = []
            for i in range(len(K)):
                m = np.ones(len(K), bool); m[i] = False
                if m.sum() > len(cols): loo.append(fit(K[m], y[m], cols)[0][0])
                elif m.sum() == len(cols): loo.append(fit(K[m], y[m], cols)[0][0])
            aa.append(coef[0])
            A = np.stack([c(K) for c in cols], 1); sda = np.sqrt(np.linalg.inv(A.T@A)[0, 0])
            print(f"   {name:16s} a={coef[0]:+.4f}  sd(a)={sda*20:.3f}（雑音 20 nats のとき）  他の係数={np.round(coef[1:], 3)}  残差rms={np.sqrt(np.mean(res**2)):.2f} nats"
                  f"  1点抜きの a: {np.round(loo, 3)}")
        aa = np.array(aa)
        print(f"   モデル間の a: 最小 {aa.min():+.4f}、最大 {aa.max():+.4f}、中央 {np.median(aa):+.4f}")
