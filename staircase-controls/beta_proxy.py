import numpy as np, configs
def proxy(cfg, P0, M=200000):
    L = cfg['L']
    P = P0 + (np.arange(M)+0.5)*(L-P0)/M
    b = sum(np.floor((L-2*d)/P) for d in cfg['poles']) - 2*sum(np.floor((b_-a_)/P) for a_, b_ in cfg['zeros'])
    return float(np.maximum(b, 0).sum()*(L-P0)/M/L), float(b.sum()*(L-P0)/M/L)
for name, cfg in configs.CONFIGS.items():
    print("%-9s" % name, " ".join("P0=%-5s pos=%.3f signed=%.3f |" % ((P0,)+proxy(cfg, P0)) for P0 in (0.55, 5, 10, 16, 25)))
