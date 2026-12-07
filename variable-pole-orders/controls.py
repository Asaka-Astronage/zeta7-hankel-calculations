"""Verify the all-quartic controls and repeat the finite Fauzan grid search."""
from argparse import ArgumentParser
import gzip
import json
import math
from evaluate import CONTROLS, HERE, evaluate, poles
from poles import arithmetic


def fauzan_log(h, N, beta):
    seq=arithmetic.fauzan_moments(7, arithmetic.fauzan(h+N,N,beta), 2*h-2)
    sample=arithmetic.det_samples(arithmetic.integer_pair(arithmetic.columns(seq,h,0,h)))
    if not any(sample):
        return math.inf
    poly=arithmetic.primitive(sample)
    return float(arithmetic.real_log(poly)) if poly.degree()==h else math.inf


def check_grid(h):
    if h<=20:
        pairs=[(n,b) for n in range(4) for b in range(2,10)]
    elif h<=27:
        pairs=[(n,b) for n in range(3) for b in range(3,9)]
    else:
        pairs=[(1,5),(1,6),(1,7),(0,6),(2,6)]
    r=CONTROLS[h]
    value=min(fauzan_log(h,n,b) for n,b in pairs)
    assert abs(value-r["logQ"])<1e-7, (h,value,r["logQ"])
    return len(pairs)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--grid",action="store_true",help="also repeat each degree's parameter search")
    opts=parser.parse_args()
    rows=json.load(gzip.open(HERE/"kilani-controls.json.gz"))
    for r in rows:
        n=r["n"]
        o=evaluate(dict(n=n,K=r["K"],rpos=poles.kilani_rpos(n),IR=False,factor=False))
        assert o["degQ"]==r["deg"] and o["v2c"]==r["v2c"] and o["v2Q"]==r["v2Q"]
        for key in ("H","logQ","m2"):
            assert abs(o[key]-r[key])<1e-7
            for f in o["factors"]:
                assert abs(f[key]-r["f"+f["part"]][key])<1e-7
    print(len(rows),"all-quartic controls",flush=True)
    if opts.grid:
        print(sum(check_grid(h) for h in sorted(CONTROLS)),"Fauzan parameter choices")
