"""Rebuild the recorded additive frontier and measure selected products as polynomials."""
import gzip
import json
import math
import re
from functools import cache
from flint import fmpz_poly
from evaluate import HERE, CONTROLS, poles
from poles import arithmetic


def pareto(rows):
    best = -math.inf
    result = []
    for row in sorted(set(rows),key=lambda x:(-x[0],-x[1])):
        if row[1]>best:
            result.append(row)
            best=row[1]
    return result


def frontiers():
    generators = json.load(gzip.open(HERE/"frontier-generators.json.gz"))
    by_degree = {d:pareto((r["minf"],r["m2"],r["name"]) for r in generators if r["d"]==d)
                 for d in range(1,41)}
    levels = {0:[(0,0,"")]}
    for d in range(1,41):
        candidates = [(a+c,b+e,(name+" × "+expr).strip(" ×"))
                      for j in range(1,d+1) for a,b,name in by_degree[j]
                      for c,e,expr in levels[d-j]]
        levels[d]=pareto(candidates)
    return levels


@cache
def piece(name):
    match = re.fullmatch(r"Kil([AB]) n=(\d+)(?: K=\d+)? d=(\d+)",name)
    if match:
        part,n,d=match.groups()
        return arithmetic.comp_poly(dict(family="K",degree=d,n=n,shift=int(part=="B")))
    match = re.fullmatch(r"Kil n=(\d+) K=(\d+) d=(\d+)",name)
    if match:
        n,K,d=map(int,match.groups())
        return fmpz_poly(poles.stage1(n,K,6,poles.kilani_rpos(n),want_IR=False)["_Q"])
    if name.startswith("P0 d="):
        return arithmetic.comp_poly(dict(family="P",degree=int(name.split("=")[1]),shift=0,n=0,kernel="P0"))
    if name.startswith("Fz h="):
        h=int(name.split("=")[1])
        r=CONTROLS[h]
        seq=arithmetic.fauzan_moments(7,arithmetic.fauzan(h+r["N"],r["N"],r["beta"]),2*h-2)
        return arithmetic.primitive(arithmetic.det_samples(arithmetic.integer_pair(arithmetic.columns(seq,h,0,h))))
    raise ValueError(name)


@cache
def measure(names):
    poly=fmpz_poly([1])
    for name in names:
        poly *= piece(name)
    height=math.log(int(sum(map(abs,poly))))
    v,exact=poles.eval2([int(c) for c in poly])
    assert exact
    return -float(arithmetic.real_log(poly)),v*math.log(2)-height


def check():
    profiles=json.load(gzip.open(HERE/"profiles.json.gz"))
    expected={(r["n"],r["K"],r["label"],r["part"]):r
              for r in json.loads((HERE/"product-comparisons.json").read_text())}
    levels=frontiers()
    outside=set()
    decisions=tests=0
    for r in profiles:
        for f in r["factors"]:
            x,y=f["minf"],f["m2"]
            level=levels[f["deg"]]
            depth,expr=max((min(a-x,b-y),name) for a,b,name in level)
            if depth>=0:
                a,b=measure(tuple(sorted(expr.split(" × "))))
                assert min(a-x,b-y) >= -1e-7
                decisions+=1
                continue
            key=(r["n"],r["K"],r["label"],f["part"])
            best=-math.inf
            for a,b,name in level:
                if a>=x:
                    u,v=measure(tuple(sorted(name.split(" × "))))
                    best=max(best,min(u-x,v-y))
                    tests+=1
            assert key in expected and abs(best-expected[key]["depth_true"])<1e-6,(key,best)
            outside.add(key)
    assert outside==set(expected)
    for h,r in CONTROLS.items():
        a,b=measure((f"Fz h={h}",))
        assert abs(a-r["minf"])<1e-7 and abs(b-r["m2"])<1e-7,h
    print(decisions,"dominated occurrences;",len(outside),"outside tested frontier;",tests,"product comparisons;",len(CONTROLS),"Fauzan controls.")


if __name__=="__main__":
    check()
