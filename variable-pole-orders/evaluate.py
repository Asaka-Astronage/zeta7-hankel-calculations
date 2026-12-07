"""Evaluate one symmetric pole profile supplied as a JSON object on stdin."""
import json
import math
import sys
from pathlib import Path
import poles

HERE = Path(__file__).resolve().parent
CONTROLS = {r["h"]:r for r in json.loads((HERE / "fauzan-controls.json").read_text())}


def evaluate(cfg):
    n, K, z = cfg["n"], cfg["K"], cfg.get("z",6)
    orders = cfg["rpos"]
    if any(type(x) is not int for x in (n,K,z)) or not (1 <= n <= 15 and n%2 and 1 <= K <= 60 and 0 <= z <= 12 and z%2 == 0):
        raise ValueError("require odd n in 1..15, K in 1..60, and even z in 0..12")
    if not isinstance(orders,list) or len(orders)>6*n or any(type(r) is not int or r not in range(5) for r in orders):
        raise ValueError("require at most 6n pole orders, each an integer in 0..4")
    stage = cfg.get("stage",2)
    if type(stage) is not int or stage not in (1,2):
        raise ValueError("stage must be 1 or 2")
    result = poles.stage1(n,K,z,orders,want_IR=cfg.get("IR",True))
    if not result["ok"]:
        return result
    factors = []
    for part in "AB":
        poly = result["_Q"+part]
        if len(poly)==1:
            real = math.log(abs(poly[0]))
        else:
            real = poles.evalreal(poly)[0]
        degree = len(poly)-1
        factor = dict(part=part,deg=degree,H=math.log(sum(map(abs,poly))),logQ=real,minf=-real)
        factor["Sinf"] = factor["H"]-real
        if degree in CONTROLS:
            factor["fz_diff"] = real - CONTROLS[degree]["logQ"]
        if cfg.get("factor",True):
            factor["irreducibility"] = ("constant" if degree==0 else "irreducible" if degree==1 else poles.irreducible_cert(poly)[0])
        if stage==2:
            v, exact = poles.eval2(poly)
            factor.update(v2Q=v,v2exact=exact,S2=v*math.log(2),m2=v*math.log(2)-factor["H"])
        factors.append(factor)
    poly = result["_Q"]
    height = math.log(sum(map(abs,poly)))
    real = poles.evalreal(poly)[0] if len(poly)>1 else math.log(abs(poly[0]))
    assert abs(real-sum(f["logQ"] for f in factors)) < 1e-7
    result.update(H=height,logQ=real,minf=-real,Sinf=height-real,factors=factors,contour_identity_applicable=z>=6)
    if len(poly)-1 in CONTROLS:
        result["fz_diff"] = real-CONTROLS[len(poly)-1]["logQ"]
    if stage==2:
        v = sum(f["v2Q"] for f in factors)
        result.update(v2Q=v,v2exact=all(f["v2exact"] for f in factors),S2=v*math.log(2),m2=v*math.log(2)-height)
        result["twoadic"] = poles.twoadic_breakdown(n,K,z,result["P_tot"],result["v2c"],v)
    if cfg.get("return_Q"):
        result["Q_hex"] = [hex(c) for c in poly]
    return {k:v for k,v in result.items() if not k.startswith(("_","t_"))}


if __name__=="__main__":
    try:
        print(json.dumps(evaluate(json.load(sys.stdin)),ensure_ascii=False,allow_nan=False))
    except (KeyError,TypeError,ValueError) as exc:
        print(json.dumps(dict(ok=False,reason="invalid",error=str(exc))))
        sys.exit(1)
