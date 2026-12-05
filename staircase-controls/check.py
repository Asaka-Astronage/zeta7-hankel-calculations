"""Compare archived endpoints or regenerate the sampled analytic and arithmetic terms."""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
import opt
from crude_c import C_coarse2

here = Path(__file__).resolve().parent
profiles = json.loads((here / "profiles.json").read_text())
with (here / "staircases.csv").open() as stream:
    rows = {r["name"]: r for r in csv.DictReader(stream)}


def score(name, cost, analytic):
    return float(rows[name][cost]) + float(rows[name][analytic])


def report():
    with (here / "pairs.csv").open() as stream:
        pairs = list(csv.DictReader(stream))
    assert len(pairs) == 17
    for pair in pairs:
        a, b = (profiles[pair[k]]["cfg"] for k in ("ten", "eight"))
        assert len(a["poles"]) == 10 and len(b["poles"]) == 8
        assert a["zeros"] == b["zeros"] and a["U"] == b["U"]
        assert rows[pair["ten"]]["S"] == rows[pair["eight"]]["S"]
    for cost in ("C_unsigned","C_signed"):
        for analytic in ("A","A_extrap"):
            gaps = [score(r["eight"],cost,analytic)-score(r["ten"],cost,analytic) for r in pairs]
            eight = [name for name,r in rows.items() if int(r["poles"]) == 8]
            offsets = [score(n,cost,analytic)-score("G46",cost,analytic) for n in eight]
            print(cost,analytic,len(pairs),min(gaps),max(gaps),len(eight),min(offsets))
            assert min(gaps) > 0.3


def replay_initial(case):
    with (here / "initial.csv").open() as stream:
        selected = [row for row in csv.DictReader(stream) if row["case"] == case]
    if not selected:
        raise ValueError(f"Unknown initial case {case}")
    for row in selected:
        cfg = {key: float(row[key]) for key in ("L", "H", "U")}
        cfg.update({key: json.loads(row[key]) for key in ("poles","zeros")})
        if row["x0"]:
            cfg["x0"] = float(row["x0"])
        knots = np.array([complex(*xy) for xy in json.loads(row["knots"])])
        radius = float(row["radius"])
        measured, _, _ = opt.V_curve(cfg, knots, r0=radius,
            per_edge=max(31, int(0.25/radius)), ymax_u=1.0)
        assert math.isclose(measured,float(row["sampled_A"]),abs_tol=1e-5), (case, measured)
        print(case,radius,measured)


def replay(name, analytic, arithmetic, calibration):
    profile = profiles[name]
    if analytic:
        knots = np.array([complex(*xy) for xy in profile["knots"]])
        for radius, reference in profile["A"].items():
            radius = float(radius)
            estimate, _, _ = opt.V_curve(profile["cfg"],knots,r0=radius,
                per_edge=max(31,int(0.25/radius)),ymax_u=1.0)
            assert math.isclose(estimate,reference,abs_tol=1e-5), (estimate, reference)
            print(name,radius,estimate)
    if calibration:
        reference = json.loads((here / "calibration.json").read_text())[name]
        result = C_coarse2(profile["cfg"], None, 4800)
        for key in ("small", "C_cls", "C_clss"):
            assert math.isclose(result[key], reference[key], abs_tol=1e-7)
        for mode in ("cls", "clss"):
            assert np.allclose(result["bands"][mode], reference["bands"][mode], atol=1e-7)
        print(name, "4800", result["C_cls"], result["C_clss"])
    if arithmetic:
        result = C_coarse2(profile["cfg"],None,1200)
        for field, col in (("C_cls","C_unsigned"),("C_clss","C_signed")):
            assert math.isclose(result[field],float(rows[name][col]),abs_tol=1e-7)
            print(name,col,result[field])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names",nargs="*",choices=None)
    parser.add_argument("--analytic",action="store_true")
    parser.add_argument("--arithmetic",action="store_true")
    parser.add_argument("--calibration", action="store_true", help="check 4800-density controls for G46 or B40a")
    parser.add_argument("--initial", metavar="CASE", help="replay a contour from the first survey")
    args = parser.parse_args()
    report()
    if args.initial:
        replay_initial(args.initial)
    if args.analytic or args.arithmetic or args.calibration:
        for name in args.names or ["G46"]:
            replay(name,args.analytic,args.arithmetic,args.calibration)
