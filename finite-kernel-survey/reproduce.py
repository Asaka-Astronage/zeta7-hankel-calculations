"""Summarize all endpoints or recompute selected determinants from their inputs."""
import argparse
import csv
import gzip
import json
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import sympy
from block_recipes import configs, three_shift, realize, terms_of
from oracle import Kernel, measure, polymul, fauzan, det_poly, primitive

HERE = Path(__file__).resolve().parent


def table(name):
    with gzip.open(HERE / (name + ".csv.gz"), "rt", newline="") as f:
        return list(csv.DictReader(f))


@dataclass
class RationalKernel:
    A: list
    poles: list

    def __post_init__(self):
        self.B = [1]
        for j in self.poles:
            self.B = polymul(self.B, [j*j, 1])


def common_denominator(block):
    terms = terms_of(block)
    poles = sorted({j for _, kernel in terms for j in kernel.poles})
    numerator = []
    for weight, kernel in terms:
        coeffs = kernel.A
        for j in sorted(set(poles) - set(kernel.poles)):
            coeffs = polymul(coeffs, [j*j, 1])
        numerator.extend([0] * max(0, len(coeffs) - len(numerator)))
        for i, value in enumerate(coeffs):
            numerator[i] += weight * value
    return RationalKernel(numerator, poles)


@lru_cache(None)
def recipes(family, h):
    if family in ("NKmod3s","NVthirds"):
        return three_shift(h)
    return configs(family, h)


def inputs(kind, row):
    h, s = int(row["h"]), int(row["s"])
    if kind == "fixed-ratios":
        return [(fauzan(int(row["K"]), int(row["N"]), int(row["beta"])), h)]
    if kind == "blocks":
        item = recipes(row["family"], h)[int(row["recipe"])]
        return [(common_denominator(k), width) for k, width in realize(item["blocks"], s)]
    poles = json.loads(row["poles"])
    if kind == "single":
        return [(Kernel(json.loads(row["zeros"]), poles, int(row["power"])), h)]
    return [(RationalKernel(json.loads(row["numerator"]), poles), h)]


@lru_cache(None)
def changes_sign(numerator):
    # Remove the root at zero before using Sturm's count on the positive half-line.
    x = sympy.Symbol("x")
    p = sympy.Poly.from_list(list(reversed(json.loads(numerator))), gens=x)
    for f, multiplicity in p.sqf_list()[1]:
        if multiplicity % 2:
            if f.eval(0) == 0:
                f = f.exquo(sympy.Poly(x, x))
            if f.degree() >= 1 and f.count_roots(0, sympy.oo):
                return True
    return False


def value(row):
    return float(row["log_abs_P"])


def summary():
    for kind in ("single", "blocks", "signed"):
        rows = [r for r in table(kind) if r["s"] == "7"]
        signed_count = 0
        total = 0
        for h in (16,20,24,28,32):
            at = [r for r in rows if int(r["h"]) == h and r["log_abs_P"]]
            if kind == "blocks":
                base = [r for r in at if r["family"] == "FZ"]
                keyed = {(r["family"],r["recipe"]):r for r in at if int(r["D"])>h}
                tested = list(keyed.values())
            else:
                base = [r for r in at if r["sample"] == "base"]
                if kind == "single":
                    tested = [r for r in at if r["sample"] in ("fam","near") and int(r["degree"])==h]
                else:
                    full = [r for r in at if r["sample"] in ("scan","scan28","scanN2")
                            and int(r["degree"])==h and int(r["effective_poles"])>=h]
                    tested = [r for r in full if changes_sign(r["numerator"])]
                    signed_count += len(tested)
                    total += len(full)
            if base and tested:
                best = min(tested, key=value)
                baseline = min(map(value, base))
                print(kind,h,len(tested),f"baseline={baseline:.4f}",
                      f"best={value(best):.4f}",f"gap={value(best)-baseline:.4f}",flush=True)
        if kind == "signed":
            assert (total,signed_count)==(12944,6285)
            print("sign changes among full-degree main measurements",signed_count,total)
    fixed = [r for r in table("fixed-ratios") if r["s"]=="7" and Fraction(int(r["N"]),int(r["K"])) in
             {Fraction(1,5),Fraction(1,6),Fraction(1,8),Fraction(1,10)}]
    vals=[value(r)/int(r["K"])**2 for r in fixed]
    assert len(fixed)==27
    print("fixed ratios",len(fixed),f"{min(vals):.4f}",f"{max(vals):.4f}")


def check(kind, row):
    blocks = inputs(kind, row)
    result = measure(int(row["s"]), blocks)
    assert result["deg"] == int(row["degree"])
    if result["zero"]:
        assert not row["log_abs_P"]
        return
    assert result["precision_ok"] and result["sign"] == int(row["sign"])
    assert math.isclose(result["logP"],value(row),rel_tol=1e-9,abs_tol=1e-7)
    if kind == "fixed-ratios":
        c,_=det_poly(int(row["s"]), blocks)
        assert primitive(c)[1]==Fraction(int(row["content_num"]),int(row["content_den"]))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table",choices=["summary","single","blocks","signed","fixed-ratios"])
    parser.add_argument("rows",nargs="*",type=int,help="zero-based data rows")
    parser.add_argument("--all",action="store_true",help="rebuild every row in one table")
    args=parser.parse_args()
    if args.table=="summary":
        summary()
    else:
        rows=table(args.table)
        for i in (range(len(rows)) if args.all else args.rows or [0]):
            check(args.table,rows[i])
            print(args.table,i,"OK",flush=True)
