"""Print the audited factorization and rounding controls. All logarithms are natural."""
import argparse
from pathlib import Path
import sys
from math import floor, ceil
import sympy
from oracle import det_poly, fauzan, measure, primitive

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from hankel_beta import determinant_coefficients


def factor_controls():
    x = sympy.Symbol("x")
    for s, k, n, beta in ((7,12,1,8), (5,12,1,6), (7,16,2,8), (5,16,2,6),
                          (7,20,2,8), (5,20,2,6), (7,24,2,6)):
        blocks = [(fauzan(k, n, beta), k - n)]
        coefficients, _ = det_poly(s, blocks)
        assert coefficients == determinant_coefficients(s, k, n, beta)
        integers, _ = primitive(coefficients)
        polynomial = sympy.Poly.from_list(list(reversed(integers)), gens=x, domain=sympy.ZZ)
        unit, factors = polynomial.factor_list()
        assert abs(unit) == 1 and len(factors) == 1
        factor, multiplicity = factors[0]
        assert multiplicity == 1 and polynomial == unit * factor
        result = measure(s, blocks)
        assert result["precision_ok"]
        print(f"s={s} K={k} N={n} beta={beta} degree={factor.degree()} "
              f"multiplicity={multiplicity} log|P|={result['logP']:.6f}")


def rounding_controls():
    for k in (20, 24, 28, 32, 36):
        for n in sorted({floor(k / 10), ceil(k / 10)}):
            r = measure(7, [(fauzan(k, n, 6), k - n)])
            assert r["precision_ok"]
            print(f"K={k} N={n} h={r['h']} degree={r['deg']} sign={r['sign']} "
                  f"log|P|={r['logP']:.6f} per_K2={r['logP']/k**2:.6f} "
                  f"per_h={r['logP']/r['h']:.6f} per_h2={r['logP']/r['h']**2:.6f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", choices=("factor", "rounding"))
    args = parser.parse_args()
    if args.table == "factor":
        factor_controls()
    else:
        rounding_controls()
