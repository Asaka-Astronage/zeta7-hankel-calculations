"""Rebuild the selected polynomials and check irreducibility over Q."""
import csv
import sympy as sp
from reproduce import HERE, inputs, table
from oracle import det_poly, primitive


def main():
    x = sp.Symbol("X")
    tables = {name: table(name) for name in ("single", "blocks", "signed")}
    with (HERE / "factor-cases.csv").open() as stream:
        for case in csv.DictReader(stream):
            name, index = case["table"], int(case["row"])
            row = tables[name][index]
            coefficients, _ = det_poly(int(row["s"]), inputs(name,row))
            integers, _ = primitive(coefficients)
            poly = sp.Poly.from_list(integers[::-1], x, domain=sp.QQ)
            factors = poly.factor_list()[1]
            assert poly.degree() == int(case["degree"])
            assert len(factors) == 1 and factors[0][1] == 1
            print(name, index, poly.degree(), "irreducible", flush=True)


if __name__ == "__main__":
    main()
