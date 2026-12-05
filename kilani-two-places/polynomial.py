"""Print the exact primitive polynomial and rational content, low degree first."""
import argparse
from fractions import Fraction
import json
import sys
from moments import moments_lemma, det_poly_uv, primitive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("K", type=int)
    parser.add_argument("--block", choices=["full", "A", "B"], default="full")
    parser.add_argument("--variable", choices=["X", "Y"], default="X")
    args = parser.parse_args()
    n, k = args.n, args.K
    if n < 1 or n % 2 != 1 or not 1 <= k <= 3*n + 1:
        parser.error("require positive odd n and 1 <= K <= 3n+1")
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    scale = Fraction(127, 128) if args.variable == "X" else Fraction(1)
    moments = [(b, scale*a) for b, a in moments_lemma(n, 2*k-2, "pow6")]
    if args.block == "A":
        moments = moments[::2]
        k = (k+1)//2
    elif args.block == "B":
        moments = moments[2::2]
        k = k//2
    coefficients = det_poly_uv(moments, k) if k else [Fraction(1)]
    integer_part, g, denominator = primitive(coefficients)
    print(json.dumps({"content": str(Fraction(g, denominator)), "coefficients": [str(c) for c in integer_part]}))


if __name__ == "__main__":
    main()
