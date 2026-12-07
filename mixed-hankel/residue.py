"""Compute 4*zeta_2(7) modulo 2**bits by Volkenborn integration on residue classes."""
from math import comb
from flint import fmpq, fmpz


def four_zeta(bits, split=5):
    # Write t = r + 2^split u. The j-th term of the inner integral has
    # valuation >= (split+1)*j - 1. The outside division costs split bits.
    count = 1 << split
    precision = bits + split + 1
    modulus = fmpz(2)**precision
    terms = (precision + split) // (split + 1)
    coefficients = []
    for j in range(terms):
        b = 2 * fmpq.bernoulli(j)
        coefficients.append((-1)**j * comb(j+5,5) * b.p * pow(b.q,-1,modulus) % modulus)
    total = fmpz(0)
    for r in range(count):
        inverse = pow(fmpz(1+2*r), -1, modulus)
        step = 2*count*inverse % modulus
        acc = fmpz(0)
        for c in reversed(coefficients):
            acc = (acc*step+c) % modulus
        total = (total + pow(inverse,6,modulus)*acc) % modulus
    assert total % (2*count) == 0
    return int(total // (2*count) * pow(fmpz(3), -1, 1 << bits) % (1 << bits))


if __name__ == "__main__":
    from pathlib import Path
    import argparse, json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=17200)
    args = parser.parse_args()
    assert args.bits >= 1
    result = four_zeta(args.bits)
    parent = Path(__file__).resolve().parents[1] / "kilani-two-places"
    data = json.loads((parent / "integral-residue.json").read_text())
    old = int(data["S"]) >> (data["E"]+6)
    modulus = 1 << min(args.bits, data["B"]+64-data["E"]-6)
    assert (3*result-old) % modulus == 0
    print(hex(result))
