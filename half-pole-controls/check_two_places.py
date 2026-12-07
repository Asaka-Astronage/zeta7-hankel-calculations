"""Check six pole evaluations, fifteen rational-kernel moments and two determinant valuations."""
from fractions import Fraction as F
import json
from math import gcd, log
import mpmath as mp
from half_poles import ROOT, moment_pairs, numerator, polymul, power_moment, primitive_polynomial, real_log
from moments import volk
from oracle import det_poly, fauzan, primitive

BITS = 300
ORDER = 190


def valuation(value):
    if not value:
        return float("inf")
    def vp(n):
        return (n & -n).bit_length()-1
    value = F(value)
    return vp(value.numerator)-vp(value.denominator)


def zeta_approximation():
    # The Mahler moment is int (t+1/2)^-6 dt = 768*zeta_2(7) in this normalization.
    residue, exponent = volk(6, 420)
    zeta = F(residue, 768 * 2**exponent)
    saved = json.loads((ROOT/"kilani-two-places"/"integral-residue.json").read_text())
    stored = F(int(saved["S"]), 768 * 2**saved["E"])
    assert valuation(zeta) == -2 and valuation(zeta-stored) >= 400
    return zeta, stored


def series_sum(coefficients, poles, powers):
    # Divide the input by the polynomial denominator at t=0, coefficient by coefficient.
    denominator = [1]
    for m in poles:
        denominator = polymul(denominator, [F(m*m,4),1])
    series = []
    for e in range(ORDER+1):
        rhs = coefficients[e] if e < len(coefficients) else 0
        rhs -= sum(denominator[j]*series[e-j] for j in range(1,min(e,len(poles))+1))
        series.append(rhs/denominator[0])
    # For each e beyond the cutoff, v2(c_e)>=2(e-deg(A)+number_of_poles).
    # The Bernoulli moment has v2 >= -1-floor(log2(2e+2)).
    e = ORDER+1
    assert 2*(e-(len(coefficients)-1)+len(poles))-(2*e+2).bit_length() >= BITS
    return sum(v*w for v,w in zip(series,powers))


def main():
    zeta, stored = zeta_approximation()
    x2 = F(128,127)*zeta
    powers = [power_moment(7,e) for e in range(ORDER+1)]
    for m in (1,3,5,7,9,15):
        rational = -2*m**6*sum(F(1,r**7) for r in range(1,m,2))-F(1,6)-F(1,m)
        direct = series_sum([1],[m],powers)
        assert valuation(direct-rational-2*m**6*zeta) >= BITS
        with mp.workdps(75):
            a = mp.mpf(m)/2
            exact_real = a**6*mp.zeta(7,a)-mp.mpf(1)/6-1/(2*a)
            paired_real = mp.mpf(rational.numerator)/rational.denominator + 2*m**6*mp.mpf(127)/128*mp.zeta(7)
            assert abs(exact_real-paired_real) < mp.mpf("1e-60")
    for coefficients,poles in (([1],[1,3,5,7]),(numerator([1],2),[3,5,7,9]),([1],list(range(1,16,2)))):
        for k,(u,v) in enumerate(moment_pairs(7,coefficients,poles,4)):
            direct = series_sum([0]*k+coefficients,poles,powers)
            assert valuation(direct-u-v*x2) >= BITS
    print("Six real and 2-adic pole checks; fifteen kernel moments agree modulo 2^300.")
    q8 = primitive(det_poly(7, [(fauzan(8,0,3),8)])[0])[0]
    q16 = primitive(det_poly(7, [(fauzan(17,1,6),16)])[0])[0]
    square = polymul(q8,q8)
    assert len(square) == len(q16) == 17 and gcd(*square) == 1
    square_log, single_log = real_log(7,square), real_log(7,q16)
    assert abs(square_log-61.30127788) < 1e-7 and abs(single_log-172.72725993) < 1e-7
    print(f"Degree-sixteen Fauzan controls: square={square_log:.8f}, single={single_log:.8f}")
    modulus = 2**1600
    x = F(128,127)*stored
    arg = x.numerator*pow(x.denominator,-1,modulus) % modulus
    for h,expected in ((8,191),(16,806)):
        poly = primitive_polynomial(7,h,[1],list(range(1,2*h,2)))
        residue = 0
        for c in reversed(poly):
            residue = (residue*arg+c) % modulus
        v = valuation(residue)
        assert v==expected
        H = log(sum(abs(c) for c in poly))
        print(f"h={h} v2(Q)={v} H={H:.8f} real log|Q|={real_log(7,poly):.8f} 2-adic margin={v*log(2)-H:.8f}")
        if h==8:
            square = polymul(poly,poly)
            print(f"square: real log|Q^2|={real_log(7,square):.8f} 2-adic margin={2*v*log(2)-log(sum(abs(c) for c in square)):.8f}")


if __name__ == "__main__":
    main()
