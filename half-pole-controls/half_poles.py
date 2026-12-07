"""Partial fractions over Q for simple poles t=-(m/2)^2; logarithms are natural."""
from fractions import Fraction as F
from math import comb, log
from pathlib import Path
import sys
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "kilani-two-places"))
from moments import det_poly_uv
from oracle import bernoulli_upto, polymul, primitive


def numerator(indices, multiplicity):
    coefficients = [1]
    for m in indices:
        for _ in range(multiplicity):
            coefficients = polymul(coefficients, [m*m, 4])
    return coefficients


def power_moment(s, e):
    return (-1)**e * bernoulli_upto(2*e+2)[2*e+2] * F(comb(2*e+s, s-1), 2*e+2)


def moment_pairs(s, coefficients, poles, highest):
    """Return the constant and zeta(s) coefficients for the first highest+1 moments."""
    if not poles or any(m < 1 for m in poles) or len(set(poles)) != len(poles):
        raise ValueError("use distinct positive integer pole indices")
    nodes = [-F(m*m, 4) for m in poles]
    denominator = [1]
    for node in nodes:
        denominator = polymul(denominator, [-node, 1])
    polynomial = [F(x) for x in coefficients]
    quotient = [F(0)] * max(0, len(polynomial) - len(nodes))
    for j in reversed(range(len(quotient))):
        quotient[j] = polynomial[j+len(nodes)]
        for i, coeff in enumerate(denominator):
            polynomial[j+i] -= quotient[j]*coeff
    weights = []
    for m,node in zip(poles,nodes):
        residue = sum(c*node**i for i,c in enumerate(coefficients))
        for other in nodes:
            if node != other:
                residue /= node-other
        a = F(m,2)
        if m % 2:
            zeta_scale = 2**s - 1
            shift = 2**s * sum(F(1,r**s) for r in range(1,m,2))
        else:
            zeta_scale = 1
            shift = sum(F(1,r**s) for r in range(1,m//2))
        weights.append((residue, -a**(s-1)*shift-F(1,s-1)-1/(2*a), a**(s-1)*zeta_scale))
    # Multiplication by t sends 1/(t-node) to 1 + node/(t-node).
    result = []
    for k in range(highest+1):
        rational = sum(q*power_moment(s,e) for e,q in enumerate(quotient) if q)
        result.append((rational+sum(w*u for w,u,v in weights), sum(w*v for w,u,v in weights)))
        quotient = [sum(w for w,u,v in weights)] + quotient
        weights = [(node*w,u,v) for node,(w,u,v) in zip(nodes,weights)]
    return result


def primitive_polynomial(s, h, coefficients, poles):
    pairs = moment_pairs(s, coefficients, poles, 2*h-2)
    return primitive(det_poly_uv(pairs, h))[0]


def real_log(s, poly):
    digits = int(log(max(abs(c) for c in poly))/log(10)) + 300
    vals = []
    for precision in (digits, 2*digits):
        with mp.workdps(precision):
            value = mp.polyval(poly[::-1], mp.zeta(s))
            vals.append((int(mp.sign(value)), float(mp.log(abs(value)))))
    assert vals[0][0] == vals[1][0] != 0 and abs(vals[0][1]-vals[1][1]) < 1e-7
    return vals[1][1]
