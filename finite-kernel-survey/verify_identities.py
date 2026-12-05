"""Check the annihilator expansion and Christoffel identity with exact moments."""
from itertools import combinations
from math import prod
import sympy as sp

t, X = sp.symbols("t X")


def coefficients(poly, dimension):
    poly = sp.Poly(poly, t)
    return sp.Matrix([poly.nth(i) for i in range(dimension)])


def expansion(h, codim):
    d = h + codim
    points = [-i*i for i in range(1, d+1)]
    evaluation = sp.Matrix([[a**k for k in range(d)] for a in points])
    annihilator = sp.Matrix([[a**i for a in points] for i in range(codim)])
    null = sp.Matrix.hstack(*annihilator.nullspace())
    complement = annihilator.T
    basis = null.row_join(complement)
    assert basis.det() and (annihilator * complement).det()
    # A symbolic first moment makes this a polynomial identity test.
    moments = [sp.factorial(k+1) + (X if k == 0 else 0) for k in range(d+h)]
    matrix = sp.Matrix(h, d, lambda i,j: moments[i+j])
    lhs = (matrix * null).det()
    dual = annihilator * evaluation.inv()
    total = 0
    for subset in combinations(range(d), codim):
        a = [points[i] for i in subset]
        g = prod(t-x for x in a)
        columns = sp.Matrix.hstack(*(coefficients(g*t**i, d) for i in range(h)))
        vand = prod(right-left for i,left in enumerate(a) for right in a[i+1:])
        total += dual[:,subset].det() * vand * (matrix * columns).det()
    expected = (-1)**(h*codim) * total * basis.det() / (annihilator * complement).det()
    assert sp.expand(lhs - expected) == 0


def christoffel(h):
    moments = [sp.factorial(k) for k in range(2*h+1)]
    hankel = sp.Matrix(h, h, lambda i,j: moments[i+j])
    rhs = sp.Matrix([moments[h+i] for i in range(h)])
    coeff = -hankel.inv()*rhs
    orthogonal = t**h + sum(coeff[i]*t**i for i in range(h))
    transformed = sp.Matrix(h,h,lambda i,j: moments[i+j+1] - t*moments[i+j])
    assert sp.expand(transformed.det() - (-1)**h*hankel.det()*orthogonal) == 0


if __name__ == "__main__":
    for codim in (1,2,3):
        expansion(3, codim)
    for size in (1,2,3,4):
        christoffel(size)
    print("Annihilator identities at codimensions 1–3 and Christoffel identities at sizes 1–4 agree.")
