import sympy as sp
e=sp.symbols('e'); pi=sp.pi
c=-pi*sp.tan(pi*e)
s=sp.series(sp.diff(c,e,4),e,0,5).removeO()
print("c'''' =",sp.expand(s))
f=1/e**4-sp.Rational(17,6)*pi**2/e**2
print("相殺の例の留数 =",sp.simplify(sp.residue(f*sp.diff(c,e,4),e,0)))
print("1/e^4 の留数 =",sp.residue(sp.diff(c,e,4)/e**4,e,0),"  1/e^2 の留数 =",sp.residue(sp.diff(c,e,4)/e**2,e,0))
assert sp.expand(s) == -16*pi**6*e - sp.Rational(136,3)*pi**8*e**3
assert sp.residue(f*sp.diff(c,e,4),e,0) == 0
