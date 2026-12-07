"""Reconstruct primitive polynomials, certify real intervals and check strict dominance."""
import argparse
import csv
import gzip
from fractions import Fraction
from functools import cache
from math import factorial, lcm, prod
from pathlib import Path
import re
import sys

from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_poly, fmpz, fmpz_mat, nmod_poly
from sympy import primerange

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0,str(ROOT / "half-pole-controls"))
from half_poles import moment_pairs, numerator
from moments import moments_lemma
from oracle import fauzan, moments as fauzan_moments
from residue import four_zeta


def interpolate(values):
    """Newton's forward formula at 0,...,d."""
    out = fmpq_poly([])
    basis = fmpq_poly([1])
    for i in range(len(values)):
        out += basis * fmpq(values[0], factorial(i))
        values = [b-a for a,b in zip(values,values[1:])]
        basis *= fmpq_poly([-i,1])
    return out


@cache
def pkernel(h, name, n=0):
    count = h
    start, step = 1, 2
    coeff = [1]
    if name == "NODES":
        count = (3*n+1)//2
    elif name in ("S1","Z1","Z1b2","H3"):
        start = 3
    elif name in ("E1","E2","E4"):
        count += int(name[1:])
    elif name in ("M1","M3"):
        start, step = int(name[1]), 4
    elif name.startswith("対照"):
        start, step = (2,2) if name.endswith("H1e") else (1,1)
    if name.startswith("Ksh"):
        j,b = map(int,re.findall(r"\d+",name))
        coeff = numerator(range(2,2*j+1,2),b)
    elif name in ("Z1","Z1b2","H3","K1","K2","K1b6","K3b6"):
        indices, power = {"Z1":([1],1),"Z1b2":([1],2),"H3":([2],1),
                          "K1":([2],1),"K2":([2,4],1),"K1b6":([2],6),
                          "K3b6":([2,4,6],6)}[name]
        coeff = numerator(indices,power)
    elif name in ("T1","T2"):
        coeff = [0]*int(name[1])+[1]
    poles = range(start,start+count*step,step)
    return [((-1)**j*u,(-1)**j*v)
            for j,(u,v) in enumerate(moment_pairs(7,coeff,list(poles),2*h-1))]


@cache
def kkernel(n):
    terms = moments_lemma(n,6*n)
    assert all(term == (0,0) for term in terms[1::2])
    return [(u,Fraction(127,128)*v) for u,v in terms[::2]]


def columns(seq, h, shift, count):
    return [seq[j+shift:j+shift+h] for j in range(count)]


def integer_pair(cols, other=None):
    """Use a common per-column denominator for both pencils and all samples."""
    by_column = []
    for j,col in enumerate(cols):
        extra = other[j] if other else [(0,0)]*len(col)
        den = lcm(*(c.denominator for pair in col+extra for c in pair))
        by_column.append([tuple(fmpz(int(a*den)) for a in (*pair,*b))
                          for pair,b in zip(col,extra)])
    return by_column


def det_samples(cols, lam=0):
    # The transpose has the same determinant.
    return [fmpz_mat([[u+x*v+lam*(b+x*c) for u,v,b,c in col] for col in cols]).det()
            for x in range(len(cols)+1)]


def primitive(values):
    poly = interpolate(values).numer()
    poly = poly // poly.content()
    return poly if poly.leading_coefficient() > 0 else -poly


@cache
def pencil(n,h,s,k):
    p = columns(pkernel(h,k,n),h,s,h)
    q = columns(kkernel(n),h,s,h)
    mat = integer_pair(p,q)
    sampled = [det_samples(mat,t) for t in range(h+1)]
    # Each entry is an integer polynomial in lambda (determinant of an integer pencil).
    result = [interpolate(list(v)) for v in zip(*sampled)]
    assert all(r.denom()==1 for r in result)
    return [list(r.numer()) for r in result]


def mixed_poly(row):
    h,n,s = (int(row[k]) for k in ("h","n","shift"))
    kern = row["kernel"]
    if row["type"]=="sum":
        lam = Fraction(row["parameter"])
        factors = [fmpz(lam.numerator)**i * fmpz(lam.denominator)**(h-i) for i in range(h+1)]
        return primitive([sum(a*b for a,b in zip(co,factors)) for co in pencil(n,h,s,kern)])
    j = int(row["parameter"])
    cols = columns(pkernel(h,kern,n),h,s,j) + columns(kkernel(n),h,s,h-j)
    return primitive(det_samples(integer_pair(cols)))


def comp_poly(row):
    h,s,n = (int(row[k]) for k in ("degree","shift","n"))
    seq = kkernel(n) if row["family"]=="K" else pkernel(h,row["kernel"])
    return primitive(det_samples(integer_pair(columns(seq,h,s,h))))


@cache
def zeta7(bits):
    with ctx.workprec(bits):
        return arb(7).zeta()


def real_log(poly):
    bits = max(256,max(int(c).bit_length() for c in poly)+256)
    while True:
        with ctx.workprec(bits):
            y = abs(arb_poly(list(poly))(zeta7(bits))).log()
            if y.is_finite() and y.rad()<arb("1e-12"):
                return y
        bits *= 2


def irreducible(poly):
    d=poly.degree()
    possible=set(range(d+1))
    for p in primerange(3,2000):
        if poly[d]%p==0:
            continue
        f=nmod_poly([int(c%p) for c in poly],p)
        degrees={0}
        for g,e in f.factor()[1]:
            for _ in range(e):
                degrees |= {v+g.degree() for v in degrees}
        possible &= degrees
        if possible == {0,d}:
            return
    raise ValueError("no modular irreducibility certificate")


def validate(poly,row,degree,x2,modulus):
    assert poly.degree()==degree
    irreducible(poly)
    norm = sum(map(abs,poly))
    height, real = arb(norm).log(), real_log(poly)
    assert abs(real-arb(row["log_abs_real"]))<arb("1e-6")
    assert abs(height-arb(row["log_norm"]))<arb("1e-6")
    if not row["valuation"]:
        return None
    residue = 0
    for c in reversed(list(poly)):
        residue = (residue*x2+c)%modulus
    assert residue
    v = (int(residue)&-int(residue)).bit_length()-1
    assert v==int(row["valuation"])
    return -real, v*arb(2).log()-height


def check_contents():
    small = list(primerange(2,20000))
    with (HERE/"kernel-contents.csv").open() as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        h=int(row["degree"])
        cols=columns(pkernel(h,row["kernel"]),h,0,h)
        scale=prod(lcm(*(c.denominator for pair in col for c in pair)) for col in cols)
        coeff=interpolate(det_samples(integer_pair(cols)))
        content=fmpq(coeff.numer().content(),coeff.denom()*scale)
        assert abs(arb(content).log()-arb(row["log_content"]))<arb("1e-7")
        groups={label:arb(0) for label in ("2","357","127","big","rest")}
        for x,sign in ((int(content.p),1),(int(content.q),-1)):
            for prime in small:
                if x==1:
                    break
                e=0
                while x%prime==0:
                    x//=prime
                    e+=1
                if e:
                    key="2" if prime==2 else "357" if prime in (3,5,7) else "127" if prime==127 else "big"
                    groups[key]+=sign*e*arb(prime).log()
            groups["rest"]+=sign*arb(x).log()
        for key,value in groups.items():
            assert abs(value-arb(row["content_"+key]))<arb("1e-7")
        assert abs(groups["2"]-int(row["content_v2c"])*arb(2).log())<arb("1e-7")
    print(f"{len(rows)} rational contents checked",flush=True)


def check_signs():
    for n in range(1,18,2):
        seq=kkernel(n)
        for shift in [0,1]:
            for h in range(1,(3*n+1)//2+1):
                bits=256
                while True:
                    with ctx.workprec(bits):
                        z=zeta7(bits)
                        vals=[arb(fmpq(u.numerator,u.denominator))+z*arb(fmpq(v.numerator,v.denominator)) for u,v in seq]
                        det=arb_mat([[vals[i+j+shift] for j in range(h)] for i in range(h)]).det()
                        signed=(-1)**h*det
                        if signed>0:
                            break
                        if signed<0:
                            raise ValueError((n,h,shift))
                    bits*=2
    print("252 leading minors certified",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",action="store_true",help="rebuild all controls and mixed polynomials")
    parser.add_argument("--signs",action="store_true",help="certify just the leading minors")
    opt=parser.parse_args()
    ctx.prec=160
    if opt.signs:
        check_signs()
        return
    with gzip.open(HERE/"mixed.csv.gz","rt") as f:
        mixed=list(csv.DictReader(f))
    assert len(mixed)==1912 and sum(int(r["multiplicity"]) for r in mixed)==1921
    assert sum(r["type"]=="block" for r in mixed)==105
    with (HERE/"components.csv").open() as f:
        components=list(csv.DictReader(f))
    with (ROOT/"kilani-two-places"/"baselines.csv").open() as f:
        baseline={int(r["degree"]):r for r in csv.DictReader(f)}
    if not opt.all:
        mixed=[next(r for r in mixed if r["type"]==t and r["n"]=="5" and r["h"]=="8" and r["kernel"]=="P0" and r["shift"]=="0" and r["parameter"]==param)
               for t,param in [("block","4"),("sum",str(Fraction(1,2**83)))]]
        components=[r for r in components if int(r["degree"])<=7 and (r["kernel"]=="P0" or (r["family"]=="K" and int(r["n"])<=5))]
    modulus=1<<17200
    x2=fmpz(four_zeta(17200)*32*pow(127,-1,modulus)%modulus)
    parts={"P":{},"K":{}}
    for row in components:
        h=int(row["degree"])
        point=validate(comp_poly(row),row,h,x2,modulus)
        if point:
            parts[row["family"]].setdefault(h,[]).append(point)
    if opt.all:
        check_contents()
        for h in (8,16,20):
            rows=columns(pkernel(h,"E4"),h,0,h)
            poly=primitive(det_samples(integer_pair(rows)))
            assert poly.degree()==h-1
            irreducible(poly)
    controls={}
    for h in {int(r["h"]) for r in mixed}:
        r=baseline[h]; n,b=int(r["N"]),int(r["beta"])
        seq=fauzan_moments(7,fauzan(h+n,n,b),2*h-2)
        controls[h]=real_log(primitive(det_samples(integer_pair(columns(seq,h,0,h)))))
        assert abs(controls[h]-arb(r["log_abs"]))<arb("1e-6")
    seen=set()
    for row in mixed:
        h=int(row["h"])
        p=mixed_poly(row)
        key=tuple(p)
        assert key not in seen
        seen.add(key)
        a,b=validate(p,row,h,x2,modulus)
        assert -a>controls[h]
        assert any(c+e>a and d+f>b for j,P in parts["P"].items() for c,d in P for e,f in parts["K"].get(h-j,[]))
    print(f"{len(components)} components and {len(seen)} distinct mixed polynomials checked",flush=True)


if __name__=="__main__":
    main()
