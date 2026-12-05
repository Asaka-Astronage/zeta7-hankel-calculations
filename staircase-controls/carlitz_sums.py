import itertools, sys
def mul(a,b,p):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return r
def add(a,b,p):
    n=max(len(a),len(b)); r=[0]*n
    for i,x in enumerate(a): r[i]=x
    for i,y in enumerate(b): r[i]=(r[i]+y)%p
    while len(r)>1 and r[-1]==0: r.pop()
    return r
def powp(a,n,p):
    r=[1]
    for _ in range(n): r=mul(r,a,p)
    return r
def trim(r):
    r=r[:]
    while len(r)>1 and r[-1]==0: r.pop()
    return r
def ell(d,p):
    r=[1]
    for i in range(1,d+1):
        f=[0]*(p**i+1); f[1]=1; f[p**i]=(f[p**i]-1)%p   # theta - theta^{q^i}
        r=mul(r,f,p)
    return trim(r)
for p in (2,3,5):
  for d in (1,2):
    if p**d>30: continue
    mon=[list(c)+[1] for c in itertools.product(range(p),repeat=d)]
    for n in range(1,p+3):
        pw=[powp(a,n,p) for a in mon]
        den=[1]
        for x in pw: den=mul(den,x,p)
        num=[0]
        for i in range(len(pw)):
            t=[1]
            for j,x in enumerate(pw):
                if j!=i: t=mul(t,x,p)
            num=add(num,t,p)
        lhs=trim(mul(num,powp(ell(d,p),n,p),p)); ok=(lhs==trim(den))
        print(f"q={p} d={d} n={n}: S_d(n)==1/ell_d^n ? {ok}   deg(den of 1/ell^n)={n*(len(ell(d,p))-1)}")
