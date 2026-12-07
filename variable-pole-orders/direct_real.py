import sys, mpmath as mp
mp.mp.dps=int(sys.argv[1]) if len(sys.argv)>1 else 80
n,K=5,16
rpos=[4,4]+[1]*24
nodes=[(mp.mpf(2*i+1)/2,r) for i,r in enumerate(rpos)]
zeros=list(range(-(n-1)//2,(n-1)//2+1))
def W(x):
    v=2*x
    for a in zeros: v*=(x-a)**6
    for xk,r in nodes: v/=((x-xk)*(x+xk))**r
    return v
def g(j,x): return mp.diff(lambda t: t**(2*j)*W(t), x, 4)
def mom(j):
    s=mp.fsum(g(j,mp.mpf(x)) for x in range(1,201))
    s+=mp.nsum(lambda x: g(j,x),[201,mp.inf])
    return s
M=[mom(j) for j in range(K)]
KA=KB=K//2
dA=mp.det(mp.matrix([[M[i+k] for k in range(KA)] for i in range(KA)]))
dB=mp.det(mp.matrix([[M[i+k+1] for k in range(KB)] for i in range(KB)]))
print(f"dps={mp.mp.dps} log|det A|={mp.nstr(mp.log(abs(dA)),12)} log|det B|={mp.nstr(mp.log(abs(dB)),12)}")
assert abs(mp.log(abs(dA))+mp.mpf("768.8784796424726")) < mp.mpf("1e-8")
assert abs(mp.log(abs(dB))+mp.mpf("754.7174141646209")) < mp.mpf("1e-8")
