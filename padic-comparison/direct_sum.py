"""Sum the differentiated rational function directly at 40 decimal digits."""
import mpmath as mp
mp.mp.dps=40
def R(n,t):
    num=mp.mpf(2)**(8*n)*(2*t+n)*mp.rf(t+mp.mpf(1)/2,n)**4
    return num/mp.rf(t,n+1)**4
def I(n):
    f=lambda m: mp.diff(lambda t: R(n,t), m+mp.mpf(1)/2, 2)
    return mp.nsum(f,[0,mp.inf])
rho=[mp.mpf(1),mp.mpf(96)]
for n in range(1,14):
    a=(n+1)**5; b=32*(2*n+1)*(8*n**4+16*n**3+20*n**2+12*n+3); c=2**16*n**5
    rho.append((b*rho[n]-c*rho[n-1])/a)
print("rho2 =",rho[2])
for n in range(0,13):
    v=I(n)
    print(n, mp.nstr(v,15), mp.nstr(v/rho[n],12), mp.nstr(mp.log(abs(v))/max(n,1),8))
