import json, sys, numpy as np
from pathlib import Path
profile=json.loads((Path(__file__).with_name("profiles.json")).read_text())[sys.argv[2]]["cfg"]
assert profile["L"] == 46 and profile["U"] == 18
from fractions import Fraction as F
d=json.load(open(sys.argv[1]))
an=d['analytic']; par=d['parameters']
L=46; H=float(profile["H"]); rho=H/L
knots=np.array([[float(F(x)),float(F(y))] for x,y in an['knots']])
C=np.array([[float(F(v)) for v in c] for c in an['circles']])
bx,by,r,w=C.T
print('sum w',w.sum(),'n circles',len(w),'knots',knots[0],knots[-1])
def I_mu():
    tot=0.0
    for i in range(len(w)):
        for j in range(len(w)):
            ds=max(np.hypot(bx[i]-bx[j],by[i]-by[j]),r[i],r[j])
            do=max(np.hypot(bx[i]-bx[j],by[i]+by[j]),r[i],r[j])
            tot+=w[i]*w[j]*0.5*(np.log(ds)+np.log(do))
    return tot
I=I_mu()
zeros=profile["zeros"]
poles=profile["poles"]
blocks=[]
for a,b in zeros:
    lo,hi=(a-41)/46,(b-41)/46
    blocks+= [(lo,hi,1),(-hi,-lo,1)]
for dd in poles:
    blocks.append(((dd-23)/46,(23-dd)/46,-1))
def prim(x,y):
    y=np.maximum(y,1e-15)
    return 0.5*x*np.log(x*x+y*y)-x+y*np.arctan(x/y)
def Phi(u):
    x,y=u.real,u.imag
    s=-2*np.pi*y
    for lo,hi,e in blocks:
        s=s+e*(prim(x+hi,y)-prim(x+lo,y))
    return s
def U(wp):
    s=0
    for i in range(len(w)):
        s=s+w[i]*0.5*(np.log(np.maximum(r[i],np.abs(wp-(bx[i]+1j*by[i]))))+np.log(np.maximum(r[i],np.abs(wp-(bx[i]-1j*by[i])))))
    return s
Bfac=0
for lo,hi,e in blocks:
    dl=hi-lo; Bfac-= e*dl*(np.log(dl)-1)
const=rho*(3-2*np.log(2*rho))+Bfac-rho*I
pts=[]
for k in range(len(knots)-1):
    t=np.linspace(0,1,4001)
    p=knots[k]+np.outer(t,knots[k+1]-knots[k]); pts.append(p[:,0]+1j*p[:,1])
top=knots[-1]; ys=np.linspace(top[1],40,20001); pts.append(top[0]+1j*ys)
u=np.concatenate(pts)
Fv=Phi(u)+2*rho*U(u*u)
k=np.argmax(Fv)
print('I_mu',I,'Bfac',Bfac,'const',const,'sample maximum',Fv[k],'at',u[k])
print('A_num',const+Fv[k])
