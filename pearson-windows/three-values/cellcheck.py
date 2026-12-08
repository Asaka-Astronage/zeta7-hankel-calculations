# D1 の別の確かめ：論文のセルの包み（d.txt 945–973 行）で、評価器の w を固定して V(s) の上界を取り直す〔数値（浮動小数）〕
# セル [l,u]：G(y)−2πy ≤ G(u)−2πu + (η Σ_i log((1+α_i)/(1−α_i)) + (q/2+2)π)·dy、|Z_y−ξ| ≤ max(|Z_l−ξ|,|Z_u−ξ|) + (1+η²)dy²/4。
# y ≥ Y1 は評価器の尾の格子（y ≤ 60）の max を使う。
import sys, json, math, time, numpy as np
import margin as Mg
def cell_A(h,k,A1,lo,eta=0.6,ncell=70000,Y1=7.0,**kw):
    r=Mg.A_eval(h,k,A1,lo,eta=eta,return_detail=True,**kw)
    t,q,al,C=Mg.setup(h,k,A1,lo)
    e=np.linspace(0,Y1,ncell+1); dy=Y1/ncell
    G,_=Mg.G_of_y(e,eta,t,al); a=G-2*np.pi*e
    slack=(eta*np.sum(np.log((1+al)/(1-al)))+(q/2+2)*np.pi)*dy
    abound=a[1:]+slack
    xi=r['xi']; tau=r['tau']; Z=Mg.Zy(e,eta); ch=(1+eta**2)*dy*dy/4
    Kb=np.zeros((ncell,len(xi)))
    for j,x in enumerate(xi):
        for xx in (x,np.conj(x)):
            d=np.abs(Z-xx); dm=np.maximum(d[1:],d[:-1])+ch
            Kb[:,j]+=np.log(np.maximum(dm,tau))
    yt=np.linspace(Y1,60,4000); Gt,_=Mg.G_of_y(yt,eta,t,al); at=Gt-2*np.pi*yt; Kt=Mg.Kmat(yt,eta,xi,tau)
    Vcell=[]
    for s,w in zip(r['knot_s'],r['W']):
        Vcell.append(max(float((abound+s*(Kb@w)).max()), float((at+s*(Kt@w)).max())))
    Vcell=np.array(Vcell)
    Acell=float(np.trapezoid(Vcell,r['knot_s'])+r['extra'])
    return dict(A=r['A'],A_coarse=r['A_coarse'],A_cell=Acell,slack_per_V=slack,maxdiff_V=float((Vcell-r['V']).max()))
