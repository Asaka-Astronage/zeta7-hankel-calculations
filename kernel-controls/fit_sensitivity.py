# 有限標本の当てはめ aK^2+bKlogK+cK+d の条件の悪さ（s=7,beta=6 の実測を N で線形補間して alpha=1/10）
import numpy as np
d={20:{2:268.843679},24:{2:393.182779,3:423.435405},28:{2:573.653400,3:599.555671},32:{3:810.934036,4:798.186439},36:{3:1007.448377,4:968.565825}}
K=[];y=[]
for k,v in d.items():
    a=k/10; lo=int(a);
    if a==lo: val=v[lo]
    else: val=v[lo]+(a-lo)*(v[lo+1]-v[lo])
    K.append(k); y.append(val)
K=np.array(K,float); y=np.array(y)
print('alpha=1/10 interp logP/K^2:',dict(zip(K.astype(int).tolist(),np.round(y/K**2,4).tolist())))
def fit(cols,names,Ks=K,ys=y):
    A=np.stack([c(Ks) for c in cols],1); coef,res,rk,sv=np.linalg.lstsq(A,ys,rcond=None)
    print(' ',names,np.round(coef,4),'cond=%.1e'%(sv[0]/sv[-1]))
    return A
fit([lambda k:k**2,lambda k:k*np.log(k),lambda k:k,lambda k:k**0],'aK2+bKlogK+cK+d')
fit([lambda k:k**2,lambda k:k*np.log(k),lambda k:k],'aK2+bKlogK+cK')
fit([lambda k:k**2,lambda k:k,lambda k:k**0],'aK2+cK+d')
fit([lambda k:k**2,lambda k:k],'aK2+cK')
# 誤差の伝播：K=20..44 step4 の7点、雑音 sigma (log|P| の単位) に対する a の標準偏差
Kg=np.arange(20,45,4.0)
for cols,name in (([lambda k:k**2,lambda k:k*np.log(k),lambda k:k,lambda k:k**0],'4param'),([lambda k:k**2,lambda k:k,lambda k:k**0],'3param(no KlogK)')):
    A=np.stack([c(Kg) for c in cols],1); C=np.linalg.inv(A.T@A)
    for sig in (1.0,10.0,30.0):
        print(f'  K=20..44 7pts {name}: sigma={sig} -> sd(a)={np.sqrt(C[0,0])*sig:.4f}')
# 偏り：真の式に K^1.5 の揺らぎ型の項があるとき、4 パラメータの a はどれだけずれるか
for e in (1.5,):
    A=np.stack([Kg**2,Kg*np.log(Kg),Kg,Kg**0],1); t=Kg**e
    print(f'  misspec: 1.0*K^{e} の項 -> a のずれ {np.linalg.lstsq(A,t,rcond=None)[0][0]:.4f}')
    A3=np.stack([Kg**2,Kg,Kg**0],1)
    print(f'  misspec (3param): 1.0*K^{e} -> a のずれ {np.linalg.lstsq(A3,t,rcond=None)[0][0]:.4f}')
    A=np.stack([Kg**2,Kg*np.log(Kg),Kg,Kg**0],1); t=Kg**2*np.log(Kg)
    print(f'  misspec: 0.01*K^2 log K -> a のずれ {0.01*np.linalg.lstsq(A,t,rcond=None)[0][0]:.4f}')
