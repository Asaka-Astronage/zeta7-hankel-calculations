from oracle import measure, fauzan, Kernel
W1=fauzan(16,2,6)
Wa=Kernel({1:5,2:5},range(3,18))
Wb=Kernel({1:5,2:5},range(3,17),c=1)

Wc=Kernel({1:5,2:5},range(3,18),c=1)
Wd=Kernel({1:5},range(2,17))
def show(tag,blocks):
    r=measure(7,blocks)
    assert r["zero"] or r["precision_ok"]
    print(tag,[(b[1]) for b in blocks],'zero' if r['zero'] else f"deg={r['deg']} sign={r['sign']} logP={r['logP']:.4f} logcontent={r['logcontent']:.2f}",flush=True)
show('W1+pole(Wa)',[(W1,7),(Wa,7)])
show('W1+pole(Wa)',[(W1,12),(Wa,2)])
show('W1*t/(t+17^2)(Wc)',[(W1,7),(Wc,7)])
show('W1*t/(t+17^2)(Wc)',[(W1,13),(Wc,1)])
show('W1,Wd h2=6',[(W1,8),(Wd,6)])
show('Wd,W1 swap',[(Wd,6),(W1,8)])
show('W1,Wd h2=7 (予想 0)',[(W1,7),(Wd,7)])
show('W1,Wd h2=8 (予想 0)',[(W1,6),(Wd,8)])
for W in (Kernel({1:5,3:2},[2]+list(range(4,16)),c=1), Kernel({},range(1,13))):
    show('positive single '+repr(W),[(W,12)])
show('few poles: 4 poles, h=8',[(Kernel({1:3},range(2,6)),8)])
