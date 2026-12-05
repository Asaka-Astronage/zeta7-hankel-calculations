"""Re-evaluate selected same-degree Fauzan controls, or enumerate the documented grid."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'kernel-controls'))
from oracle import fauzan, measure

# (N,beta) attaining the listed values on the finite search grids.
CHOICES = {1:(0,3), 2:(0,3), 4:(0,3), 5:(0,3), 6:(0,3), 7:(0,3), 8:(0,3),
           10:(1,4), 11:(0,3), 12:(0,3), 14:(1,4), 16:(1,6), 17:(1,6),
           20:(1,6), 22:(1,6), 24:(1,7), 28:(1,5), 34:(1,6)}

def grid(h):
    if h in (1, 2, 5, 6, 8, 10, 11, 12, 14, 17):
        base = {(n,b) for n in range(4) for b in range(2,10)}
    else:
        base = {(n,b) for n in range(4) for b in range(3,10)}
    if h == 22:
        base.update((n,b) for n in range(9) for b in range(2,13))
    if h == 34:
        base.update((n,b) for n in (1,2,4) for b in (5,6,7,9))
        base.update((0,b) for b in (2,3,4))
    return sorted(base)

def evaluate(h,n,b):
    res = measure(7, [(fauzan(h+n,n,b),h)])
    if res['deg'] == h and res['precision_ok']:
        return res['logP']
    return float('inf')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('degrees',type=int,nargs='*',default=sorted(CHOICES))
    parser.add_argument('--sweep',action='store_true')
    args=parser.parse_args()
    print('degree,N,beta,log_abs')
    for h in args.degrees:
        pairs=grid(h) if args.sweep else [CHOICES[h]]
        val,n,b=min((evaluate(h,n,b),n,b) for n,b in pairs)
        print(f'{h},{n},{b},{val:.8f}',flush=True)
