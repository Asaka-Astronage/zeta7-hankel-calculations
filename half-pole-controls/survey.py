"""Regenerate the real pole controls. Pass --all to include the earlier 468 cases."""
import argparse
import csv
import sys
from half_poles import numerator, polymul, primitive_polynomial, real_log

BASE = {(7,16):172.72725993,(7,20):310.09146635,(5,16):-76.29130,(5,20):-118.02579}


def controls():
    for n in range(5):
        for b in (range(1,7) if n else (1,)):
            yield "odd",7,16,n,b,0,numerator(range(1,2*n,2),b),list(range(2*n+1,2*(n+16),2))
    for j in (1,2,3):
        for b in (1,2,4,6):
            for offset in (0,j):
                yield "square_zeros",7,16,j,b,offset,numerator(range(2,2*j+1,2),b),list(range(2*offset+1,2*(offset+16),2))


def original_grid():
    for s in (7,5):
        for h in (16,20):
            for n in range(9):
                for b in (range(1,10) if n else (1,)):
                    yield "H1",s,h,n,b,0,numerator(range(1,n+1),b),list(range(n+1,n+h+1))
            for b in range(1,10):
                yield "H3",s,h,1,b,0,numerator([2],b),list(range(3,2*h+2,2))
            for b in range(2,9):
                for c in range(1,6):
                    yield "H4",s,h,1,b,c,polymul(numerator([2],b),numerator([1],c)),list(range(4,2*h+3,2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["family","s","h","n","b","offset_or_c","degree","log_abs","gap_single"])
    grids = (controls(), original_grid()) if args.all else (controls(),)
    for grid in grids:
        for family,s,h,n,b,extra,A,poles in grid:
            poly = primitive_polynomial(s,h,A,poles)
            assert len(poly)-1 == h
            value = real_log(s,poly)
            writer.writerow([family,s,h,n,b,extra,h,f"{value:.8f}",f"{value-BASE[s,h]:.8f}"])
            sys.stdout.flush()
