"""Rebuild the recorded profiles, including both irreducible factors at each point."""
import argparse
import gzip
import json
from collections import Counter
from evaluate import HERE, evaluate


def compare(measured, saved, keys):
    for k in keys.split():
        a, b = measured[k], saved[k]
        if b is None or isinstance(b,(int,bool)):
            assert a == b, (k,a,b)
        else:
            assert abs(a-b)<1e-6, (k,a,b)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start",type=int,default=0)
    parser.add_argument("--stop",type=int)
    parser.add_argument("--skip-contour",action="store_true")
    args=parser.parse_args()
    rows=json.load(gzip.open(HERE/"profiles.json.gz"))
    count=Counter()
    valuations={}
    for i,r in enumerate(rows[args.start:args.stop],args.start):
        try:
            out=evaluate({**r,"IR":not args.skip_contour})
            compare(out,r,"degQ degQA degQB rankV_A rankV_B v2c logcontent H logQ Sinf S2 m2 v2Q v2exact fz_diff z5_zero even_cancel lemma_match")
            if not args.skip_contour:
                for part in "AB":
                    compare(out,r," ".join(k+part for k in ("rankR_","logdetL_","logdetI_","logdetR_")))
                assert out["IR_converged"]
            for f,g in zip(out["factors"],r["factors"],strict=True):
                assert f["part"]==g["part"] and f["irreducibility"]=="irreducible"
                compare(f,g,"deg H logQ Sinf S2 m2 v2Q v2exact fz_diff")
            assert out["rankV"]==min(r["K"],2*r["N4"]+r["N3"])
            key=r["n"],r["K"],r["z"],r["P_tot"]
            value=out["v2c"]+out["v2Q"]
            assert valuations.setdefault(key,value)==value
            count[r["suite"]] += 1
        except Exception:
            print("failed",i,r["n"],r["K"],r["label"],flush=True)
            raise
        if (i+1)%10==0:
            print(i+1,"profiles reached",flush=True)
    print(dict(count),len(valuations),"valuation classes")
