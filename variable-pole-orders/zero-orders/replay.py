"""Rebuild the even-order pole profiles and the normalized same-degree comparisons."""
import gzip
import json
import math
import sys
from collections import Counter,defaultdict
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from evaluate import evaluate


def verify(rows):
    counts=defaultdict(Counter)
    best={}
    for i,row in enumerate(rows):
        group=row["family"]
        counts[group]["inputs"]+=1
        if row["z"]%2:
            assert row["status"]=="odd_order_outside_family"
            continue
        assert row["status"] in ("recovered","measured")
        full=group in ("selected","order-zero")
        measured=evaluate({**row,"IR":False,"factor":group=="selected","stage":2 if full else 1})
        assert measured["ok"],(i,measured)
        for k in ("degQ","logQ","H","fz_diff","logcontent","v2Q","m2"):
            if k in row and row[k] is not None:
                assert abs(measured[k]-row[k])<1e-6,(i,k,measured[k],row[k])
        if group=="selected":
            assert all(f["irreducibility"]=="irreducible" and f["deg"]>0 for f in measured["factors"])
            assert row["Q_irreducible"] is False
        degree=measured["degQ"]
        if degree>=8 and measured.get("fz_diff") is not None:
            score=measured["fz_diff"]/(degree*math.log(degree))
            assert score>0
            counts[group]["scored"]+=1
            if group not in best or score<best[group]:
                best[group]=score
        if row["status"]=="recovered":
            counts[group]["recovered"]+=1
            yield i,{k:measured.get(k) for k in ("degQ","logQ","H","fz_diff","logcontent")}
    for group in counts:
        print(group,dict(counts[group]),"best",round(best[group],8),flush=True)


if __name__=="__main__":
    rows=json.load(gzip.open(HERE/"configurations.json.gz"))
    list(verify(rows))
