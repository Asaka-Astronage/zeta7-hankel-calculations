"""Reconstruct the rational Pearson minors and compare their evaluations with the archive."""
import argparse
import gzip
import json
from pathlib import Path
import pearson as D
from evaluate import FZ
from window import numeric_logdelta

HERE=Path(__file__).resolve().parent


def close(actual,expected):
    assert abs(actual-expected)<2e-6,(actual,expected)


def check_row(suite,r):
    h,b,a=r["h"],r["b"],r["a"]
    if suite.startswith("window"):
        m=numeric_logdelta(h,b,a)
        close(m["logDelta_num"]/b**2,r["A_M2"])
        if "logQ" not in r:
            return
        data=D.measure(h,b,a,("lead",))["minors"]["lead"]
        for k in ("logQ","logQ_M2","H"):
            close(data[k],r[k])
        close(data["logcontent_M2"],r["P_M2"])
        assert data["deg"]==r["deg"]
        return
    minors=("lead",) if suite=="scan_b30" else tuple(x for x in ("lead","trail") if x in r)
    data=D.measure(h,b,a,minors)
    assert data["impure"]==0
    for k in ("beta","N","K","rank_B3"):
        if k in r:
            assert data[k]==r[k]
    for name in minors:
        m=data["minors"][name]
        saved=r.get(name,r)
        assert not m["zero"] and m["deg"]==saved["deg"]
        for k in ("logQ","logQ_M2","logDelta_M2","logcontent_M2","H"):
            if k in saved:
                close(m[k],saved[k])
        if "logcontent_221" in saved:
            close(m["logcontent"],saved["logcontent_221"])
        if saved.get("fz_diff") is not None:
            close(m["logQ"]-FZ[m["deg"]],saved["fz_diff"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suites",nargs="*",default=["k1_h4","k1_h2","scan_b30","calib","window","window_k2","window_k3"])
    args=parser.parse_args()
    data=json.load(gzip.open(HERE/"results.json.gz"))
    for suite in args.suites:
        for i,r in enumerate(data[suite]):
            try:
                check_row(suite,r)
            except Exception:
                print("failed",suite,i,r["b"],flush=True)
                raise
        print(suite,len(data[suite]),"rows checked",flush=True)
