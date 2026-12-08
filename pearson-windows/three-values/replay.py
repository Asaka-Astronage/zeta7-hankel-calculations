"""Re-evaluate the published endpoints and compare with the archived numerical values."""
import argparse
import gzip
import json
import math
from multiprocessing import Pool
from pathlib import Path

import margin
from cellcheck import cell_A
from eval_margin import evaluate
from pilot_A import A_pilot
from pilot_P import P_cont


def compare(result, reference, keys, tol=2e-5):
    for key in keys:
        if not math.isclose(result[key], reference[key], rel_tol=0, abs_tol=tol):
            raise ValueError((key, result[key], reference[key]))


def test_row(job):
    section, r = job
    if section == "crosscheck":
        args = {
            "T best k=3 C>=1.8": (4, 3, .797, [.703,.638,.623,.599,.559,.529,.504,.464], 1.18),
            "window rule k=3": (4, 3, .67, [.63 + (.42-.63)*i/7 for i in range(8)], .6),
            "sec4 k=4": (4, 4, .67, [.63,.60,.58,.57,.54,.52,.49,.47,.44,.42], .6),
        }[r["cfg"]]
        h, k, top, lower, eta = args
        primary = margin.margin(h, k, top, lower, eta=eta)
        other_a = A_pilot(h, k, top, lower, eta=eta)["A"]
        other_p = P_cont(h, k, top, lower, 1/2000)["P"]
        values = dict(T_A=primary["A"], T_P=primary["P"], pilot_A=other_a, pilot_P=other_p)
        compare(values, r, values.keys(), tol=7e-5)
    elif section == "matched_scale":
        compare(evaluate(dict(r["cfg"], mode=r["mode"])), r, ("A", "P", "margin", "C"))
    elif section == "final_check":
        cfg = r["cfg"]
        for mode in ("fast", "fine"):
            compare(evaluate(dict(cfg, mode=mode)), r[mode], ("A", "P", "margin"))
        args = (cfg["h"], cfg["k"], cfg["A1"], cfg["lower"])
        compare(cell_A(*args, eta=cfg["eta"]), r["cell"], ("A_cell",))
        for e, value in r["P_by_eps"].items():
            compare(margin.P_eval(*args, eps=float(e)), {"P":value}, ("P",))
    else:
        args = (r.get("h", 4), r["k"], r["A1"], r["lower"])
        opt = {}
        if section == "gate":
            opt["Popt"] = dict(n1=6000, n2=12000)
            if "45" in r["tag"]:
                opt["Aopt"] = dict(cent=dict(n_curve=45, offs=(0.0,), n_real=0))
        res = margin.margin(*args, eta=r["eta"], eps=r.get("eps", 1/2000), **opt)
        compare(res, r, ("A", "P", "margin", "C"))
    return section


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--section", choices=["all", "endpoints", "refined", "independent"], default="all")
    args = parser.parse_args()
    with gzip.open(Path(__file__).with_name("results.json.gz"), "rt") as stream:
        data = json.load(stream)
    jobs = []
    for section, rows in data.items():
        kind = {"crosscheck":"independent", "final_check":"refined", "matched_scale":"refined"}.get(section, "endpoints")
        if args.section in {"all", kind}:
            jobs.extend((section, r) for r in rows)
    with Pool(args.jobs) as pool:
        checked = list(pool.imap_unordered(test_row, jobs))
    for section in sorted(set(checked)):
        print(section, checked.count(section), "checked")
