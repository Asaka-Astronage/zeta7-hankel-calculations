"""Verify the three-value scan with independently variable upper endpoints."""
import argparse
import gzip
import json
import math
import random
from multiprocessing import Pool
from pathlib import Path

from eval_margin import evaluate
from pilot_A import A_pilot
from pilot_P import P_cont
from multistart import climb, random_start


def compare(actual, expected, name):
    if not math.isclose(actual, expected, abs_tol=2e-5, rel_tol=0):
        raise ValueError((name, actual, expected))


def summarize(data):
    points = data["points"]
    for arm in ("cpu", "assisted", "retry", "multistart"):
        scores = []
        different = []
        for row in points:
            value = (row["P"] - row["A"]) / row["C"]**2
            top = row["cfg"]["A1"]
            for source_arm, _, success in row["observations"]:
                if source_arm == arm and success:
                    scores.append(value)
                    if top[0] != top[-1]:
                        different.append(value)
        print(f"{arm}: {len(scores)} successful records, best {max(scores):.8f}, "
              f"best unequal {max(different):.8f}")
    recovered = sum(not any(obs[2] for obs in r["observations"]) for r in points)
    nonnegative = sum(r["P"] >= r["A"] for r in points)
    unequal = sum(r["cfg"]["A1"][0] != r["cfg"]["A1"][-1] for r in points)
    print(f"{len(points)} distinct points, {unequal} unequal, {recovered} recovered, "
          f"{nonnegative} nonnegative margins")
    print("Coordinate-ascent evaluations", sum(r["evals"] for r in data["walks"]))


def replay_point(row):
    r = evaluate(row["cfg"])
    for field in ("A", "P", "C"):
        compare(r[field], row[field], field)
    return 1


def independent(row):
    c = row["cfg"]
    for name in ("fast", "fine"):
        r = evaluate(dict(c, mode=name))
        compare(r["A"], row[name]["A"], name + " A")
        compare(r["P"], row[name]["P"], name + " P")
    args = c["h"], c["k"], c["A1"], c["lower"]
    a = A_pilot(*args, eta=c["eta"])["A"]
    p = P_cont(*args, eps=1/2000)["P"]
    compare(a, row["pilot"]["A"], "independent A")
    compare(p, row["pilot"]["P"], "independent P")
    print("Independent normalized margin", (p-a)/row["C"]**2, flush=True)


def replay_walks(walks):
    rng = random.Random(5)
    for row in walks:
        first = random_start(rng)
        result = climb(rng, first)
        if first != row["start"] or result["sweeps"] != row["sweeps"]:
            raise ValueError(("start or sweeps", row["i"]))
        if result["cfg"] != row["cfg"] or result["evals"] != row["evals"]:
            raise ValueError(("trajectory", row["i"]))
        for name in ("score", "start_score"):
            compare(result[name], row[name], name)
        print("Walk", row["i"], "evaluations", result["evals"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("summary", "points", "independent", "walks"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    with gzip.open(Path(__file__).with_name("unequal-endpoints.json.gz"), "rt") as f:
        data = json.load(f)
    if args.mode == "summary":
        summarize(data)
    elif args.mode == "walks":
        replay_walks(data["walks"])
    elif args.mode == "independent":
        for row in data["checks"]:
            independent(row)
    else:
        with Pool(args.jobs) as pool:
            print("Recomputed", sum(pool.imap_unordered(replay_point, data["points"], chunksize=8)), "points")
