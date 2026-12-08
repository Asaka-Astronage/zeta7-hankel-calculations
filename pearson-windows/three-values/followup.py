"""Summarize the endpoint follow-up or recompute its numerical coefficients."""
import argparse
import csv
import gzip
import math
import random
from collections import Counter
from decimal import Decimal
from multiprocessing import Pool
from pathlib import Path


def load_rows():
    with gzip.open(Path(__file__).with_name("followup-endpoints.csv.gz"), "rt", newline="") as f:
        rows = list(csv.DictReader(f))
    return rows


def coordinates(row):
    return [row["lower" + str(i)] for i in range(1, 9)]


def scale(row):
    return (5 * Decimal(row["upper"]) + sum(map(Decimal, coordinates(row))) - 5) / 2


def score(row):
    return (float(row["P"]) - float(row["A"])) / float(row["C"]) ** 2


def summarize(rows):
    groups = {
        "CPU-only arm": [r for r in rows if r["cpu_only"]],
        "Assisted arm": [r for r in rows if r["assisted"]],
        "Shared starts": [r for r in rows if r["assisted"] == "start"],
        "Direct proposals": [r for r in rows if r["assisted"].startswith("proposal-")],
        "CPU polish of proposals": [r for r in rows if r["assisted"].startswith("polish-")],
    }
    model = groups["Direct proposals"] + groups["CPU polish of proposals"]
    groups["Proposals and polish outside rectangle"] = [
        r for r in model if not (0.85 <= float(r["upper"]) <= 0.9 and 1.1 <= float(r["eta"]) <= 1.5)
    ]
    groups["All distinct configurations"] = rows
    print("group | rows | C >= 0.5 | best eligible score")
    for name, group in groups.items():
        eligible = [r for r in group if scale(r) >= Decimal("0.5")]
        print(f"{name} | {len(group)} | {len(eligible)} | {max(map(score, eligible)):.8f}")
    print("rows in both arms", sum(bool(r["cpu_only"] and r["assisted"]) for r in rows))
    print("nonnegative recorded margins", sum(score(r) >= 0 for r in rows))
    print("rounded scales below 0.5", dict(Counter(str(scale(r).normalize()) for r in rows if scale(r) < Decimal("0.5"))))


def cfg(row):
    return dict(h=4, k=3, A1=float(row["upper"]), lower=list(map(float, coordinates(row))), eta=float(row["eta"]))


def check(row):
    from eval_margin import evaluate
    result = evaluate(cfg(row))
    if not result["ok"]:
        raise ValueError(result["reason"])
    for field in ("C", "A", "P"):
        if not math.isclose(result[field], float(row[field]), abs_tol=2e-5, rel_tol=0):
            raise ValueError((cfg(row), field, result[field], row[field]))
    return 1


def point(row):
    return (float(row["upper"]), *map(float, coordinates(row)), float(row["eta"]))


def perturb(current, rng, step):
    values = list(current)
    # The original coordinate draw listed the lower endpoints first, then upper and slope.
    index = rng.choice((1, 2, 3, 4, 5, 6, 7, 8, 0, 9))
    delta = step * (4 if index == 9 else 1)
    values[index] += rng.choice((-1, 1)) * delta * rng.random()
    upper, *lower, eta = values
    lower.sort(reverse=True)
    if not (0.05 <= upper < 1 and 0.3 <= eta <= 2.5 and 0 <= lower[-1] <= lower[0] <= upper):
        return None
    if (5 * upper + sum(lower) - 5) / 2 < 0.5:
        return None
    return (round(upper, 4), *(round(x, 4) for x in lower), round(eta, 3))


def check_cpu_path(rows):
    """Regenerate each CPU-only proposal using the saved scores for feedback."""
    scores = {point(row): score(row) for row in rows if row["cpu_only"]}
    seen = {point(row) for row in rows if row["cpu_only"] == "start"}
    best = max(seen, key=scores.__getitem__)
    rng = random.Random(7778)
    step = 0.03
    for batch_number in range(1, 462):
        batch = dict.fromkeys(perturb(best, rng, step) for _ in range(16))
        fresh = [candidate for candidate in batch if candidate is not None and candidate not in seen]
        for candidate in fresh:
            if candidate not in scores:
                raise ValueError(("unrecorded CPU candidate", batch_number, candidate))
            if scores[candidate] > scores[best]:
                best = candidate
        if not any(scores[candidate] >= scores[best] for candidate in fresh):
            step = max(0.003, 0.97 * step)
        seen.update(fresh)
    if seen != scores.keys():
        raise ValueError("The reconstructed trajectory does not cover the recorded CPU arm")
    print("Regenerated", len(seen), "CPU-only configurations including starts in 461 batches")
    print("Best normalized margin", scores[best])


def leading_points(rows):
    for name, label in [("cpu", "cpu"), ("direct", "proposal-"), ("polished", "polish-")]:
        yield name, max((r for r in rows if r["assisted"].startswith(label)), key=score)


def crosscheck(rows):
    from eval_margin import evaluate
    from pilot_A import A_pilot
    from pilot_P import P_cont
    for name, row in leading_points(rows):
        config = cfg(row)
        fine = evaluate(dict(config, mode="fine"))
        if not fine["ok"]:
            raise ValueError(fine["reason"])
        args = (4, 3, config["A1"], config["lower"])
        a = A_pilot(*args, eta=config["eta"])["A"]
        p = P_cont(*args, eps=1/2000)["P"]
        c = float(row["C"])
        print(f"{name} fine A={fine['A']:.7f} P={fine['P']:.7f} score={fine['margin']/c**2:.7f}; "
              f"independent A={a:.7f} P={p:.7f} score={(p-a)/c**2:.7f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("summary", "replay", "crosscheck", "cpu-path"), nargs="?", default="summary")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    data = load_rows()
    if args.mode == "summary":
        summarize(data)
    elif args.mode == "cpu-path":
        check_cpu_path(data)
    elif args.mode == "crosscheck":
        crosscheck(data)
    else:
        with Pool(args.jobs) as pool:
            print("Recomputed", sum(pool.imap_unordered(check, data, chunksize=12)), "configurations")
