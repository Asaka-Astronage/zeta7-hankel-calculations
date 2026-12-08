"""Coordinate search for five independent upper endpoints and eight lower endpoints."""
import argparse
import json
import random

from margin import margin


def config(vector):
    top = sorted(vector[:5], reverse=True)
    lower = sorted(vector[5:13], reverse=True)
    slope = vector[13]
    if not (0.05 <= top[-1] and top[0] < 1 and 0 <= lower[-1] <= lower[0] <= top[-1]):
        return None
    if not 0.3 <= slope <= 2.5 or sum(top) + sum(lower) < 6:
        return None
    return dict(h=4, k=3, A1=[round(x, 4) for x in top],
                lower=[round(x, 4) for x in lower], eta=round(slope, 3))


def random_start(rng):
    while True:
        high = rng.uniform(0.8, 0.98)
        low = rng.uniform(0.55, high)
        top = sorted((rng.uniform(low, high) for _ in range(5)), reverse=True)
        bottom = rng.uniform(0.3, top[-1])
        lower = [rng.uniform(bottom, top[-1]) for _ in range(8)]
        candidate = config(top + lower + [rng.uniform(0.6, 2)])
        if candidate is not None:
            return candidate


def score(c):
    result = margin(c["h"], c["k"], c["A1"], c["lower"], eta=c["eta"])
    return result["margin"] / result["C"] ** 2


def climb(rng, current):
    value = initial = score(current)
    step, count, sweep = 0.04, 1, 0
    while step > 0.002:
        improved = False
        for j in rng.sample(range(14), 14):
            for direction in (1, -1):
                vector = current["A1"] + current["lower"] + [current["eta"]]
                vector[j] += direction * step * (4 if j == 13 else 1)
                candidate = config(vector)
                if candidate is None:
                    continue
                new_value = score(candidate)
                count += 1
                if new_value > value + 1e-6:
                    current, value, improved = candidate, new_value, True
                    break
        sweep += 1
        if not improved:
            step /= 2
    return dict(cfg=current, score=value, start_score=initial, evals=count, sweeps=sweep)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=5)
    parser.add_argument("--starts", type=int, default=1)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    for i in range(args.starts):
        first = random_start(rng)
        print(json.dumps(dict(index=i, start=first, **climb(rng, first))), flush=True)
