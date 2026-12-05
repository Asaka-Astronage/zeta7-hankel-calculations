"""Turn the JSON lines from reproduce.py into a table with same-degree controls."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("variant", choices=["pow6", "poch6n"])
    args = parser.parse_args()
    with Path(__file__).with_name("baselines.csv").open() as source:
        controls = {int(row["degree"]): float(row["log_abs"]) for row in csv.DictReader(source)}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["n", "K", "degree", "H", "log_abs_real", "S_real", "v2_Q", "S_2", "margin_2",
                     "v2_content", "v2_det", "same_degree_control", "gap", "gap_over_K_log_K",
                     "place_difference_bits_per_n_squared", "factor_A_real", "factor_B_real", "factor_control"])
    for line in sys.stdin:
        row = json.loads(line)
        if row["variant"] != args.variant:
            continue
        n, k, f = row["n"], row["K"], row["full"]
        assert f["deg"] == k and f["prec_ok"] and f["v2Q"] < f["v2Q_prec"]
        s_real = f["H1"] - f["logP_real"]
        s_two = f["v2Q"] * math.log(2)
        control = controls[k]
        gap = f["logP_real"] - control
        factors = ["", "", ""]
        if row.get("factor_check"):
            assert row["A"]["deg"] == row["B"]["deg"] == k // 2  # all listed K are even
            factors = [row["A"]["logP_real"], row["B"]["logP_real"], controls[k // 2]]
        values = [n, k, f["deg"], f["H1"], f["logP_real"], s_real, f["v2Q"], s_two,
                  s_two - f["H1"], f["v2_c"], f["v2Delta"], control, gap, gap / (k * math.log(k)),
                  (s_two - s_real) / (math.log(2) * n * n), *factors]
        writer.writerow([f"{value:.8f}" if isinstance(value, float) else value for value in values])


if __name__ == "__main__":
    main()
