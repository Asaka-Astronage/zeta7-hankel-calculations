"""Reconstruct the rational determinant polynomials and emit metrics as JSON lines."""
import json
from evaluate import evaluate

CASES = {'pow6': [(1, 2), (1, 4), (3, 4), (3, 8), (3, 10), (5, 8), (5, 12), (5, 16), (7, 16), (7, 20), (7, 22), (9, 16), (9, 20), (9, 24), (9, 28), (11, 16), (11, 20), (11, 24), (11, 28), (11, 34)], 'poch6n': [(3, 10), (5, 16), (7, 16), (7, 20), (7, 22), (9, 16), (9, 20), (9, 24), (9, 28)]}
for variant, cases in CASES.items():
    for n, size in cases:
        result = evaluate(n, size, variant)
        print(json.dumps(result, allow_nan=False), flush=True)
