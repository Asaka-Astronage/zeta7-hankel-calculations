import sys, json, time
from moments import volk, v2int
B = int(sys.argv[1])
for b in (400, 1500):
    for m in (5, 6, 7):
        S1, E1 = volk(m, b); S2, E2 = volk(m, b, b+200)
        mod = 1 << (b+64-max(E1, E2))
        same = ((S1 << (E2-E1 if E2 > E1 else 0)) - (S2 << (E1-E2 if E1 > E2 else 0))) % mod == 0
        assert same
        print(f"B={b} m={m}: C=2B+40 と C=B+200 が mod 2^{b+64-max(E1,E2)} で一致 {same}; S≡0 {S2 % (1<<(b+64)) == 0}; v2(∫)={'-' if S2==0 else v2int(S2)-E2}", flush=True)
t = time.time()
for m in (5, 7):
    S, E = volk(m, B, B+200)
    assert S == 0
    print(f"B={B} m={m}: S≡0 mod 2^{B+64} {S == 0}（ζ2({m+1})=0 の自己検査、精度 {B+64-E} ビット） {time.time()-t:.0f}s", flush=True)
S, E = volk(6, B, B+200)
assert v2int(S)-E == 6
print(f"B={B} m=6: v2(∫(t+1/2)^-6) = {v2int(S)-E}（6 のはず）、E={E} {time.time()-t:.0f}s", flush=True)
from pathlib import Path
expected = json.loads(Path(__file__).with_name("integral-residue.json").read_text())
if B == expected["B"]:
    assert E == expected["E"] and S == int(expected["S"])
    print("Stored residue verified")
else:
    bits = min(B + 64 - E, expected["B"] + 64 - expected["E"])
    assert (S * 2**expected["E"] - int(expected["S"]) * 2**E) % (2**(bits+E+expected["E"])) == 0
    print("Stored residue agrees at the requested precision")
