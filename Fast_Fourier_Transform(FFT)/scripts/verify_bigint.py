"""Independent check of the big-integer results with Python's exact integers,
and timing of Python's own factorial (CPython multiplies big ints with Karatsuba).

Usage: python3 scripts/verify_bigint.py [results_dir] [data_dir]
"""
import glob
import math
import os
import sys
import time

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
DATA = sys.argv[2] if len(sys.argv) > 2 else "data"
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)  # allow converting very large integers to text

ok = True
for path in sorted(glob.glob(os.path.join(DATA, "bigmul_case_*.txt"))):
    a, b, c = open(path).read().split()
    good = int(a) * int(b) == int(c)
    ok &= good
    print(f"  {os.path.basename(path)}: {len(a)}-digit x {len(b)}-digit product {'OK' if good else 'WRONG'}")

with open(os.path.join(RES, "factorial_python.csv"), "w") as out:
    out.write("N,digits,python_factorial_s,matches\n")
    for path in sorted(glob.glob(os.path.join(DATA, "factorial_*.txt")), key=lambda p: int(p.split("_")[-1][:-4])):
        n = int(path.split("_")[-1][:-4])
        t0 = time.perf_counter()
        f = math.factorial(n)
        t = time.perf_counter() - t0
        good = str(f) == open(path).read().strip()
        ok &= good
        out.write(f"{n},{len(str(f))},{t:.6f},{int(good)}\n")
        print(f"  {n}! ({len(str(f))} digits): {'OK' if good else 'WRONG'}  (Python math.factorial: {t:.3f} s)")
print("ALL BIG-INTEGER RESULTS VERIFIED" if ok else "VERIFICATION FAILED")
sys.exit(0 if ok else 1)
