"""NumPy (and SciPy, if installed) FFT timings with the same protocol as the C++ benchmarks:
each sample repeats the call until it lasts >= 50 ms, median of 7 samples.

Usage: python3 scripts/bench_numpy.py [--quick] [results_dir]
Writes results/numpy_timing.csv and results/numpy_version.txt.
"""
import os
import sys
import time

import numpy as np

quick = "--quick" in sys.argv
args = [a for a in sys.argv[1:] if a != "--quick"]
RES = args[0] if args else "results"
os.makedirs(RES, exist_ok=True)
MAX_EXP, OUTER, MIN_SAMPLE = (18, 3, 0.01) if quick else (22, 7, 0.05)

libs = {"numpy_fft": lambda x: np.fft.fft(x), "numpy_rfft": lambda x: np.fft.rfft(x)}
versions = [f"numpy {np.__version__}"]
try:
    import scipy
    import scipy.fft as sfft
    libs.update({"scipy_fft": lambda x: sfft.fft(x), "scipy_rfft": lambda x: sfft.rfft(x)})
    versions.append(f"scipy {scipy.__version__}")
except ImportError:
    pass


def median_time(f, x):
    inner = 1
    while True:
        t0 = time.perf_counter()
        for _ in range(inner):
            f(x)
        if time.perf_counter() - t0 >= MIN_SAMPLE or inner >= 1 << 24:
            break
        inner *= 2
    samples = []
    for _ in range(OUTER):
        t0 = time.perf_counter()
        for _ in range(inner):
            f(x)
        samples.append((time.perf_counter() - t0) / inner)
    return sorted(samples)[len(samples) // 2]


rng = np.random.default_rng(2029)
with open(os.path.join(RES, "numpy_timing.csv"), "w") as out:
    out.write("method,N,median_s\n")
    for e in range(4, MAX_EXP + 1):
        n = 1 << e
        xc = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        xr = rng.standard_normal(n)
        for name, f in libs.items():
            t = median_time(f, xr if "rfft" in name else xc)
            out.write(f"{name},{n},{t:.9e}\n")
            out.flush()
            print(f"  {name:12s} N={n:<8d} {t:.3e} s", file=sys.stderr)
with open(os.path.join(RES, "numpy_version.txt"), "w") as f:
    f.write(", ".join(versions) + "\n")
print("Done:", ", ".join(versions), file=sys.stderr)
