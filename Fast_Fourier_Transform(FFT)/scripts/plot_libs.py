"""Figures and summary for step 3: our FFT vs FFTW and NumPy/SciPy.

Usage: python3 scripts/plot_libs.py [results_dir] [figures_dir]
Writes figures/fig14..fig16, results/libs_summary.txt, report/generated/numbers_libs.tex.
"""
import csv
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures"
GEN = os.path.join(OUT, "..", "report", "generated")
os.makedirs(OUT, exist_ok=True)
os.makedirs(GEN, exist_ok=True)
plt.rcParams.update({"font.size": 8, "figure.figsize": (3.5, 2.6), "savefig.bbox": "tight",
                     "axes.grid": True, "grid.alpha": 0.3, "legend.fontsize": 6.2,
                     "lines.markersize": 3})


def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return []
    with open(p) as f:
        return list(csv.DictReader(f))


def series(rows):
    d = defaultdict(list)
    for r in rows:
        d[r["method"]].append((int(r["N"]), float(r["median_s"])))
    return {m: tuple(np.array(v) for v in zip(*sorted(p))) for m, p in d.items()}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=220)
    plt.close(fig)
    print("  saved", name)


def read_text(name):
    p = os.path.join(RES, name)
    return open(p).read().strip() if os.path.exists(p) else "unknown"


T = series(load("libs_timing.csv"))
T.update(series(load("numpy_timing.csv")))
STYLE = {  # label, colour, marker
    "pI_table": ("Ours, Presentation I", "C3", "o-"),
    "ours_radix4": ("Ours, plan radix-4", "C0", "o-"),
    "fftw_estimate": ("FFTW, ESTIMATE", "C2", "s--"),
    "fftw_measure": ("FFTW, MEASURE", "C2", "s-"),
    "numpy_fft": ("NumPy (pocketfft)", "C1", "^-"),
    "scipy_fft": ("SciPy", "C8", "v-"),
    "ours_real": ("Ours, real input", "C4", "o-"),
    "fftw_r2c_measure": ("FFTW r2c, MEASURE", "C2", "s-"),
    "numpy_rfft": ("NumPy rfft", "C1", "^-"),
    "scipy_rfft": ("SciPy rfft", "C8", "v-"),
}


def per_nlogn(m):
    N, t = T[m]
    return N, 1e9 * t / (N * np.log2(N))


# ---------------------------------------------------------------- Fig 14
fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.5, 5.0))  # one IEEE column
fig.subplots_adjust(hspace=0.45)
for ax, group, title in [(a1, ["pI_table", "ours_radix4", "numpy_fft", "scipy_fft", "fftw_estimate", "fftw_measure"],
                          "Complex input"),
                         (a2, ["ours_real", "numpy_rfft", "scipy_rfft", "fftw_r2c_measure"], "Real input")]:
    for m in group:
        if m in T:
            N, c = per_nlogn(m)
            lab, col, sty = STYLE[m]
            ax.loglog(N, c, sty, base=2, color=col, label=lab)
    ax.set_yscale("log", base=10)
    ax.set_xlabel("N")
    ax.set_ylabel(r"time / $(N\log_2 N)$  (ns)")
    ax.set_title(title)
    ax.legend()
save(fig, "fig14_libraries")

# ---------------------------------------------------------------- Fig 15: gap to FFTW
fig, ax = plt.subplots()
Nf, tf = T["fftw_measure"]
for m in ["pI_table", "ours_radix4", "numpy_fft"]:
    if m in T:
        N, t = T[m]
        common = np.intersect1d(N, Nf)
        r = [t[N == n][0] / tf[Nf == n][0] for n in common]
        lab, col, _ = STYLE[m]
        ax.semilogx(common, r, "o-", base=2, color=col, label=lab)
Nr, tr = T["fftw_r2c_measure"]
for m in ["ours_real", "numpy_rfft"]:
    if m in T:
        N, t = T[m]
        common = np.intersect1d(N, Nr)
        r = [t[N == n][0] / tr[Nr == n][0] for n in common]
        lab, col, _ = STYLE[m]
        ax.semilogx(common, r, "s--", base=2, color=col, label=lab + " (vs FFTW r2c)")
ax.axhline(1, color="C2", lw=1.2)
ax.set_yscale("log", base=10)
ax.set_xlabel("N")
ax.set_ylabel("time / FFTW time")
ax.set_title("How many times slower than FFTW?")
ax.legend(fontsize=5.5)
save(fig, "fig15_gap_fftw")

# ---------------------------------------------------------------- Fig 16: planning
P = load("libs_plan.csv")
Np = np.array([int(r["N"]) for r in P])
fig, ax = plt.subplots()
for col_name, lab, col, sty in [("ours_s", "Ours (FftPlan)", "C0", "o-"),
                                ("fftw_estimate_s", "FFTW ESTIMATE", "C2", "s--"),
                                ("fftw_measure_s", "FFTW MEASURE", "C2", "s-")]:
    v = np.array([float(r[col_name]) for r in P])
    ax.loglog(Np, v, sty, base=2, color=col, label=lab)
ax.set_yscale("log", base=10)
ax.set_xlabel("N")
ax.set_ylabel("planning time (s)")
ax.set_title("Cost of planning")
ax.legend()
save(fig, "fig16_planning")

# ---------------------------------------------------------------- summary
summary, macros = [], {}
summary.append(f"Libraries: {read_text('fftw_version.txt')}; {read_text('numpy_version.txt')}")


def gap(m, ref, lo=256, hi=None):
    N, t = T[m]
    Nr_, tr_ = T[ref]
    common = [n for n in np.intersect1d(N, Nr_) if n >= lo and (hi is None or n <= hi)]
    return float(np.median([t[N == n][0] / tr_[Nr_ == n][0] for n in common]))


summary.append("\nMedian time relative to FFTW MEASURE (N >= 256):")
for m, ref, key in [("pI_table", "fftw_measure", "GapPI"), ("ours_radix4", "fftw_measure", "GapFour"),
                    ("fftw_estimate", "fftw_measure", "GapEst"), ("numpy_fft", "fftw_measure", "GapNumpy"),
                    ("ours_real", "fftw_r2c_measure", "GapReal"), ("numpy_rfft", "fftw_r2c_measure", "GapNumpyReal")]:
    if m in T:
        g = gap(m, ref)
        macros[key] = f"{g:.1f}"
        summary.append(f"  {STYLE[m][0]:26s} {g:6.2f}x  (vs {STYLE[ref][0]})")
Nmax = int(max(T["ours_radix4"][0]))
macros["GapFourSmall"] = f"{gap('ours_radix4', 'fftw_measure', 256, 4096):.1f}"
macros["GapFourLarge"] = f"{gap('ours_radix4', 'fftw_measure', 1 << 18):.1f}"
summary.append(f"  ours radix-4 vs FFTW: N in [256, 4096] {macros['GapFourSmall']}x, N >= 2^18 {macros['GapFourLarge']}x")
if "numpy_fft" in T:
    # One number hides three regimes (Python call overhead, mid N, large N), so report each.
    def ours_over_numpy(lo, hi):
        No, to = T["ours_radix4"]
        Nn, tn = T["numpy_fft"]
        c_ = [n for n in np.intersect1d(No, Nn) if lo <= n <= hi]
        return float(np.median([to[No == n][0] / tn[Nn == n][0] for n in c_])) if c_ else float("nan")
    Nn, tn = T["numpy_fft"]
    overhead_us = 1e6 * tn[Nn == Nn.min()][0]
    reg = [("small", 256, 2048), ("mid", 4096, 16384), ("large", 32768, 1 << 30)]
    summary.append(f"  NumPy call at N={Nn.min()}: {overhead_us:.2f} us (mostly Python call overhead)")
    for name, lo, hi in reg:
        r = ours_over_numpy(lo, hi)
        macros["OursOverNumpy" + name.capitalize()] = f"{r:.2f}"
        summary.append(f"  ours radix-4 time / NumPy time, {name} N [{lo}, {min(hi, Nmax)}]: {r:.2f}")
    macros["NumpyOverheadUs"] = f"{overhead_us:.1f}"

k = Np >= 256
ours = np.array([float(r["ours_s"]) for r in P])
meas = np.array([float(r["fftw_measure_s"]) for r in P])
Nm, tm = T["fftw_measure"]
exec_m = np.array([tm[Nm == n][0] for n in Np])
macros["PlanMeasureOverOurs"] = f"{np.median(meas[k] / ours[k]):.0f}"
macros["PlanMeasureExecs"] = f"{np.median(meas[k] / exec_m[k]):.0f}"
summary.append(f"\nPlanning: FFTW MEASURE takes a median {macros['PlanMeasureOverOurs']}x longer than our plan,")
summary.append(f"  i.e. as long as {macros['PlanMeasureExecs']} of its own transforms (N >= 256)")

E = load("libs_error.csv")
fe = {(r["kind"], r["method"], int(r["N"])): float(r["error"]) for r in E}
nf = max(n for (kind, _, n) in fe if kind == "forward")
nr = max(n for (kind, _, n) in fe if kind == "roundtrip")
for kind, n in [("forward", nf), ("roundtrip", nr)]:
    summary.append(f"\nAccuracy ({kind}, N={n}): FFTW {fe[(kind, 'fftw', n)]:.2e}, ours {fe[(kind, 'ours_radix4', n)]:.2e}")
macros.update({"AccN": f"{nf:,}".replace(",", "\\,"), "AccFftw": f"{fe[('forward', 'fftw', nf)]:.1e}",
               "AccOurs": f"{fe[('forward', 'ours_radix4', nf)]:.1e}"})

text = "\n".join(summary)
print("\n" + text)
with open(os.path.join(RES, "libs_summary.txt"), "w") as f:
    f.write(text + "\n")
with open(os.path.join(GEN, "numbers_libs.tex"), "w") as f:
    f.write("% AUTO-GENERATED by scripts/plot_libs.py -- do not edit by hand.\n")
    for k_, v in macros.items():
        f.write(f"\\newcommand{{\\{k_}}}{{{v}}}\n")
print("  wrote report/generated/numbers_libs.tex")
