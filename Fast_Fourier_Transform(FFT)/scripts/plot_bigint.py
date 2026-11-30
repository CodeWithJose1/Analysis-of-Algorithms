"""Figures and summary for step 4a: large-integer multiplication.

Usage: python3 scripts/plot_bigint.py [results_dir] [figures_dir]
Writes figures/fig17, fig18, results/bigint_summary.txt,
report/generated/numbers_bigint.tex and report/generated/factorial_table.tex.
"""
import csv
import math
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
                     "axes.grid": True, "grid.alpha": 0.3, "legend.fontsize": 6.5,
                     "lines.markersize": 3})
EPS = 2.0 ** -53


def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return []
    with open(p) as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=220)
    plt.close(fig)
    print("  saved", name)


summary, macros = [], {}

# ------------------------------------------------------------- E9 timing
T = defaultdict(list)
for r in load("bigint_timing.csv"):
    T[r["method"]].append((int(r["digits"]), float(r["median_s"])))
T = {m: tuple(np.array(v) for v in zip(*sorted(p))) for m, p in T.items()}
STY = {"schoolbook": ("Schoolbook  $\\Theta(n^2)$", "C3"),
       "karatsuba": ("Karatsuba  $\\Theta(n^{1.585})$", "C1"),
       "fft": ("FFT  $\\Theta(n\\log n)$", "C0")}
fig, ax = plt.subplots()
slopes = {}
for m in ["schoolbook", "karatsuba", "fft"]:
    d, t = T[m]
    ax.loglog(d, t, "o-", color=STY[m][1], label=STY[m][0])
    k = d >= 3000
    slopes[m] = np.polyfit(np.log10(d[k]), np.log10(t[k]), 1)[0]
ax.set_xlabel("decimal digits of each factor")
ax.set_ylabel("time per multiplication (s)")
ax.set_title("Multiplying two n-digit integers")
ax.legend()
save(fig, "fig17_bigint")


def crossover(slow, fast):
    """Digits at which `fast` becomes faster than `slow` (log-log interpolation)."""
    d1, t1 = T[slow]
    d2, t2 = T[fast]
    common = np.intersect1d(d1, d2)
    r = np.array([np.log(t2[d2 == d][0] / t1[d1 == d][0]) for d in common])
    for i in range(1, len(common)):
        if r[i - 1] > 0 >= r[i]:
            f = r[i - 1] / (r[i - 1] - r[i])
            return float(np.exp(np.log(common[i - 1]) + f * (np.log(common[i]) - np.log(common[i - 1]))))
    return float(common[0]) if r[0] <= 0 else float("nan")


summary.append("E9 log-log slopes (digits >= 3000; theory 2, 1.585, ~1.1):")
for m in slopes:
    summary.append(f"  {m:11s} {slopes[m]:.2f}")
x_sk, x_kf = crossover("schoolbook", "karatsuba"), crossover("karatsuba", "fft")
summary.append(f"  crossover schoolbook -> karatsuba at ~{x_sk:,.0f} digits; karatsuba -> fft at ~{x_kf:,.0f} digits")
macros.update({"SlopeSchool": f"{slopes['schoolbook']:.2f}", "SlopeKara": f"{slopes['karatsuba']:.2f}",
               "SlopeBigFft": f"{slopes['fft']:.2f}", "CrossSK": f"{x_sk:,.0f}".replace(",", "\\,"),
               "CrossKF": f"{x_kf:,.0f}".replace(",", "\\,")})
for m_slow, key in [("schoolbook", "FftOverSchool"), ("karatsuba", "FftOverKara")]:
    d1, t1 = T[m_slow]
    d2, t2 = T["fft"]
    dmax = int(max(np.intersect1d(d1, d2)))
    sp = t1[d1 == dmax][0] / t2[d2 == dmax][0]
    macros[key] = f"{sp:,.0f}".replace(",", "\\,")
    macros[key + "Digits"] = f"{dmax:,}".replace(",", "\\,")
    summary.append(f"  FFT is {sp:,.0f}x faster than {m_slow} at {dmax:,} digits")

# ------------------------------------------------------------- E10 exactness
E = load("bigint_exactness.csv")
fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.5, 5.0))  # one IEEE column
fig.subplots_adjust(hspace=0.45)
bases = sorted({float(r["base"]) for r in E})
for i, B in enumerate(bases):
    rows = [r for r in E if float(r["base"]) == B]
    n = np.array([int(r["n"]) for r in rows])
    err = np.array([max(float(r["max_round_error"]), 1e-12) for r in rows])
    cmax = np.array([float(r["max_coefficient"]) for r in rows])
    ok = np.array([int(r["exact"]) for r in rows]) == 1
    lab = f"base $10^{int(round(math.log10(B)))}$" + (" (ours)" if B == 1000 else "")
    a1.loglog(n[ok], err[ok], "o-", base=2, color=f"C{i}", label=lab)
    a1.loglog(n[~ok], err[~ok], "x", base=2, color="red", ms=7)
    a2.loglog(cmax[ok], err[ok], "o", color=f"C{i}", label=lab)
    a2.loglog(cmax[~ok], err[~ok], "x", color="red", ms=7)
for ax in (a1, a2):
    ax.axhline(0.5, color="k", lw=0.8, ls="--")
    ax.set_yscale("log", base=10)
    ax.set_ylabel("max distance to nearest integer")
a1.loglog([], [], "x", color="red", ms=7, label="wrong product (exact check)")
a1.set_xlabel("n (limbs per factor)")
a1.set_title("Exactness vs size")
a1.legend(fontsize=5.5)
xs = np.logspace(np.log10(min(float(r["max_coefficient"]) for r in E)), 17, 50)
a2.loglog(xs, EPS * xs, "k:", lw=1, label=r"$\varepsilon \cdot c_{\max}$")
a2.axvline(2.0 ** 53, color="gray", lw=0.8)
a2.text(2.0 ** 53 * 1.3, 1e-9, r"$2^{53}$", fontsize=7)
a2.set_xscale("log", base=10)
a2.set_xlabel(r"largest coefficient $c_{\max}$")
a2.set_title("All bases collapse onto one curve")
a2.legend(fontsize=5.5)
save(fig, "fig18_exactness")

summary.append("\nE10 exactness (largest n with an exact product, per base):")
for B in bases:
    rows = [r for r in E if float(r["base"]) == B]
    good = [int(r["n"]) for r in rows if int(r["exact"]) == 1]
    bad = [int(r["n"]) for r in rows if int(r["exact"]) == 0]
    first_bad = min(bad) if bad else None
    summary.append(f"  base {B:>9.0f}: exact up to n = {max(good) if good else 0:>8}"
                   + (f", first wrong at n = {first_bad}" if first_bad else ", never wrong in range"))
ours = [r for r in E if float(r["base"]) == 1000]
nmax_ours = max(int(r["n"]) for r in ours)
err_ours = max(float(r["max_round_error"]) for r in ours if int(r["n"]) == nmax_ours)
macros.update({"ExactNmax": f"{nmax_ours:,}".replace(",", "\\,"), "ExactErr": f"{err_ours:.1e}",
               "ExactMargin": f"{0.5 / err_ours:,.0f}".replace(",", "\\,")})
summary.append(f"  our base 1000 at n = {nmax_ours:,}: max error {err_ours:.1e} (margin {0.5 / err_ours:,.0f}x below 0.5)")
bad6 = [int(r["n"]) for r in E if float(r["base"]) == 1e6 and int(r["exact"]) == 0]
if bad6:
    macros["FirstBadSix"] = f"{min(bad6):,}".replace(",", "\\,")
silent = [r for r in E if int(r["exact"]) == 0 and float(r["max_round_error"]) < 0.25]
if silent:
    summary.append(f"  WARNING case: {len(silent)} wrong product(s) with a SMALL rounding error "
                   "(coefficients above 2^53): rounding error alone cannot certify exactness")
    macros["SilentFailures"] = str(len(silent))

# ------------------------------------------------------------- E11 factorial
F = load("factorial.csv")
P = {int(r["N"]): float(r["python_factorial_s"]) for r in load("factorial_python.csv")}
Ns = sorted({int(r["N"]) for r in F})
methods = ["schoolbook", "karatsuba", "fft", "hybrid"]
tab = {(int(r["N"]), r["method"]): float(r["seconds"]) for r in F}
digits = {int(r["N"]): int(r["digits"]) for r in F}
with open(os.path.join(GEN, "factorial_table.tex"), "w") as f:
    f.write("% AUTO-GENERATED by scripts/plot_bigint.py\n\\begin{tabular}{rrrrrrr}\n\\toprule\n")
    f.write("$N$ & digits of $N!$ & School. & Karats. & FFT & Hybrid & Python \\\\\n\\midrule\n")
    for N in Ns:
        cells = [f"{tab[(N, m)]:.3f}" if (N, m) in tab else "--" for m in methods]
        py = f"{P[N]:.3f}" if N in P else "--"
        f.write(f"{N:,} & {digits[N]:,} & ".replace(",", "\\,") + " & ".join(cells) + f" & {py} \\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n")
summary.append("\nE11 N! by product tree (seconds):")
summary.append("  N        digits     " + "".join(f"{m:>11s}" for m in methods) + "     python")
for N in Ns:
    summary.append(f"  {N:<8d} {digits[N]:<10d} " + "".join(
        f"{tab[(N, m)]:11.3f}" if (N, m) in tab else f"{'--':>11s}" for m in methods)
        + (f"{P[N]:11.3f}" if N in P else ""))
Nbig = Ns[-1]
macros.update({"FactN": f"{Nbig:,}".replace(",", "\\,"), "FactDigits": f"{digits[Nbig]:,}".replace(",", "\\,"),
               "FactHybrid": f"{tab[(Nbig, 'hybrid')]:.2f}",
               "FactKara": f"{tab[(Nbig, 'karatsuba')]:.2f}"})
if Nbig in P:
    macros["FactPython"] = f"{P[Nbig]:.2f}"

text = "\n".join(summary)
print("\n" + text)
with open(os.path.join(RES, "bigint_summary.txt"), "w") as f:
    f.write(text + "\n")
with open(os.path.join(GEN, "numbers_bigint.tex"), "w") as f:
    f.write("% AUTO-GENERATED by scripts/plot_bigint.py -- do not edit by hand.\n")
    for k, v in macros.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("  wrote report/generated/numbers_bigint.tex and factorial_table.tex")
