"""Figures and summary for step 2: best / average / worst case (bench_cases).

Usage: python3 scripts/plot_cases.py [results_dir] [figures_dir]
Writes figures/fig11..fig13, results/cases_summary.txt and
report/generated/numbers_cases.tex.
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


def load(name):
    with open(os.path.join(RES, name)) as f:
        return list(csv.DictReader(f))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=220)
    plt.close(fig)
    print("  saved", name)


summary, macros = [], {}

# ------------------------------------------------------------------ E6 inputs
rows = load("cases_input.csv")
t = defaultdict(dict)  # t[(method, N)][input] = seconds
for r in rows:
    t[(r["method"], int(r["N"]))][r["input"]] = float(r["median_s"])
Nmax = max(n for (_, n) in t)
INPUTS = ["gaussian", "zeros", "constant", "impulse", "tone", "sparse", "subnormal", "one_nan", "one_inf"]
NORMAL = INPUTS[:6]
METHODS = [("pI_table", "Pres. I (table)", "C3"), ("plan_radix4", "Plan radix-4", "C0"),
           ("real_radix4", "Plan real input", "C4"), ("plan_radix4_ftz", "Plan radix-4 + FTZ/DAZ", "C9")]
METHODS = [m for m in METHODS if (m[0], Nmax) in t]

fig, ax = plt.subplots(figsize=(3.5, 2.9))  # one IEEE column
width = 0.8 / len(METHODS)
x = np.arange(len(INPUTS))
for i, (m, label, col) in enumerate(METHODS):
    base = t[(m, Nmax)]["gaussian"]
    ratios = [t[(m, Nmax)][k] / base for k in INPUTS]
    ax.bar(x + (i - (len(METHODS) - 1) / 2) * width, ratios, width, color=col, label=label)
ax.set_yscale("log")
ax.axhline(1, color="k", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(INPUTS, rotation=40, ha="right")
ax.set_ylabel("time / time with Gaussian input")
ax.set_title(f"Same N = {Nmax}, different input content")
ax.legend(ncol=1, fontsize=5.5, loc="upper left")
save(fig, "fig11_input_cases")

summary.append(f"E6 (N={Nmax}): time relative to Gaussian input")
summary.append("  method              " + " ".join(f"{k[:9]:>9s}" for k in INPUTS))
for m, label, _ in METHODS:
    base = t[(m, Nmax)]["gaussian"]
    summary.append(f"  {m:19s} " + " ".join(f"{t[(m, Nmax)][k] / base:9.2f}" for k in INPUTS))
spread = max(max(t[(m, Nmax)][k] for k in NORMAL) / min(t[(m, Nmax)][k] for k in NORMAL)
             for m, _, _ in METHODS if m != "plan_radix4_ftz")
sub = t[("plan_radix4", Nmax)]["subnormal"] / t[("plan_radix4", Nmax)]["gaussian"]
special = max(t[(m, Nmax)][k] / t[(m, Nmax)]["gaussian"] for m, _, _ in METHODS for k in ["one_nan", "one_inf"])
macros.update({"CasesN": f"{Nmax:,}".replace(",", "\\,"), "NormalSpread": f"{spread:.2f}",
               "SubnormalSlowdown": f"{sub:.0f}", "SpecialMax": f"{special:.2f}"})
summary.append(f"  max/min over the six normal inputs: {spread:.2f}x  (data-oblivious if ~1)")
summary.append(f"  subnormal input, plan radix-4: {sub:.0f}x slower")
if ("plan_radix4_ftz", Nmax) in t:
    ftz = t[("plan_radix4_ftz", Nmax)]["subnormal"] / t[("plan_radix4", Nmax)]["gaussian"]
    macros["FtzRatio"] = f"{ftz:.2f}"
    summary.append(f"  ... with FTZ/DAZ: {ftz:.2f}x of the Gaussian time")
summary.append(f"  one NaN / one infinity: at most {special:.2f}x")

# ------------------------------------------------------------------ E7 memory
mrows = load("cases_memory.csv")
M = defaultdict(list)
for r in mrows:
    M[r["method"]].append((int(r["N"]), int(r["input_bytes"]), int(r["peak_extra_bytes"]),
                           int(r["total_alloc_bytes"])))
MEM_LABELS = [("naive_dft", "Naive DFT", "C7"), ("fft_recursive", "FFT recursive", "C1"),
              ("pI_table_inplace", "Pres. I iterative (table)", "C3"),
              ("pI_recurrence_inplace", "Pres. I iterative (recurrence)", "C2"),
              ("plan_build", "Plan construction", "C8"), ("plan_radix4_inplace", "Plan radix-4 (execute)", "C0"),
              ("real_radix4", "Plan real input", "C4"), ("bluestein", "Bluestein, N = 2^k + 1", "C5")]
fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.5, 5.0))  # one IEEE column
fig.subplots_adjust(hspace=0.45)
for m, label, col in MEM_LABELS:
    if m not in M:
        continue
    arr = np.array(sorted(M[m]))
    N, inb, peak, tot = arr.T
    a1.semilogx(N, peak / inb, "o-", base=2, color=col, label=label)
    a2.semilogx(N, tot / inb, "o-", base=2, color=col, label=label)
a1.set_title("Peak extra memory (space complexity)")
a1.set_ylabel("extra bytes / input bytes")
a2.set_title("Total bytes allocated during one call")
a2.set_ylabel("allocated bytes / input bytes")
for ax in (a1, a2):
    ax.set_xlabel("N")
    ax.set_ylim(bottom=-0.5)
handles, labels = a1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=5.5, bbox_to_anchor=(0.5, -0.13))
save(fig, "fig12_memory")

summary.append("\nE7 memory at the largest N (in units of the input size, 16 N bytes):")
for m, label, _ in MEM_LABELS:
    if m in M:
        N, inb, peak, tot = sorted(M[m])[-1]
        summary.append(f"  {label:32s} N={N:>8}  peak extra {peak / inb:6.2f}   total allocated {tot / inb:7.2f}")
def last(m):
    N, inb, peak, tot = sorted(M[m])[-1]
    return N, peak / inb, tot / inb
Nr, pr, tr = last("fft_recursive")
macros.update({"MemRecPeak": f"{pr:.1f}", "MemRecTotal": f"{tr:.1f}", "MemRecN": f"{Nr:,}".replace(",", "\\,"),
               "MemRecLog": f"{2 * math.log2(Nr):.0f}",
               "MemTablePeak": f"{last('pI_table_inplace')[1]:.2f}",
               "MemPlanBuild": f"{last('plan_build')[1]:.2f}",
               "MemPlanExec": f"{last('plan_radix4_inplace')[1]:.0f}",
               "MemBluePeak": f"{last('bluestein')[1]:.1f}"})

# ------------------------------------------------------------------ E8 octave
orows = load("cases_octave.csv")
N = np.array([int(r["N"]) for r in orows])
T = np.array([float(r["median_s"]) for r in orows])
P = np.array([int(r["is_pow2"]) for r in orows]) == 1
c = np.median(T[P] / (N[P] * np.log2(N[P])))          # seconds per N log2 N, power-of-two FFT
ratio = T / (c * N * np.log2(N))                        # cost relative to a hypothetical FFT of size N
lo = int(N[P][np.searchsorted(N[P], np.median(N))] // 2) if False else None
pow2s = sorted(N[P])
lo = pow2s[len(pow2s) // 2 - 1] if len(pow2s) >= 2 else pow2s[0]
hi = 2 * lo
inside = (N > lo) & (N < hi)


def theory(n):  # Bluestein = 3 FFTs of size M = next pow2 >= 2n-1, in units of one FFT of size n
    m = 1 << math.ceil(math.log2(2 * n - 1))
    return 3 * (m * math.log2(m)) / (n * math.log2(n))


nn = np.arange(lo + 1, hi)
th = np.array([theory(v) for v in nn])
fig, ax = plt.subplots()
ax.plot(N[inside] / lo, ratio[inside], "o", color="C5", label="measured (Bluestein)")
ax.plot(nn / lo, th, "-", color="k", lw=0.9, label=r"3 FFTs of size $M$ (theory)")
ax.plot([1, 2], [ratio[N == lo][0], ratio[N == hi][0]], "*", color="C0", ms=8, label="power of two")
ax.set_xlabel(r"position in the octave, $N / 2^k$")
ax.set_ylabel(r"time / $(c\,N\log_2N)$")
ax.set_title(f"Best, average and worst N in [{lo}, {hi}]")
ax.set_ylim(bottom=0)
ax.legend()
save(fig, "fig13_octave_cases")

r_in = ratio[inside]
th_avg = float(np.mean(th))
summary.append(f"\nE8 Bluestein in the octave [{lo}, {hi}], cost / (c N log2 N):")
summary.append(f"  worst  (N just above 2^k): measured {r_in.max():5.1f}   theory {th.max():5.1f}")
summary.append(f"  best   (N just below 2^(k+1)): measured {r_in.min():5.1f}   theory {th.min():5.1f}")
summary.append(f"  average over the octave: measured {r_in.mean():5.1f}   theory {th_avg:5.1f}")
macros.update({"OctLo": str(lo), "OctHi": str(hi),
               "OctWorst": f"{r_in.max():.1f}", "OctBest": f"{r_in.min():.1f}", "OctAvg": f"{r_in.mean():.1f}",
               "OctWorstTh": f"{th.max():.1f}", "OctBestTh": f"{th.min():.1f}", "OctAvgTh": f"{th_avg:.1f}"})

text = "\n".join(summary)
print("\n" + text)
with open(os.path.join(RES, "cases_summary.txt"), "w") as f:
    f.write(text + "\n")
with open(os.path.join(GEN, "numbers_cases.tex"), "w") as f:
    f.write("% AUTO-GENERATED by scripts/plot_cases.py -- do not edit by hand.\n")
    for k, v in macros.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print("  wrote report/generated/numbers_cases.tex")
