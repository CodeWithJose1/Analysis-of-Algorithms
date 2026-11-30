"""Figures and summary for the Presentation II optimizations (bench_opt).

Usage: python3 scripts/plot_opt.py [results_dir] [figures_dir]
Writes figures/fig7..fig10, results/opt_summary.txt and
report/generated/numbers_opt.tex (LaTeX macros for the report).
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
                     "axes.grid": True, "grid.alpha": 0.3, "legend.fontsize": 6.5,
                     "lines.markersize": 3})

LABELS = {
    "pI_table": "Pres. I: iterative (table)",
    "pI_recurrence": "Pres. I: iterative (recurrence)",
    "plan_radix2": "Plan, radix-2",
    "plan_radix4": "Plan, radix-4",
    "real_radix4": "Plan, real input",
    "fft_iter_table": "Pres. I: iterative (table)",
    "fft_iter_recurrence": "Pres. I: iterative (recurrence)",
}
COLORS = {"pI_table": "C3", "pI_recurrence": "C2", "plan_radix2": "C1", "plan_radix4": "C0",
          "real_radix4": "C4", "fft_iter_table": "C3", "fft_iter_recurrence": "C2"}
ORDER = ["pI_table", "pI_recurrence", "plan_radix2", "plan_radix4", "real_radix4"]
EPS = 2.0 ** -53


def load(name):
    path = os.path.join(RES, name)
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return list(csv.DictReader(f))


def series(rows, ycol, kind=None):
    d = defaultdict(list)
    for r in rows:
        if kind is None or r.get("kind") == kind:
            d[r["method"]].append((int(r["N"]), float(r[ycol])))
    return {m: tuple(np.array(v) for v in zip(*sorted(p))) for m, p in d.items()}


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=220)
    plt.close(fig)
    print("  saved", name)


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return f"${m}\\times 10^{{{int(e)}}}$"


def const(N, t, min_n=256):
    k = N >= min_n
    return float(np.median(1e9 * t[k] / (N[k] * np.log2(N[k]))))


summary, macros = [], {}
T = series(load("opt_timing.csv"), "median_s")
Tn_rows = load("opt_timing_native.csv")
Tn = series(Tn_rows, "median_s") if Tn_rows else None

# ---------------------------------------------------------------- Fig 7: constants
fig, ax = plt.subplots()
for m in ORDER:
    N, t = T[m]
    ax.semilogx(N, 1e9 * t / (N * np.log2(N)), "o-", base=2, color=COLORS[m], label=LABELS[m])
ax.set_xlabel("N")
ax.set_ylabel(r"time / $(N\log_2 N)$  (ns)")
ax.set_title("Hidden constant of each version (-O2)")
ax.set_ylim(bottom=0)
ax.legend()
save(fig, "fig7_opt_constants")

summary.append("Hidden constant, ns per N*log2(N) (median over N >= 256), -O2:")
for m in ORDER:
    c = const(*T[m])
    summary.append(f"  {LABELS[m]:32s} {c:6.2f}")
    macros["C" + {"pI_table": "PItable", "pI_recurrence": "PIrecur", "plan_radix2": "PlanTwo",
                  "plan_radix4": "PlanFour", "real_radix4": "PlanReal"}[m]] = f"{c:.2f}"

# ---------------------------------------------------------------- Fig 8: speed-up over Pres. I
fig, ax = plt.subplots()
Nb, tb = T["pI_table"]
for m in ["pI_recurrence", "plan_radix2", "plan_radix4", "real_radix4"]:
    N, t = T[m]
    ax.semilogx(N, tb / t, "o-", base=2, color=COLORS[m], label=LABELS[m])
if Tn:
    N, t = Tn["plan_radix4"]
    ax.semilogx(N, tb / t, "s--", base=2, color=COLORS["plan_radix4"], alpha=0.6,
                label="Plan, radix-4, -O3 -march=native")
    N, t = Tn["real_radix4"]
    ax.semilogx(N, tb / t, "s--", base=2, color=COLORS["real_radix4"], alpha=0.6,
                label="Plan, real input, -O3 -march=native")
ax.axhline(1, color="k", lw=0.8)
ax.set_xlabel("N")
ax.set_ylabel("speed-up over Pres. I (table)")
ax.set_title("How much faster than Presentation I?")
ax.set_ylim(0, max(np.max(np.asarray(l.get_ydata())) for l in ax.lines) * 1.45)
ax.legend(loc="upper center", ncol=2, fontsize=5.5, framealpha=0.95)
save(fig, "fig8_opt_speedup")

def med_speed(m, src=T, min_n=256):
    N, t = src[m]
    k = N >= min_n
    return float(np.median(tb[k] / t[k]))

summary.append("\nMedian speed-up over Presentation I iterative (table), N >= 256:")
for m, key in [("pI_recurrence", "SpRecur"), ("plan_radix2", "SpPlanTwo"),
               ("plan_radix4", "SpPlanFour"), ("real_radix4", "SpPlanReal")]:
    s = med_speed(m)
    macros[key] = f"{s:.1f}"
    summary.append(f"  {LABELS[m]:32s} {s:5.2f}x")
macros["RadixFourGain"] = f"{100 * (1 - const(*T['plan_radix4']) / const(*T['plan_radix2'])):.0f}"
macros["RealGain"] = f"{const(*T['plan_radix4']) / const(*T['real_radix4']):.1f}"
summary.append(f"  radix-4 vs radix-2 plan: {macros['RadixFourGain']}% less time")
summary.append(f"  real input vs complex radix-4: {macros['RealGain']}x faster")
if Tn:
    for m, key in [("plan_radix4", "SpNativeFour"), ("real_radix4", "SpNativeReal")]:
        s = med_speed(m, Tn)
        macros[key] = f"{s:.1f}"
        summary.append(f"  {LABELS[m] + ', -O3 native':32s} {s:5.2f}x")
    macros["NativeGain"] = f"{const(*T['plan_radix4']) / const(*Tn['plan_radix4']):.2f}"
    summary.append(f"  compiler flags alone (radix-4): {macros['NativeGain']}x")

# ---------------------------------------------------------------- Fig 9: plan cost / break-even
plan = load("opt_plan.csv")
Np = np.array([int(r["N"]) for r in plan])
tp = np.array([float(r["plan_radix4_s"]) for r in plan])
N4, t4 = T["plan_radix4"]
saving = tb - t4
breakeven = tp / saving
fig, ax = plt.subplots()
ax.semilogx(Np, tp / t4, "o-", base=2, color="C0", label="plan cost / one radix-4 transform")
ax.semilogx(Np, breakeven, "s-", base=2, color="C3", label="transforms needed to pay the plan")
ax.axhline(1, color="k", lw=0.8)
ax.set_xlabel("N")
ax.set_ylabel("number of transforms")
ax.set_title("Is planning worth it?")
ax.set_ylim(bottom=0)
ax.legend()
save(fig, "fig9_plan_cost")
k = Np >= 256
macros["PlanCostRatio"] = f"{np.median(tp[k] / t4[k]):.1f}"
macros["BreakEven"] = f"{np.median(breakeven[k]):.1f}"
summary.append(f"\nPlan cost: median {macros['PlanCostRatio']} radix-4 transforms; "
               f"pays for itself after {macros['BreakEven']} transforms (vs Pres. I table)")

# ---------------------------------------------------------------- Fig 10: accuracy
E = load("opt_error.csv")
E1 = load("error.csv")  # Presentation I errors, if available
fwd = series(E, "mean_error", kind="forward")
rt = series(E, "mean_error", kind="roundtrip")
fig, (a1, a2) = plt.subplots(2, 1, figsize=(3.5, 4.8))  # one IEEE column
fig.subplots_adjust(hspace=0.45)
if E1:
    f1 = series(E1, "mean_error", kind="forward")
    r1 = series(E1, "mean_error", kind="roundtrip")
    for m in ["fft_iter_recurrence", "fft_iter_table"]:
        N, e = f1[m]
        a1.loglog(N, e, "o-", base=2, color=COLORS[m], alpha=0.5, label=LABELS[m])
        N, e = r1[m]
        a2.loglog(N, e, "o-", base=2, color=COLORS[m], alpha=0.5, label=LABELS[m])
for m in ["plan_radix2", "plan_radix4", "real_radix4"]:
    N, e = fwd[m]
    a1.loglog(N, e, "s-", base=2, color=COLORS[m], label=LABELS[m])
N, e = rt["plan_radix4"]
a2.loglog(N, e, "s-", base=2, color=COLORS["plan_radix4"], label=LABELS["plan_radix4"])
for ax in (a1, a2):
    N = ax.lines[-1].get_xdata()
    ax.loglog(N, EPS * np.log2(N), "k:", lw=1.0, base=2, label=r"$\varepsilon\log_2 N$")
    ax.set_yscale("log", base=10)
    ax.set_xlabel("N")
    ax.set_ylabel("relative L2 error")
    ax.legend()
a1.set_title("Forward error (long-double reference)")
a2.set_title("Round-trip error")
save(fig, "fig10_opt_error")
Nf, ef = fwd["plan_radix4"]
Nr, er = rt["plan_radix4"]
macros.update({"OptFwdN": f"{int(Nf[-1]):,}".replace(",", "\\,"), "OptFwdErr": sci(ef[-1]),
               "OptRtN": f"{int(Nr[-1]):,}".replace(",", "\\,"), "OptRtErr": sci(er[-1])})
summary.append(f"\nAccuracy: radix-4 forward error {ef[-1]:.2e} at N={Nf[-1]}, "
               f"round trip {er[-1]:.2e} at N={Nr[-1]}")

text = "\n".join(summary)
print("\n" + text)
with open(os.path.join(RES, "opt_summary.txt"), "w") as f:
    f.write(text + "\n")
with open(os.path.join(GEN, "numbers_opt.tex"), "w") as f:
    f.write("% AUTO-GENERATED by scripts/plot_opt.py -- do not edit by hand.\n")
    for k_, v in macros.items():
        f.write(f"\\newcommand{{\\{k_}}}{{{v}}}\n")
print("  wrote report/generated/numbers_opt.tex")
