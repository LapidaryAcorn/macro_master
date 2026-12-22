"""
DECISIONS Sec 34: tables (markdown) and the figure from output/beta1_chains/report.json.

Usage: python scripts/beta1_chains_report.py
Output: output/beta1_chains/tables.md, output/beta1_chains/fig_beta1_chains.png (+ figures/)
"""
from __future__ import annotations

import json
import os
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
OUT = "output/beta1_chains"
R = json.load(open(os.path.join(OUT, "report.json")))
T = R["targets"]
SETS = [k for k in "abcd" if k in R]
MOM = ["var_log_earns", "var_d1", "var_d5", "kurt_d1", "kurt_d5", "frac_d1_lt_10", "frac_d1_lt_20",
       "frac_d1_lt_50"]
MH = ["var y", "var Δ1", "var Δ5", "kurt Δ1", "kurt Δ5", "<0.1", "<0.2", "<0.5"]
COL = {"a": "#257de0", "b": "#f47230", "c": "#00b894", "d": "#f2a600"}
LS = {"a": "-", "b": "--", "c": "-.", "d": ":"}


def fmt(x, k=3):
    return f"{x:.{k}f}"


def objects(k):
    r = R[k]
    o = [("process, exact", r["process_exact"], r["process_exact"]["ergodic_var"])]
    if "estimation_model" in r:
        o.append(("estimation model (Euler 16 pts)", r["estimation_model"], None))
    for c in ("5x15", "3x11"):
        if f"chain_{c}" in r and "ctmc" in r[f"chain_{c}"]:
            ch = r[f"chain_{c}"]
            o.append((f"chain {c}, CTMC", ch["ctmc"], ch["ergodic_var"]))
            o.append((f"chain {c}, quarterly sum", ch["quarterly_sum"], None))
    return o


lines = []
P = lambda s="": lines.append(s)
P("## Parameters (continuous units, per quarter)\n")
P("| set | λ₁ | β₁ | σ₁ | λ₂ | β₂ | σ₂ | hl₁ (q) | hl₂ (yr) | 5×15 scale | 3×11 |")
P("|---|---|---|---|---|---|---|---|---|---|---|")
for k in SETS:
    r, p = R[k], R[k]["params_c"]
    c3 = r.get("chain_3x11", {})
    c3s = ("error: " + c3["error"][:40]) if "error" in c3 else f"f {c3['grid_fit']['f']:.3f}"
    P(f"| {r['label']} | {p['lambda1']:.4f} | {p['beta1']:.3f} | {p['sigma1']:.3f} | {p['lambda2']:.5f} | "
      f"{p['beta2']:.5f} | {p['sigma2']:.3f} | {r['half_life_1_q']:.3f} | {r['half_life_2_yr']:.2f} | "
      f"{r['chain_5x15']['scale']['scale']:.4f} | {c3s} |")
P()
for k in SETS:
    P(f"## {R[k]['label']}\n")
    P("| object | " + " | ".join(MH) + " | f | erg. z₁ | erg. z₂ | erg. total | AC1 | AC5 | AC10 |")
    P("|---" * (len(MH) + 8) + "|")
    P("| target | " + " | ".join(fmt(T[m]) for m in MOM) + " | – | – | – | – | – | – | – |")
    for name, st, ev in objects(k):
        evs = [fmt(ev[x]) for x in ("z1", "z2", "total")] if ev else ["–"] * 3
        P(f"| {name} | " + " | ".join(fmt(st["moments"][m]) for m in MOM) + f" | {st['f']:.4f} | "
          + " | ".join(evs) + " | " + " | ".join(fmt(st["autocorr"][f"lag{l}"]) for l in (1, 5, 10)) + " |")
    P()
    P("Percentiles of the 1-yr change Δ log y (pooled over 10 consecutive pairs):\n")
    P("| object | p1 | p5 | p25 | p50 | p75 | p95 | p99 | mass in (−0.01, 0] |")
    P("|---|---|---|---|---|---|---|---|---|")
    for name, st, _ in objects(k):
        P(f"| {name} | " + " | ".join(fmt(st["d1_pctl"][f"p{q}"]) for q in (1, 5, 25, 50, 75, 95, 99))
          + f" | {st['d1_cdf'][150] - st['d1_cdf'][149]:.3f} |")
    P()

# differences vs (a), 5x15 CTMC
P("## Differences vs (a): 5×15 chain as a CTMC\n")
keys = ([("m", m, h) for m, h in zip(MOM, MH)]
        + [("e", x, f"erg. {x}") for x in ("z1", "z2", "total")]
        + [("ac", l, f"AC{l}") for l in (1, 5, 10)]
        + [("p", q, f"Δ1 p{q}") for q in (1, 5, 25, 75, 95, 99)])


def val(k, kind, x):
    ch = R[k]["chain_5x15"]
    if kind == "m":
        return ch["ctmc"]["moments"][x]
    if kind == "e":
        return ch["ergodic_var"][x]
    if kind == "ac":
        return ch["ctmc"]["autocorr"][f"lag{x}"]
    return ch["ctmc"]["d1_pctl"][f"p{x}"]


P("| statistic | (a) | " + " | ".join(f"{k} − a" for k in SETS[1:]) + " | "
  + " | ".join(f"{k}/a − 1" for k in SETS[1:]) + " |")
P("|---" * (2 + 2 * (len(SETS) - 1)) + "|")
for kind, x, h in keys:
    a = val("a", kind, x)
    P(f"| {h} | {a:.3f} | " + " | ".join(f"{val(k, kind, x) - a:+.3f}" for k in SETS[1:]) + " | "
      + " | ".join(f"{val(k, kind, x) / a - 1:+.1%}" if abs(a) > 1e-3 else "–" for k in SETS[1:]) + " |")
P()
open(os.path.join(OUT, "tables.md"), "w", encoding="utf-8").write("\n".join(lines))
print("\n".join(lines))

# figure
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for k in SETS:
    st = R[k]["chain_5x15"]["ctmc"]
    ax[0].plot(st["d1_cdf_grid"], st["d1_cdf"], color=COL[k], ls=LS[k], lw=2, label=R[k]["label"])
    ax[1].plot(range(1, 11), st["autocorr_1_to_10"], color=COL[k], ls=LS[k], lw=2, marker="o", ms=4,
               label=R[k]["label"])
ax[0].set_xlim(-1.0, 1.0)
ax[0].set_xlabel("1-year change in log annual earnings")
ax[0].set_ylabel("CDF")
ax[0].set_title("Distribution of annual changes (5×15 chain, CTMC)", fontsize=10)
ax[1].set_xlabel("lag (years)")
ax[1].set_ylabel("autocorrelation of log annual earnings")
ax[1].set_title("Autocorrelation (5×15 chain, CTMC)", fontsize=10)
ax[1].set_xticks(range(1, 11))
for a in ax:
    a.grid(alpha=0.25, lw=0.6)
ax[0].legend(frameon=False, loc="upper left")
fig.tight_layout()
fp = os.path.join(OUT, "fig_beta1_chains.png")
fig.savefig(fp, dpi=160)
shutil.copy(fp, "figures/06_beta1_chains.png")
print("wrote", fp)
