"""
DECISIONS Sec 35.4 (1c, the ONE maximum-entropy attempt, user 2026-12-23):
quarterly_chain.z1_quarter_chain_maxent, n1 = 7 and 9, sets c, d, a.
Criterion relaxed by the user AFTER seeing Sec 35.3: variances +-7%, kurtoses
+-15%, fractions +-5 pp. Also: KMV's published chain as the quarterly model
sees it (P = expm(Q), annual = sum of 4 quarters).
Usage: python scripts/qchain_maxent.py   -> output/qchain/maxent.json
"""
import json, os, sys
import numpy as np
from scipy.linalg import expm
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts")); os.chdir(ROOT)
from kmv_earnings import quarterly_chain as qc
from kmv_earnings import kmv_method as km
from kmv_earnings.discretize import stationary_dist
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel
from qchain_explore import rel, VARS, KURT, FRAC

ok = lambda r: bool(all(abs(r[k]) <= .07 for k in VARS) and all(abs(r[k]) <= .15 for k in KURT)
                    and all(abs(r[k]) <= .05 for k in FRAC))
R = json.load(open("output/beta1_chains/report.json"))
rep = {"outcome": "infeasible for c and d at n1 = 7 and 9 -> fallback log/level n1 = 9 (user rule)"}
for key in "cda":
    p, T = R[key]["params_c"], R[key]["process_exact"]["moments"]
    c2 = qc.z2_chain(p["lambda2"], p["beta2"], p["sigma2"])
    rep[key] = []
    for seed in ((2027, 31) if key == 'c' else (2027,)):
        X = qc.simulate_z1_quarter_means(p["lambda1"], p["beta1"], p["sigma1"], n_workers=100_000,
                                         n_quarters=60, seed=seed)
        for n in (7, 9):
            try:
                c1 = qc.z1_quarter_chain_maxent(X, n)
            except Exception as e:
                rep[key].append({"n1": n, "seed": seed, "error": repr(e)}); print(key, n, seed, repr(e)); continue
            m = moments_from_panel(qc.annual_panel_hank({"1": c1, "2": c2}, n_workers=200_000, seed=seed + 1),
                                   cross_section=True, d5_gap=4)
            r = rel(m, T)
            rep[key].append({"n1": n, "seed": seed, "pass_relaxed": ok(r), "rel": r, "moments": m,
                             "check": c1["check"], "maxent_residual": c1["maxent_residual"],
                             "grid": c1["grid"].tolist(), "pi": c1["pi"].tolist()})
            print(key, n, seed, "PASS" if ok(r) else "FAIL", " ".join(f"{r[k]*100:+.1f}" for k in MOMENT_ORDER),
                  "res %.1e" % c1["maxent_residual"], {k: np.round(v, 3).tolist() for k, v in c1["check"].items()}, flush=True)
# KMV's published chain
d = os.path.join("..", "annual-review", "inputs", "kmv_process")
P = expm(np.loadtxt(os.path.join(d, "ymarkov_combined.txt"))); P /= P.sum(1, keepdims=True)
z = np.loadtxt(os.path.join(d, "ygrid_combined.txt")); pi = stationary_dist(P)
y = qc.annual_panel_hank({"1": {"P": P, "pi": pi, "grid": z}, "2": {"P": np.eye(1), "pi": np.ones(1), "grid": np.zeros(1)}})
m = moments_from_panel(y, cross_section=True, d5_gap=4)
rep["kmv_published"] = {"moments_quarterly_sum": m, "targets": km.KMV_TARGETS, "rel": rel(m, km.KMV_TARGETS),
                        "ergodic_var": float(pi @ (z - pi @ z) ** 2),
                        "autocorr": {str(k): float(np.corrcoef(y[:, 0], y[:, k])[0, 1]) for k in (1, 5, 10)}}
print("KMV published", {k: round(v, 3) for k, v in m.items()}, rep["kmv_published"]["ergodic_var"], rep["kmv_published"]["autocorr"])
json.dump(rep, open("output/qchain/maxent.json", "w"), indent=1, default=float)
