"""
DECISIONS Sec 35.3 (1c): the quarterly chain on the quarterly mean of exp(z)
(kmv_earnings/quarterly_chain.py) -- which number of z1 points, which quantizer.

For sets a, c, d of Sec 34 (Poland; USA follows after 1b):
  * error decomposition (set c): exact X_q + exact z2 (quarterly hold), exact X +
    the z2 chain, quantized X on its true path, quantized X as a Markov chain;
  * quantizer variants, n1 = 3, 5, 7, 9 (the task's set) and 11, 13 (outside the
    set, information only), z2 = 15-point chain as before:
      log/level        Lloyd-Max cells in log X, value = log of the cell's mean X
                       (keeps E[X]; quarterly_chain.z1_quarter_chain)
      log/log          the same cells, value = the cell's mean of log X
      log/log+rescale  log/log, grid rescaled to the sample var(log X)
                       (the rule used for z2: rescale_variance)
      level/level      Lloyd-Max cells in X, value = log of the cell's mean X
  * reference = the continuous process, exact integral (Sec 34 report, 400k,
    seed 987654); chain moments as HANK sees them (sum of 4 quarters), 200k.
  * criterion (task): variances within +-5%, kurtoses within +-15%, fractions
    within +-5 pp of the process. n = 9 is repeated with a second X seed.

Usage: python scripts/qchain_explore.py      (one process, ~10 min)
Output: output/qchain/explore.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

from kmv_earnings import quarterly_chain as qc               # noqa: E402
from kmv_earnings.discretize import stationary_dist          # noqa: E402
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel  # noqa: E402

OUT = "output/qchain"
VARS = ("var_log_earns", "var_d1", "var_d5")
KURT = ("kurt_d1", "kurt_d5")
FRAC = ("frac_d1_lt_10", "frac_d1_lt_20", "frac_d1_lt_50")


def z1_variant(X, n, space, cent, rescale=False):
    v = np.log(X) if space == "log" else X
    e = qc.lloyd_max(v.ravel(), n)
    lab = np.searchsorted(e, v)
    cnt = np.bincount(lab.ravel(), minlength=n)
    if cent == "level":
        g = np.log(np.bincount(lab.ravel(), weights=X.ravel(), minlength=n) / cnt)
    else:
        g = np.bincount(lab.ravel(), weights=np.log(X).ravel(), minlength=n) / cnt
    tr = np.zeros((n, n))
    np.add.at(tr, (lab[:, :-1].ravel(), lab[:, 1:].ravel()), 1.0)
    P = tr / tr.sum(1, keepdims=True)
    pi = stationary_dist(P)
    if rescale:
        mu = pi @ g
        g = mu + (g - mu) * np.sqrt(np.log(X).var() / (pi @ (g - mu) ** 2))
    return {"grid": g, "P": P, "pi": pi, "cell_share": (cnt / cnt.sum()).tolist()}


def rel(m, T):
    return {k: (m[k] - T[k]) if k in FRAC else (m[k] / T[k] - 1) for k in MOMENT_ORDER}


def passes(r):
    return (all(abs(r[k]) <= 0.05 for k in VARS) and all(abs(r[k]) <= 0.15 for k in KURT)
            and all(abs(r[k]) <= 0.05 for k in FRAC))


def decomposition(p, T, W=100_000, Qn=44):
    X = qc.simulate_z1_quarter_means(p["lambda1"], p["beta1"], p["sigma1"], n_workers=W,
                                     n_quarters=Qn + 56, seed=7)
    rng = np.random.default_rng(3)
    lam, b, s = p["lambda2"], p["beta2"], p["sigma2"]
    z = rng.standard_normal(W) * s * np.exp(-b * rng.exponential(1 / lam, W))
    Z2 = np.empty((W, Qn))
    for q in range(Qn):                       # exact z2 at quarter starts, held in the quarter
        Z2[:, q] = z
        jump = rng.random(W) < 1 - np.exp(-lam)
        tj = rng.random(W)
        z = np.where(jump, rng.standard_normal(W) * s * np.exp(-b * (1 - tj)), z * np.exp(-b))

    def ann(Xq, Z):
        return np.log((Xq * np.exp(Z)).reshape(W, -1, 4).sum(2))

    def path(c, n_states):
        cpi = np.cumsum(c["pi"])
        st = np.minimum(np.searchsorted(cpi / cpi[-1], rng.random(W)), n_states - 1)
        cm = np.cumsum(c["P"], 1)
        out = np.empty((W, Qn))
        for q in range(Qn):
            out[:, q] = c["grid"][st]
            st = np.minimum((rng.random(W)[:, None] > cm[st]).sum(1), n_states - 1)
        return out

    res = {}
    mom = lambda y: rel(moments_from_panel(y, cross_section=True, d5_gap=4), T)
    res["exactX_exactz2"] = mom(ann(X[:, :Qn], Z2))
    res["exactX_chainz2"] = mom(ann(X[:, :Qn], path(qc.z2_chain(lam, b, s), 15)))
    for n in (5, 9):
        c = z1_variant(X, n, "log", "level")
        e = qc.lloyd_max(np.log(X).ravel(), n)
        lab = np.searchsorted(e, np.log(X[:, :Qn]))
        res[f"quantX{n}_truepath_exactz2"] = mom(ann(np.exp(c["grid"][lab]), Z2))
        res[f"markovX{n}_exactz2"] = mom(ann(np.exp(path(c, n)), Z2))
    return res


def main():
    os.makedirs(OUT, exist_ok=True)
    R = json.load(open("output/beta1_chains/report.json"))
    rep = {"criterion": "variances +-5%, kurtoses +-15%, fractions +-5 pp vs the exact process",
           "note": "n1 = 11, 13 are outside the task's set {3, 5, 7, 9}: information only"}
    variants = [("log", "level", False), ("log", "log", False), ("log", "log", True),
                ("level", "level", False)]
    for key in ("c", "d", "a"):
        p, T = R[key]["params_c"], R[key]["process_exact"]["moments"]
        c2 = qc.z2_chain(p["lambda2"], p["beta2"], p["sigma2"])
        S = {"label": R[key]["label"], "process": T, "rows": []}
        Xs = {s: qc.simulate_z1_quarter_means(p["lambda1"], p["beta1"], p["sigma1"],
                                              n_workers=100_000, n_quarters=100, seed=s)
              for s in (2027, 31)}
        lx = np.log(Xs[2027])
        lxc = lx - lx.mean()
        S["logX"] = {"sd": float(lx.std()), "ac1": float(np.mean(lxc[:, 1:] * lxc[:, :-1]) / np.mean(lxc ** 2)),
                     "pctl": dict(zip(["p1", "p5", "p50", "p95", "p99"],
                                      np.percentile(lx, [1, 5, 50, 95, 99]).tolist()))}
        for space, cent, rs in variants:
            for n in (3, 5, 7, 9, 11, 13):
                for seed in ((2027, 31) if n == 9 else (2027,)):
                    if n > 9 and not (space == "log" and cent == "level"):
                        continue
                    c1 = z1_variant(Xs[seed], n, space, cent, rs)
                    y = qc.annual_panel_hank({"1": c1, "2": c2}, n_workers=200_000, seed=seed + 1)
                    m = moments_from_panel(y, cross_section=True, d5_gap=4)
                    r = rel(m, T)
                    S["rows"].append({"quantizer": f"{space}/{cent}" + ("+rescale" if rs else ""), "n1": n,
                                      "seed": seed, "moments": m, "rel": r, "pass": passes(r),
                                      "in_task_set": n <= 9, "z1_grid": c1["grid"].tolist(),
                                      "z1_cell_share": c1["cell_share"]})
                    print(key, S["rows"][-1]["quantizer"], n, seed, "pass" if passes(r) else "FAIL",
                          " ".join(f"{k[:9]}{r[k] * 100:+.1f}" for k in MOMENT_ORDER), flush=True)
        if key == "c":
            S["decomposition"] = decomposition(p, T)
        rep[key] = S
        json.dump(rep, open(os.path.join(OUT, "explore.json"), "w"), indent=2, default=float)
    print("wrote", os.path.join(OUT, "explore.json"))


if __name__ == "__main__":
    main()
