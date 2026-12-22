"""
DECISIONS Sec 34: does the discretized process (what goes to HANK) depend on
beta1?  No new estimation; one process.

Four parameter sets, all in continuous-time rates (beta_c, lambda_c, per quarter):
  a  v4 baseline, beta1 <= 1 (Sec 32), converted to beta_c, lambda_c (Sec 33.4)
  b  A1 v4_nob de04, Euler (Sec 33.2), converted
  c  P2 exact integral, de03 (basin beta1_c ~ 3.4)
  d  P2 exact integral, de01 (beta1_c ~ 19.3, the OOS canonical)

For each set:
  * our 5 x 15 chain, the build_chains procedure of scripts/pol_v4.py unchanged
    (km.our_chain_kmv_design: conditional-mean grid, analytic per-component
    variance rescale, one global scale to the continuous process's var(log y),
    here the EXACT continuous process (exact_sim, M = 1, 400k, seed 4242), as
    P2's finalize did for d);
  * KMV's 3 x 11 procedure (km.kmv_discretize) where it can be built;
  * panels, 400k workers, 11 years from the ergodic distribution:
      - chain as an exact CTMC (exponential holding times of the combined
        generator Q, annual income = integral of exp(z) over the year);
      - chain as HANK sees it (quarterly P, annual = sum of 4 quarters) -- reference;
      - the continuous process, exact integral (exact_sim, M = 1);
      - for a, b also the estimation model (Euler 4/q, 16-point sum, Euler units).
  * 8 moments vs targets (KMV design: one cross-section, 4-yr gap), ergodic
    variance (z1, z2, total), autocorrelation of annual log y at lags 1, 5, 10
    (corr of year 0 and year k), percentiles of the 1-yr change (pooled over the
    10 consecutive pairs of the stationary panel).

Usage: python scripts/beta1_chains.py      (one process, ~10 min)
Output: output/beta1_chains/{report.json, <set>/chain_ours_5x15, <set>/chain_kmv_3x11}
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from numba import njit

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
os.chdir(ROOT)

import pol_v4 as pv                                          # noqa: E402
from kmv_earnings import kmv_method as km                    # noqa: E402
from kmv_earnings.discretize import (export_chain, simulate_discrete_panel,  # noqa: E402
                                     theoretical_stationary_var)
from kmv_earnings.simulate import (MOMENT_ORDER, moments_from_panel,  # noqa: E402
                                   simulate_log_annual_earnings)

OUT = "output/beta1_chains"
N = 400_000
YEARS = 11
SEED = 987654
PCTL = [1, 5, 25, 50, 75, 95, 99]
LAGS = [1, 5, 10]
EXACT = dict(pv.BASE_SIM, kmv_euler=False, exact_integral=True, steps_per_quarter=1)
EULER = dict(pv.BASE_SIM)


def sim_kw(base, **kw):
    s = {k: v for k, v in base.items() if k not in ("cross_section", "d5_gap")}
    s.update(kw)
    return s


def load_sets():
    base = json.load(open("output/pol_v4/estimate/params.json"))
    de04 = json.load(open("output/pol_v4_nob/pl/params.json"))
    de03 = json.load(open("output/pol_v4_nob/pl_exact/runs/de03.json"))["params"]
    de01 = json.load(open("output/pol_v4_nob/pl_exact/params.json"))
    return {
        "a": dict(label="(a) v4, β₁ ≤ 1", p_c=pv.to_cont(base), p_est=base, est="euler"),
        "b": dict(label="(b) A1 de04 (Euler)", p_c=pv.to_cont(de04), p_est=de04, est="euler"),
        "c": dict(label="(c) P2 de03", p_c=dict(de03), p_est=dict(de03), est="exact"),
        "d": dict(label="(d) P2 de01", p_c=dict(de01), p_est=dict(de01), est="exact"),
    }


# ------------------------------------------------------------- exact CTMC --

@njit(cache=True)
def _ctmc_panel(rate, cumjump, ez, cpi, n_workers, n_years, seed):
    np.random.seed(seed)
    out = np.empty((n_workers, n_years))
    n_states = rate.shape[0]
    n_events = 0
    for w in range(n_workers):
        u = np.random.random()
        s = 0
        while s < n_states - 1 and u > cpi[s]:
            s += 1
        t = 0.0
        year = 0
        flow = 0.0
        while year < n_years:
            t_next = t - np.log(np.random.random()) / rate[s]
            while year < n_years and t_next >= 4.0 * (year + 1):
                flow += ez[s] * (4.0 * (year + 1) - t)
                out[w, year] = np.log(flow)
                flow = 0.0
                t = 4.0 * (year + 1)
                year += 1
            if year >= n_years:
                break
            flow += ez[s] * (t_next - t)
            t = t_next
            u = np.random.random()
            j = 0
            while j < n_states - 1 and u > cumjump[s, j]:
                j += 1
            s = j
            n_events += 1
    return out, n_events


def ctmc_panel(disc, n_workers=N, n_years=YEARS, seed=SEED):
    """Log annual earnings of the chain simulated exactly as a continuous-time
    Markov chain with the combined generator Q (time unit = quarter)."""
    c = disc["combined"]
    Q, z, pi = c["Q"], c["zgrid"], c["pi"]
    rate = -np.diag(Q).copy()
    assert (rate > 0).all()
    J = Q / rate[:, None]
    np.fill_diagonal(J, 0.0)
    assert (J >= -1e-12).all() and np.allclose(J.sum(1), 1.0)
    cj = np.cumsum(np.clip(J, 0.0, None), axis=1)
    cj /= cj[:, -1:]
    cpi = np.cumsum(pi) / pi.sum()
    y, ne = _ctmc_panel(rate, cj, np.exp(z), cpi, n_workers, n_years, seed)
    return y, {"events_per_worker_year": ne / n_workers / n_years,
               "mean_exit_rate_per_q": float(pi @ rate)}


# ------------------------------------------------------------------ stats --

def panel_stats(y, targets):
    m = moments_from_panel(y, cross_section=True, d5_gap=4)
    d1 = (y[:, 1:] - y[:, :-1]).ravel()
    ac = {f"lag{k}": float(np.corrcoef(y[:, 0], y[:, k])[0, 1]) for k in LAGS}
    ac_all = [float(np.corrcoef(y[:, 0], y[:, k])[0, 1]) for k in range(1, y.shape[1])]
    return {"moments": m,
            "rel_err": {k: m[k] / targets[k] - 1.0 for k in MOMENT_ORDER},
            "f": pv.f_obj(m, targets, km.KMV_WEIGHTS),
            "autocorr": ac, "autocorr_1_to_10": ac_all,
            "d1_pctl": {f"p{q}": float(v) for q, v in zip(PCTL, np.percentile(d1, PCTL))},
            "d1_cdf_grid": np.linspace(-1.5, 1.5, 301).tolist(),
            "d1_cdf": np.searchsorted(np.sort(d1), np.linspace(-1.5, 1.5, 301),
                                      side="right").astype(float).__truediv__(d1.size).tolist()}


def process_ergodic(p):
    v1 = theoretical_stationary_var(p["lambda1"], p["beta1"], p["sigma1"], True)
    v2 = theoretical_stationary_var(p["lambda2"], p["beta2"], p["sigma2"], True)
    return {"total": v1 + v2, "z1": v1, "z2": v2}


def one_set(key, s, targets):
    t0 = time.time()
    p = s["p_c"]
    R = {"label": s["label"], "params_c": p, "params_est": s["p_est"],
         "half_life_1_q": float(np.log(2) / (p["beta1"] + p["lambda1"])),
         "half_life_2_yr": float(np.log(2) / (p["beta2"] + p["lambda2"]) / 4)}
    od = os.path.join(OUT, key)

    # continuous process, exact integral
    y = simulate_log_annual_earnings(p, **sim_kw(EXACT, n_workers=N, n_years_keep=YEARS, seed=SEED))
    R["process_exact"] = {**panel_stats(y, targets), "ergodic_var": process_ergodic(p)}
    if s["est"] == "euler":
        y = simulate_log_annual_earnings(s["p_est"], **sim_kw(EULER, n_workers=N, n_years_keep=YEARS,
                                                                seed=SEED))
        R["estimation_model"] = {**panel_stats(y, targets), "sim": "Euler 4/q, Euler units"}
    print(f"[{key}] process done {time.time() - t0:.0f}s", flush=True)

    chains = {}
    disc, info = km.our_chain_kmv_design(p, sim_kwargs=dict(EXACT, n_workers=N, seed=4242),
                                         reset_jumps=True)
    chains["5x15"] = (disc, {"scale": info})
    try:
        t1 = time.time()
        d3, i3 = km.kmv_discretize(p, targets)
        chains["3x11"] = (d3, {"grid_fit": {k: i3[k] for k in ("widths", "gridpars", "f")},
                               "wall_s": time.time() - t1})
    except ValueError as e:
        R["chain_3x11"] = {"error": str(e)}
    for name, (disc, info) in chains.items():
        d = os.path.join(od, "chain_ours_5x15" if name == "5x15" else "chain_kmv_3x11")
        os.makedirs(d, exist_ok=True)
        export_chain(disc, d)
        yc, ev = ctmc_panel(disc)
        yq = simulate_discrete_panel(disc, n_workers=N, n_years_keep=YEARS, lifecycle=False, seed=SEED)
        Q1 = disc["1"]["Q"]
        R[f"chain_{name}"] = {**info, "ergodic_var": km.chain_ergodic_var(disc),
                              "ctmc": {**panel_stats(yc, targets), **ev},
                              "quarterly_sum": panel_stats(yq, targets),
                              "z1_grid": disc["1"]["grid"].tolist(),
                              "z1_pi": disc["1"]["pi"].tolist(),
                              "z1_exit_rates": (-np.diag(Q1)).tolist(),
                              "I_plus_dtQ_min": float(min((np.eye(len(disc[c]["grid"])) + 0.25 * disc[c]["Q"]).min()
                                                          for c in ("1", "2")))}
        print(f"[{key}] chain {name} done {time.time() - t0:.0f}s "
              f"erg={R[f'chain_{name}']['ergodic_var']['total']:.3f}", flush=True)
    R["wall_s"] = time.time() - t0
    return R


def main():
    os.makedirs(OUT, exist_ok=True)
    targets = pv.load_targets()
    sets = load_sets()
    only = sys.argv[1:] or list(sets)
    path = os.path.join(OUT, "report.json")
    rep = json.load(open(path)) if os.path.exists(path) else {}
    rep["targets"] = targets
    rep["design"] = dict(n_workers=N, years=YEARS, seed=SEED, exact_M=1, pctl=PCTL, lags=LAGS)
    for k in only:
        rep[k] = one_set(k, sets[k], targets)
        json.dump(rep, open(path, "w"), indent=2, default=float)
    print("wrote", path)


if __name__ == "__main__":
    main()
