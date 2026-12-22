"""
DECISIONS Sec 34.4: one-asset ARS HANK + KMV death (swap_death.py), steady
state only, on the 5 x 15 chains of Sec 34 (scripts/beta1_chains.py):
  a  output/beta1_chains/a/chain_ours_5x15   (v4, beta1 <= 1, in beta_c)
  c  output/beta1_chains/c/chain_ours_5x15   (P2 de03, beta1_c ~ 3.4)
  d  output/beta1_chains/d/chain_ours_5x15   (P2 de01, beta1_c ~ 19.3)

"fixed": one steady state per chain with the SAME household
parameters, those of the Polish swap_death run (results/swap_death_pol.json:
beta_hi, dbeta, omega), at r = 0.005, wN = 0.7 (partial equilibrium of the
household block; A is reported, not targeted). So every difference is the
chain's.
"recalibrated": (beta_hi, dbeta, omega) recalibrated per chain to A = 20,
impact labour MPC 0.20 and the SCF Lorenz curve (v4_steady_state.run, 3
starts), then the same statistics.

Reported: household assets A, mean quarterly MPC (out of a lump-sum transfer,
Jacobian impact = the population-average MPC; and from the policy function,
finite difference in cash on hand), impact labour-income MPC (the swap_death
calibration target), share at the borrowing constraint, share with assets
below one quarter's mean income, var(log c) and var(c)/E(c)^2.

Usage: python hank_step2/beta1_steady_state.py [a c d]   (sequential, 1 process)
Output: hank_step2/results/beta1_steady_state.json
"""
from __future__ import annotations
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import swap_death as sd          # chdir to annual-review + model set-up

CAL = json.load(open(os.path.join(sd.OUT, "swap_death_pol.json")))["calibration"]


def run(key, cal=None):
    t0 = time.time()
    cal = cal or CAL
    v = sd.load_chain(f"beta1_chains/{key}/chain_ours_5x15")
    par = sd.hh_calib | dict(beta_hi=cal["beta_hi"], dbeta=cal["dbeta"], omega=cal["omega"],
                             beta_ave=cal["beta_ave"])
    ss = sd.model_ha.steady_state({**par, **sd.common_params})
    t_ss = time.time() - t0
    I = ss.internals["hh_ha"]
    D, c, a_grid = I["D"], I["c"], I["a_grid"]          # (2 n_e, n_a)
    Rg = (1 + sd.hh_calib["r"]) / (1 - sd.ZETA * sd.hh_calib["annuity"])
    m = np.diff(c, axis=1) / (Rg * np.diff(a_grid))[None, :]
    m = np.concatenate([m, m[:, -1:]], axis=1)
    lc = np.log(c)
    Ec = float((D * c).sum())
    Da = D.sum(0)
    M_unw = sd.hh.jacobian(ss, inputs=["Tr_lumpsum"], outputs=["C"], T=2)["C", "Tr_lumpsum"]
    M_lab = sd.hh.jacobian(ss, inputs=["wN_aftertax"], outputs=["C"], T=2)["C", "wN_aftertax"]
    lz, _ = sd.lorenz(ss)
    R = {"chain": f"output/beta1_chains/{key}/chain_ours_5x15", "var_log_e_ergodic": v,
         "calibration": {k: cal[k] for k in ("beta_hi", "dbeta", "omega", "beta_ave")},
         "A_household": float(ss["A"]), "C": float(ss["C"]),
         "mpc_mean_quarterly_lumpsum_jac": float(M_unw[0, 0]),
         "mpc_mean_quarterly_policy": float((D * m).sum()),
         "mpc_labor_impact": float(M_lab[0, 0]),
         "frac_at_borrowing_constraint": float(Da[0]),
         "frac_below_1q_income": float(np.interp(sd.hh_calib["wN_aftertax"], a_grid, Da.cumsum())),
         "var_log_c": float((D * (lc - (D * lc).sum()) ** 2).sum()),
         "cv2_c": float((D * (c - Ec) ** 2).sum() / Ec ** 2),
         "top10_share": float(1 - lz[90]), "lorenz_vs_scf_sum": float((lz - sd.lorenz_scf).sum()),
         "timing_s": dict(steady_state=round(t_ss, 1), total=round(time.time() - t0, 1))}
    print(f"[{key}] var(log e)={v:.3f} A={R['A_household']:.2f} MPC={R['mpc_mean_quarterly_lumpsum_jac']:.3f} "
          f"HtM={R['frac_at_borrowing_constraint']:.3f} varlogc={R['var_log_c']:.3f} t={t_ss:.0f}s", flush=True)
    return R


if __name__ == "__main__":
    keys = sys.argv[1:] or ["a", "c", "d"]
    path = os.path.join(sd.OUT, "beta1_steady_state.json")
    out = json.load(open(path)) if os.path.exists(path) else {}
    import v4_steady_state as v4s
    for k in keys:
        out[k] = {"fixed": run(k)}
        # recalibrated: (beta_hi, dbeta, omega) to A = 20, labour MPC 0.20, SCF Lorenz,
        # exactly v4_steady_state.run (3 starts), then the same statistics
        rc = v4s.run(k, f"beta1_chains/{k}/chain_ours_5x15")
        out[k]["recalibrated"] = {**run(k, rc["calibration"]),
                                  "calibration_fit": {x: rc["calibration"][x] for x in ("cost", "resid", "converged")},
                                  "calibration_timing": rc["timing"]}
        json.dump(out, open(path, "w"), indent=2)
    print("wrote", path)
