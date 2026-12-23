"""
DECISIONS Sec 37 (after 1b): choose the USA estimate by the basin rule used for
Poland and build its quarterly chain by the same rule (log cells, level values,
n1 = 9, n2 = 15). Interior = every parameter between 1.05 x lower and 0.95 x upper bound; the best OOS f
among interior starts is the USA baseline, a better start near a bound is
recorded separately (as Poland's (d)). Fixed before the runs finished.
  python scripts/usa_chain.py  -> output/usa_exact/chosen.json,
      output/qchain/chain_usa_n9/, key usa_n9 added to output/qchain/export.json
"""
import json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts")); os.chdir(ROOT)
from beta1_chains import EXACT, N, SEED, YEARS, panel_stats, process_ergodic, sim_kw
from kmv_earnings import kmv_method as km, quarterly_chain as qc
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel, simulate_log_annual_earnings
from qchain_explore import rel


def interior(r, bounds):
    """names of the parameters near a bound (empty = interior)"""
    return [k for k, v in r["params"].items() if k in bounds and
            not 1.05 * bounds[k][0] <= v <= .95 * bounds[k][1]]


def main():
    rep = json.load(open("output/usa_exact/report.json")); runs = sorted(rep["runs"], key=lambda r: r["oos_f"])
    for r in runs:
        r["near_bound"] = interior(r, rep["bounds"])
        print(r["name"], round(r["oos_f"], 5), {k: round(v, 5) for k, v in r["params"].items()}, r["near_bound"])
    good = [r for r in runs if not r["near_bound"]]
    if not good:
        sys.exit("no interior solution: STOP")
    b = good[0]; p = b["params"]; T = dict(km.KMV_TARGETS)
    y = simulate_log_annual_earnings(p, **sim_kw(EXACT, n_workers=N, n_years_keep=YEARS, seed=SEED))
    pr = {**panel_stats(y, T), "ergodic_var": process_ergodic(p)}
    json.dump(dict(name=b["name"], params_c=p, process_exact=pr, oos_f=b["oos_f"], starts=runs,
                   near_bound_better=[r for r in runs if r["near_bound"] and r["oos_f"] < b["oos_f"]]),
              open("output/usa_exact/chosen.json", "w"), indent=1, default=float)
    ch = qc.build_quarterly_chain(p, 9); qc.export_quarterly_chain(ch, "output/qchain/chain_usa_n9", "combined")
    ms = [moments_from_panel(qc.annual_panel_hank(ch, n_workers=200_000, seed=2028 + i), cross_section=True, d5_gap=4) for i in range(5)]
    m = {k: float(np.mean([x[k] for x in ms])) for k in MOMENT_ORDER}; r = rel(m, pr["moments"])
    ok = all(abs(r[k]) <= (.05 if 'frac' in k else .15 if 'kurt' in k else .07) for k in MOMENT_ORDER)
    E = json.load(open("output/qchain/export.json"))
    E["usa_n9"] = dict(moments=m, rel=r, sd_one_panel={k: float(np.std([rel(x, pr["moments"])[k] for x in ms], ddof=1)) for k in MOMENT_ORDER}, pass_relaxed=bool(ok))
    json.dump(E, open("output/qchain/export.json", "w"), indent=1, default=float)
    print(b["name"], "chain", "PASS" if ok else "FAIL", {k: round(100 * v, 1) for k, v in r.items()})


if __name__ == "__main__":
    main()
