"""
DECISIONS Sec 37.14: chains for the decompositions and stage 5, same rule as everywhere
(log cells, level values, n2 = 15). Fixed before any of their model results.
  chain_us_z1pl_n9   USA with Poland's z1        chain_us_z2pl_n9   USA with Poland's z2
      kron of the stored components of chain_usa_n9 and chain_c_n9, mean income 1
  chain_kmvproc_n9   KMV's published process (Table 4, unrounded, rates as published) by our rule
  chain_usa_n13      USA with 13 z1 cells (stage 5; Poland's chain_c_n13 exists)
  python scripts/decomp_chains.py   -> output/qchain/, output/qchain/decomp.json
"""
import json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts")); os.chdir(ROOT)
from beta1_chains import EXACT, N, SEED, YEARS, panel_stats, process_ergodic, sim_kw
from kmv_earnings import kmv_method as km, quarterly_chain as qc
from kmv_earnings.discretize import stationary_dist
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel, simulate_log_annual_earnings
from qchain_explore import rel

D = "output/qchain/chain_"


def comp(d, k):
    P = np.loadtxt(f"{D}{d}/z{k}_P.txt")
    return dict(P=P, grid=np.loadtxt(f"{D}{d}/z{k}_grid.txt"), pi=stationary_dist(P))


def join(c1, c2):
    pi = np.kron(c1["pi"], c2["pi"]); e = np.exp((c1["grid"][:, None] + c2["grid"][None, :]).ravel()); e = e / (pi @ e)
    return {"1": c1, "2": c2, "combined": dict(P=np.kron(c1["P"], c2["P"]), pi=pi, zgrid=np.log(e), egrid=e)}


def summary(ch):
    v = {k: float(ch[k]["pi"] @ (ch[k]["grid"] - ch[k]["pi"] @ ch[k]["grid"]) ** 2) for k in "12"}
    ms = [moments_from_panel(qc.annual_panel_hank(ch, n_workers=200_000, seed=2028 + i), cross_section=True, d5_gap=4) for i in range(5)]
    return dict(var_z1=v["1"], var_z2=v["2"], moments={k: float(np.mean([m[k] for m in ms])) for k in MOMENT_ORDER})


us, pl, out = "usa_n9", "c_n9", {}
R = np.loadtxt(f"{D}{us}/combined_grid.txt"); assert np.allclose(join(comp(us, 1), comp(us, 2))["combined"]["egrid"], R)   # the rule rebuilds the stored chain
KP = json.load(open("output/pol_v3_kmvmethod/replication/summary.json"))["references"]["KMV paper (parameters.txt)"]["params"]
UP = json.load(open("output/usa_exact/chosen.json"))["params_c"]
for name, make in (("us_z1pl_n9", lambda: join(comp(pl, 1), comp(us, 2))), ("us_z2pl_n9", lambda: join(comp(us, 1), comp(pl, 2))),
                   ("kmvproc_n9", lambda: qc.build_quarterly_chain(KP, 9)), ("usa_n13", lambda: qc.build_quarterly_chain(UP, 13))):
    ch = make(); qc.export_quarterly_chain(ch, D + name, "combined"); out[name] = summary(ch)
    p = {"kmvproc_n9": KP, "usa_n13": UP}.get(name)
    if p:                                                         # against the exact continuous process
        y = simulate_log_annual_earnings(p, **sim_kw(EXACT, n_workers=N, n_years_keep=YEARS, seed=SEED))
        pr = panel_stats(y, dict(km.KMV_TARGETS)); out[name].update(process=pr["moments"], process_ergodic=process_ergodic(p), rel=rel(out[name]["moments"], pr["moments"]))
    print(name, json.dumps(out[name], default=float), flush=True)
    json.dump(out, open("output/qchain/decomp.json", "w"), indent=1, default=float)
