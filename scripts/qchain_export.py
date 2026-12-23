"""
DECISIONS Sec 35.4: the chains used from stage 4 on. One rule, z1_quarter_chain
(log cells, level values), n1 = 9, n2 = 15, for Poland (c) baseline, (d) and (a)
robustness; plus (c) with n1 = 13 for the stage-5 check.
Moments: mean of 5 panels of 200k workers.
  python scripts/qchain_export.py  -> output/qchain/chain_<set>_n<n1>/, export.json
"""
import json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts")); os.chdir(ROOT)
from kmv_earnings import quarterly_chain as qc
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel
from qchain_explore import rel

R = json.load(open("output/beta1_chains/report.json"))
out = {}
for key, n1 in (("c", 9), ("d", 9), ("a", 9), ("c", 13)):
    ch = qc.build_quarterly_chain(R[key]["params_c"], n1)
    d = f"output/qchain/chain_{key}_n{n1}"
    qc.export_quarterly_chain(ch, d, "combined")
    T = R[key]["process_exact"]["moments"]
    ms = [moments_from_panel(qc.annual_panel_hank(ch, n_workers=200_000, seed=2028 + i), cross_section=True,
                             d5_gap=4) for i in range(5)]
    m = {k: float(np.mean([x[k] for x in ms])) for k in MOMENT_ORDER}
    r = rel(m, T)
    sd = {k: float(np.std([rel(x, T)[k] for x in ms], ddof=1)) for k in MOMENT_ORDER}   # one 200k panel
    ok = all(abs(r[k]) <= (.05 if 'frac' in k else .15 if 'kurt' in k else .07) for k in MOMENT_ORDER)
    out[f"{key}_n{n1}"] = dict(moments=m, rel=r, sd_one_panel=sd, pass_relaxed=bool(ok))
    print(key, n1, "PASS" if ok else "FAIL", " ".join(f"{r[k]*100:+.1f}({sd[k]*100:.1f})" for k in MOMENT_ORDER), flush=True)
json.dump(out, open("output/qchain/export.json", "w"), indent=1, default=float)
