"""
Stage 2 check of the household solver: KMV's own parameters, period length dt
quarters. As dt -> 0 the model should approach KMV's continuous-time steady state
(Table 5, model: A 2.92, B 0.23 of annual GDP; 0.10 / 0.19 / 0.15).
Per period: rates, income and death x dt; a flow d/dt for a time dt costs
dt Psi(d/dt), i.e. kappa1 -> kappa1 dt.   Individual labour supply and the
productivity grid shrunk as in KMV, unless 'union' / 'raw'.  usage: s3_timestep.py <1/dt> [union] [raw]
"""
import json, os, sys, time
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M

n = int(sys.argv[1]); T = 0.06; dt = 1 / n; ind = 'union' not in sys.argv
d = os.path.join(M.ROOT, "..", "annual-review", "inputs", "kmv_process")
P = expm(dt * np.loadtxt(os.path.join(d, "ymarkov_combined.txt"))); P /= P.sum(1, keepdims=True)
ch = M.finish_chain(P, np.exp(np.loadtxt(os.path.join(d, "ygrid_combined.txt"))))
ge = M.ge_steady(T=T)
if ind and 'raw' not in sys.argv:
    ch = M.shrink(ch)
p = M.hh_params(ge, ch, dict(beta=float(np.exp(-0.01272892513 * dt)), kappa0=.04383, kappa2=.40176, wedge=.0148846 * dt))
p.update(kappa1=p['kappa1'] * dt, zeta_d=p['zeta_d'] * dt, w=p['w'] * dt, Pi_liq=p['Pi_liq'] * dt, T=T * dt,
         rb=p['rb'] * dt, ra=p['ra'] * dt)
t = time.time()
s, v = None, 0.8
for k in range(6 if ind else 1):
    if ind:
        p['vchi'] = v
    s = M.steady(p, s, tol=1e-5 * dt)
    N = s['NE']
    print('  vchi', v, 'N', N, 'A', s['A'], s['iters'], round(time.time() - t), flush=True)
    if not ind or abs(N - 1) < 1e-3:
        break
    v = v * N ** 2.0
st = M.stats(p, s, full=True)
st['vchi'] = p.get('vchi')
st.update(chi=st['chi'] / dt, C=s['C'] / dt, n=n, T=T, sec=time.time() - t, iters=s['iters'])
print(json.dumps(st))
with open(os.path.join(M.ROOT, "output/twoasset/timestep.jsonl"), "a") as f:
    f.write(json.dumps(st) + "\n")
