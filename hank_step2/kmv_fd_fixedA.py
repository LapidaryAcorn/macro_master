"""DECISIONS Sec 37.7, diagnostic: band shares in the replica of KMV's solver on dense
grids when rho is moved so that illiquid wealth stays at 2.92 x annual GDP (all other
parameters KMV's).  python hank_step2/kmv_fd_fixedA.py na nbpos nbneg
-> appends output/twoasset/kmv_fd_fixedA.jsonl"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kmv_fd as F
n = [int(x) for x in sys.argv[1:4]]; f = os.path.join(F.ROOT, 'output/twoasset/kmv_fd_fixedA.jsonl')
r, pts = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0136, []
for _ in range(7):
    F.rho = r; st, _s = F.solve(*n, verbose=False); g = float(np.log(st['A'] / 11.68)); pts.append((np.log(r), g))
    open(f, 'a').write(json.dumps(dict(grid=n, rho=r, **st)) + '\n')
    print(n, 'rho %.6f A %.3f B %.3f' % (r, st['A'] / 4, st['B'] / 4), *['%s %.1f' % (k, 100 * st[k]) for k in ('near_b0_a0', 'near_b0', 'b_lt_m1000')], round(st['sec']), flush=True)
    if abs(g) < .01:
        break
    k = (pts[-1][1] - pts[-2][1]) / (pts[-1][0] - pts[-2][0]) if len(pts) > 1 else -9.0
    r = float(np.exp(np.log(r) - np.clip(g / k, -.05, .05)))
