"""Independent check of s4_earnings.py on KMV's own scheme (kmv_fd.py, 40x40x10):
cross-sectional variance of log earnings z h and of the earnings state before /1.85.
  python hank_step2/s4_earnings_fd.py -> output/twoasset/earnings_check_fd.json"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kmv_fd as F
st, s = F.solve(verbose=False)
lz = np.loadtxt(os.path.join(F.ROOT, "..", "annual-review", "inputs", "kmv_process", "ygrid_combined.txt")).ravel()
v = lambda x: float((s['g'] * x ** 2).sum() - (s['g'] * x).sum() ** 2)
raw = lz[None, None, :] * np.ones_like(s['h'])
r = dict(var_raw=v(raw), var_productivity=v(raw / 1.85), var_earnings=v(raw / 1.85 + np.log(s['h'])), var_log_c=v(np.log(s['c'])), A=st['A'])
r['ratio'] = r['var_earnings'] / r['var_raw']
json.dump(r, open(os.path.join(F.ROOT, 'output/twoasset/earnings_check_fd.json'), 'w'), indent=1); print('KMV scheme', r)
