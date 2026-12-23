"""Grid check at given parameters: s3_grid.py nneg npos na  (KMV's own parameters, vchi 0.7232)"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M
g = dict(zip(('nneg', 'npos', 'na'), map(int, sys.argv[1:4])))
p = M.hh_params(M.ge_steady(), M.shrink(M.load_kmv_chain()),
                dict(beta=float(np.exp(-0.01272892513)), kappa0=.04383, kappa2=.40176, wedge=.0148846, vchi=.7232), **g)
t = time.time(); s = M.steady(p, tol=3e-5)
st = {**g, **M.stats(p, s), 'sec': time.time() - t, 'iters': s['iters']}
print(json.dumps(st))
open(os.path.join(M.ROOT, 'output/twoasset/grid.jsonl'), 'a').write(json.dumps(st) + '\n')
