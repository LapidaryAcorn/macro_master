"""
Stage 3 (DECISIONS Sec 36): calibration of the two-asset model on one income chain
to KMV Table 5. Same free parameters as KMV: rho, kappa0, kappa2, borrowing wedge
(kappa1 pinned by their formula; --free-k1 frees it), plus vchi (labour disutility)
from the normalisation of aggregate effective hours N = 1 when labour supply is
individual, as in KMV (--labour union = the sticky-wage version). Every evaluation is appended to
<out>.jsonl, so a power-off loses at most one evaluation: rerun the same command.

  python hank_step2/s3_calibrate.py --out output/twoasset/cal_kmv [--free-k1]
"""
import argparse, json, os, sys, time
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M

ALL = dict(rho=(0.0149, .003, .05), kappa0=(0.04383, .001, .5), kappa2=(0.40176, .05, 3.), wedge=(0.0148846, .0005, .1),
           kappa1=(0.48236, .02, 20.), vchi=(0.6, .05, 10.))      # start, bounds
TARGET = dict(A=2.92 * 4, B=0.26 * 4, poor_htm=.10, wealthy_htm=.20, b_neg=.15)

# the same households measured on bands, which do not depend on the grid: KMV's own steady state
# (kmv_fd.py at 40 x 40 x 10, output/twoasset/kmv_fd.json). Diagnostic only, not the user's targets.
ROBUST = dict(A=2.92 * 4, B=0.26 * 4, near_b0_a0=.2026, near_b0=.4898, b_lt_m1000=.1121)


def resid(st, ind):
    return np.array(([100 * (st['NE'] - 1)] if ind else []) + [100 * (st['A'] / TARGET['A'] - 1), 50 * (st['B'] / TARGET['B'] - 1)]
                    + [100 * (st[k] - TARGET[k]) for k in list(TARGET)[2:]])


def as_x(names, v):
    d = dict(zip(names, map(float, v)))
    d['beta'] = float(np.exp(-d['rho']))
    return d


def main():
    global TARGET
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True); ap.add_argument('--free-k1', action='store_true')
    ap.add_argument('--labour', default='ind', choices=['ind', 'union'])
    ap.add_argument('--na', type=int, default=40); ap.add_argument('--start', type=float, nargs='+'); ap.add_argument('--max-nfev', type=int, default=12)
    ap.add_argument('--robust', action='store_true')
    ap.add_argument('--chain', default='kmv', help='kmv or a directory of output/qchain')
    ap.add_argument('--targets', help='json with near_b0_a0, near_b0, b_lt_m1000 (stage 4: kmv_fd_dense.json)')
    a = ap.parse_args()
    if a.robust:
        TARGET = ROBUST
    if a.targets:
        d = json.load(open(a.targets)); TARGET = {**ROBUST, **{k: d[k] for k in ('near_b0_a0', 'near_b0', 'b_lt_m1000')}}
    ind = a.labour == 'ind'
    NAMES = ['rho', 'kappa0', 'kappa2', 'wedge'] + ['kappa1'] * a.free_k1 + ['vchi'] * ind
    n = len(NAMES)
    ge, chain = M.ge_steady(), M.load_chain(a.chain)
    if ind:
        chain = M.shrink(chain)                       # KMV: log productivity / 1.85
    cache, warm = {}, [None]
    log = a.out + '.jsonl'
    if os.path.exists(log):
        for line in open(log):
            try:
                r = json.loads(line); cache[tuple(np.round(r['v'], 12))] = r['stats']
            except ValueError:
                pass

    def f(lx):
        v = np.exp(lx); key = tuple(np.round(v, 12))
        if key not in cache:
            t = time.time()
            p = M.hh_params(ge, chain, as_x(NAMES, v), na=a.na)
            s = M.steady(p, warm[0], tol=1e-5)
            warm[0] = s
            cache[key] = st = M.stats(p, s)
            with open(log, 'a') as h:
                h.write(json.dumps(dict(v=list(map(float, v)), stats=st, sec=time.time() - t)) + '\n')
            print(np.round(v, 5), {k: round(st[k], 4) for k in (*TARGET, 'poor_htm', 'wealthy_htm', 'b_neg', 'NE', 'chi')}, s['iters'],
                  round(time.time() - t), flush=True)
        return resid(cache[key], ind)

    x0 = np.log(a.start or [ALL[k][0] for k in NAMES])
    lo, hi = (np.log([ALL[k][i] for k in NAMES]) for i in (1, 2))
    r = least_squares(f, x0, bounds=(lo, hi), diff_step=0.02, max_nfev=a.max_nfev, xtol=1e-4, ftol=1e-4)
    v = np.exp(r.x); f(r.x)
    json.dump(dict(na=a.na, chain=a.chain, labour=a.labour, names=NAMES, v=list(map(float, v)), x=as_x(NAMES, v), stats=cache[tuple(np.round(v, 12))],
                   target=TARGET, resid=list(map(float, r.fun)), status=int(r.status), message=r.message,
                   nfev=len(cache)), open(a.out + '.json', 'w'), indent=1)
    print('DONE', v, r.fun, r.message)


main()
