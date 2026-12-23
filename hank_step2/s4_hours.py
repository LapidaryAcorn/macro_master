"""
DECISIONS Sec 37.3: how hours respond to the transitory (z1) and the persistent (z2)
component of the earnings chain, version A (individual hours, log productivity / adj).
All slopes are per unit of z1 or z2 of the chain BEFORE the division.
  impact   : log h(z', b, a) - log h(z, b, a) at unchanged wealth, for the moves the
             chain makes in one quarter (least squares, weights D x transition prob.)
  long run : cross-sectional regression of log h on z1 and z2 under the stationary
             distribution, i.e. after wealth has adjusted; the variance of log earnings
             then splits exactly into z1, z2, 2 cov and a residual (wealth)
Earnings slope = 1/adj + hours slope.
  python hank_step2/s4_hours.py --chain kmv|output/qchain/chain_c_n9 --x output/twoasset/val_robust.json [--na 40] [--adj 1.85]
Appends to output/twoasset/hours_response.jsonl
"""
import argparse, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M
from s4_earnings import economy
from numba import set_num_threads  # noqa
set_num_threads(1)


def components(name, e):
    """i1, i2, z1 grid, z2 grid of every combined state (log e = z1 + z2 + const)"""
    if name != 'kmv':
        g1 = np.loadtxt(os.path.join(name, 'z1_grid.txt')).ravel(); n2 = np.loadtxt(os.path.join(name, 'z2_grid.txt')).size
        i1, i2 = np.divmod(np.arange(len(e)), n2)
        L = np.log(e).reshape(len(g1), n2)
        z1, z2 = L[:, 0] - L[0, 0], L[0]
        return i1, i2, z1, z2
    # KMV publish only the sorted sums of a symmetric 3-point and an 11-point grid
    y = np.log(e) - np.log(e)[len(e) // 2]
    for d in y[y > 1e-6]:
        left, z2 = sorted(y), []
        try:                                             # the smallest remaining sum is always -d + z2
            while left:
                b = left[0] + d
                for v in (b - d, b, b + d):
                    k = int(np.argmin(np.abs(np.array(left) - v)))
                    if abs(left[k] - v) > 2e-3:
                        raise ValueError
                    left.pop(k)
                z2.append(b)
        except (ValueError, IndexError):
            continue
        if len(z2) == 11:
            z1, z2 = np.array([-d, 0, d]), np.array(z2)
            S = np.abs(y[:, None, None] - z1[None, :, None] - z2[None, None, :]).reshape(len(y), -1)
            i1, i2 = np.divmod(S.argmin(1), 11)
            assert S.min(1).max() < 2e-3 and len(set(zip(i1, i2))) == 33
            return i1, i2, z1, z2
    raise ValueError("no 3 x 11 decomposition")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--chain', required=True); ap.add_argument('--x'); ap.add_argument('--ss')
    ap.add_argument('--na', type=int, default=40); ap.add_argument('--adj', type=float, default=1.85)
    a = ap.parse_args(); t = time.time()
    P, e, pi, p, s = economy(a); i1, i2, z1, z2 = components(a.chain, e)
    D = s['D']; lh = np.log(p['e_grid'])[:, None, None] - np.log(s['c'])      # + constant
    Z1, Z2 = z1[i1], z2[i2]
    r = dict(chain=a.chain, x=a.x, na=a.na, adj=a.adj, NE=s['NE'], A=s['A'], B=s['B'])
    # impact: only one component moves. Marginal transition matrices of the components.
    at = np.empty((len(z1), len(z2)), int); at[i1, i2] = np.arange(len(e))
    Pt = P[at][:, :, at]                                                       # i1 i2 j1 j2
    w2 = pi[at] / pi[at].sum(1, keepdims=True); w1 = pi[at] / pi[at].sum(0, keepdims=True)
    P1 = np.einsum('ab,abc->ac', w2, Pt.sum(3)); P2 = np.einsum('ab,abd->bd', w1, Pt.sum(2))
    r['stay_z1'], r['stay_z2'] = (float(sum(pi[k] * Q[i[k], i[k]] for k in range(len(e)))) for Q, i in ((P1, i1), (P2, i2)))
    r['acf1_z1'], r['acf1_z2'] = (float(((pp * zz) @ Q @ zz - (pp @ zz) ** 2) / (pp @ zz ** 2 - (pp @ zz) ** 2)) for Q, zz, pp in
                                  ((P1, z1, np.bincount(i1, pi)), (P2, z2, np.bincount(i2, pi))))
    for nm, Q, zz, own in (('z1', P1, z1, i1), ('z2', P2, z2, i2)):
        num = den = 0.0
        for k in range(len(e)):
            for j in range(len(zz)):
                if j == own[k]:
                    continue
                k2 = at[j, i2[k]] if nm == 'z1' else at[i1[k], j]
                dz = zz[j] - zz[own[k]]; w = Q[own[k], j]
                num += w * dz * float((D[k] * (lh[k2] - lh[k])).sum()); den += w * dz ** 2 * float(D[k].sum())
        r[f'hours_impact_{nm}'] = num / den; r[f'earnings_impact_{nm}'] = 1 / a.adj + num / den
    # long run: regression under D; the regressors depend on the income state only
    m = D.sum((1, 2)); hb = (D * lh).sum((1, 2)) / m
    c = lambda u, v: float((m * u * v).sum() - (m * u).sum() * (m * v).sum())
    S = np.array([[c(Z1, Z1), c(Z1, Z2)], [c(Z1, Z2), c(Z2, Z2)]]); g = np.linalg.solve(S, [c(Z1, hb), c(Z2, hb)])
    ey = g + 1 / a.adj; ly = (Z1 + Z2)[:, None, None] / a.adj + lh
    vy = float((D * ly ** 2).sum() - (D * ly).sum() ** 2); vh = float((D * lh ** 2).sum() - (D * lh).sum() ** 2)
    r.update(hours_longrun_z1=g[0], hours_longrun_z2=g[1], earnings_longrun_z1=ey[0], earnings_longrun_z2=ey[1], var_z1=S[0, 0], var_z2=S[1, 1],
             var_raw=c(Z1 + Z2, Z1 + Z2), var_earnings=vy, var_log_hours=vh, part_z1=ey[0] ** 2 * S[0, 0], part_z2=ey[1] ** 2 * S[1, 1],
             part_cov=2 * ey[0] * ey[1] * S[0, 1], sec=time.time() - t)
    r['part_wealth'] = vy - r['part_z1'] - r['part_z2'] - r['part_cov']
    r = {k: (float(v) if isinstance(v, np.floating) else v) for k, v in r.items()}
    with open(os.path.join(M.ROOT, 'output', 'twoasset', 'hours_response.jsonl'), 'a') as f:
        f.write(json.dumps(r) + '\n')
    print(json.dumps(r, indent=1), flush=True)


if __name__ == '__main__':
    main()
