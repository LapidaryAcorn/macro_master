"""
Stage 4 check (DECISIONS Sec 36.6, condition 2): with log productivity divided by
1.85 and individual hours, do annual EARNINGS (w e h, sum of 4 quarters) have the
moments of the earnings chain before the division? The same simulated paths of the
income state are used for both, so the comparison has no sampling noise of its own.
Households start from the stationary distribution; survivors only, as in the chain.
  python hank_step2/s4_earnings.py --chain kmv|output/qchain/chain_c_n9 --x output/twoasset/val_robust.json [--na 40] [--adj 1.85]
Appends to output/twoasset/earnings_check.jsonl
"""
import argparse, json, os, pickle, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M
sys.path.insert(0, M.ROOT)
from kmv_earnings.simulate import MOMENT_ORDER, moments_from_panel
from numba import set_num_threads
set_num_threads(1)


def economy(a):
    """chain before the division and the steady state: --ss file of s4_run.py, or solved here at --x"""
    P, e, pi = M.load_chain(a.chain)
    if a.ss:
        _, p, s, x = pickle.load(open(a.ss, 'rb'))
        assert np.allclose(p['e_grid'], M.finish_chain(P, e ** (1 / a.adj))[1])
        a.na = len(p['a_grid']); a.x = a.ss
        return P, e, pi, p, s
    x = json.load(open(a.x))['x']
    p = M.hh_params(M.ge_steady(), M.finish_chain(P, e ** (1 / a.adj)), x, na=a.na); s = None
    for _ in range(6):                                              # vchi so that N = 1
        s = M.steady(p, s, tol=1e-5)
        if abs(s['NE'] - 1) < 2e-3:
            break
        p['vchi'] *= s['NE'] ** 2
    return P, e, pi, p, s


def pick(rng, i, w):
    return i + (rng.random(len(i)) >= w)


def simulate(p, s, e_raw, n=200_000, years=5, seed=11):
    rng = np.random.default_rng(seed)
    ib, wb = M._lott(p['b_grid'], s['b']); ia, wa = M._lott(p['a_grid'], s['a'])
    cum = np.cumsum(p['Pi'], 1); cum[:, -1] = 1
    st = np.searchsorted(np.cumsum(s['D'].ravel()), rng.random(n)).clip(0, s['D'].size - 1)
    z, i, j = np.unravel_index(st, s['D'].shape)
    raw, ern, hrs = (np.zeros((n, years)) for _ in range(3))
    for t in range(4 * years):
        c = s['c'][z, i, j]
        h = (1 - p['tau']) * p['w'] * p['e_grid'][z] / (p['vchi'] * c)
        raw[:, t // 4] += e_raw[z]; ern[:, t // 4] += p['w'] * p['e_grid'][z] * h; hrs[:, t // 4] += h
        i, j = pick(rng, ib[z, i, j], wb[z, i, j]), pick(rng, ia[z, i, j], wa[z, i, j])
        z = (cum[z] < rng.random(n)[:, None]).sum(1)
    return np.log(raw), np.log(ern), np.log(hrs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--chain', required=True); ap.add_argument('--x'); ap.add_argument('--ss')
    ap.add_argument('--na', type=int, default=40); ap.add_argument('--adj', type=float, default=1.85)
    a = ap.parse_args(); t = time.time()
    P, e, pi, p, s = economy(a)
    raw, ern, hrs = simulate(p, s, e)
    # the same without simulation: quarterly cross-section straight from the distribution
    le = 2 * np.log(p['e_grid'])[:, None, None] - np.log(s['c']); lr = np.log(e)[:, None, None] * np.ones_like(le)
    vq = lambda q: float((s['D'] * q ** 2).sum() - (s['D'] * q).sum() ** 2)
    m = lambda y: {k: float(v) for k, v in moments_from_panel(y, cross_section=True, d5_gap=4).items() if k in MOMENT_ORDER}
    r = dict(chain=a.chain, x=a.x, na=a.na, adj=a.adj, raw=m(raw), earnings=m(ern), NE=s['NE'], A=s['A'], B=s['B'],
             var_log_hours=float(hrs[:, 0].var()), corr_hours_raw=float(np.corrcoef(hrs[:, 0], raw[:, 0])[0, 1]), sec=time.time() - t,
             var_q_raw=vq(lr), var_q_earnings=vq(le), var_log_c=vq(np.log(s['c'])))
    r['level_var_ratio'] = r['earnings']['var_log_earns'] / r['raw']['var_log_earns']
    with open(os.path.join(M.ROOT, 'output', 'twoasset', 'earnings_check.jsonl'), 'a') as f:
        f.write(json.dumps(r) + '\n')
    print(a.chain, 'adj', a.adj, 'NE %.4f A/GDP %.2f' % (s['NE'], s['A'] / 4), 'sec', round(r['sec']))
    for k in MOMENT_ORDER:
        print(f"  {k:15s} chain {r['raw'][k]:8.3f}  earnings {r['earnings'][k]:8.3f}  ratio {r['earnings'][k] / r['raw'][k]:.3f}")
    print('  quarterly, exact: raw %.3f earnings %.3f ratio %.3f; var log c %.3f' % (r['var_q_raw'], r['var_q_earnings'], r['var_q_earnings'] / r['var_q_raw'], r['var_log_c']))
    print('  var log hours', r['var_log_hours'], 'corr', r['corr_hours_raw'], flush=True)


if __name__ == '__main__':
    main()
