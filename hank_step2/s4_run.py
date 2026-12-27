"""
Stage 4 (DECISIONS Sec 37): steady state, IRF and decomposition of S0-S3.
Version A = individual hours, log productivity / 1.85; version C = hours not chosen
by the household (union), chain not divided.

  own  : S0, S1, S3 -- parameters from a calibration file; rho (and vchi) are moved by
         the last < 1% so that markets clear exactly
           python hank_step2/s4_run.py own --cal output/twoasset/cal_S1_A.json --out output/twoasset/S1
  swap : S2 -- the chain changes, every household, technology and policy parameter is
         EXACTLY that of --base (its final x, Z, Bg, G, tau, union disutility)
           python hank_step2/s4_run.py swap --base output/twoasset/S1 --chain output/qchain/chain_c_n9 --out output/twoasset/S2
         writes <out>.json (general equilibrium: K, N, rb clear the markets) and
         <out>_pe.json (prices and price paths of the base)
  Sec 37.14: own --chain/--na = parameters of the calibration on another chain or a grid (rho and
  vchi re-cleared, kappa and wedge kept); swap --ge-only skips the partial-equilibrium part.
Steady states are kept in <out>_ss.pkl, GE iterations in <out>_ge.jsonl: rerun to resume.
"""
import argparse, json, os, pickle, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M
from s3_irf import CHANNELS, exact_clearing, irf, report

KEEP = ('Y', 'C', 'I', 'K', 'N', 'w', 'r', 'rb', 'ra', 'q', 'T', 'pi', 'Pi_liq', 'A', 'B', 'goods_mkt', 'eps_m')


def cached(path, make):
    if os.path.exists(path):
        return pickle.load(open(path, 'rb'))
    r = make(); pickle.dump(r, open(path + '.tmp', 'wb')); os.replace(path + '.tmp', path)
    return r


def prepared(chain, ind):
    c = M.load_chain(chain)
    return M.shrink(c) if ind else c


def swap_ge(base, chain, x, vphi, log, **grid):
    """K, N, rb such that K + q = A, B = Bg and labour supply = N; Broyden in logs."""
    ind, warm, cache = bool(x.get('vchi')), [None], {}
    if os.path.exists(log):
        for line in open(log):
            try:
                r = json.loads(line); cache[tuple(np.round(r['u'], 12))] = np.array(r['f'])
            except ValueError:
                pass

    def point(u):
        ge = M.ge_given_policy(base, float(np.exp(u[0])), float(np.exp(u[1])), float(u[2]))
        return ge, M.hh_params(ge, chain, x, **grid)

    def f(u):
        key = tuple(np.round(u, 12))
        if key not in cache:
            ge, p = point(u); s = warm[0] = M.steady(p, warm[0], tol=1e-6)
            sup = s['NE'] if ind else np.sqrt((1 - ge['tau']) * ge['w'] * s['UCE'] * ge['N'] / 1.1 / vphi)   # union FOC, frisch 1
            cache[key] = np.array([np.log(s['A'] / (ge['K'] + ge['q'])), s['B'] / ge['Bg'] - 1, np.log(sup / ge['N'])])
            with open(log, 'a') as h:
                h.write(json.dumps(dict(u=list(map(float, u)), f=list(map(float, cache[key])))) + '\n')
            print('  ge', np.round(u, 6), np.round(cache[key], 6), s['iters'], flush=True)
        return cache[key]
    u = np.array([np.log(base['K']), np.log(base['N']), base['rb']]); st = np.array([-.01, .005, -.0002])
    fu = f(u); J = np.column_stack([(f(u + np.eye(3)[k] * st[k]) - fu) / st[k] for k in range(3)])
    cap = np.array([.05, .03, .001])
    for _ in range(25):
        if np.abs(fu).max() < 2e-4:
            break
        du = -np.linalg.solve(J, fu); du *= min(1, (cap / np.maximum(np.abs(du), 1e-15)).min())
        fn = f(u + du); J += np.outer(fn - fu - J @ du, du) / (du @ du); u, fu = u + du, fn
    else:
        raise ValueError("S2 equilibrium not found")
    ge, p = point(u)
    return ge, p, M.steady(p, warm[0], tol=1e-6), x


def save(out, x, ge, p, s, ss, dev, d, ch, rep, **meta):
    st = M.stats(p, s, full=True)
    json.dump(dict(x=x, ge=ge, stats=st, ss_residuals=dev, irf=rep, C=s['C'], **meta), open(out + '.json', 'w'), indent=1)
    if d is not None:
        np.savez_compressed(out + '_irf.npz', **{k: d[k] for k in KEEP if k in d}, **{'ch_' + k: v for k, v in ch.items()})
    print(out, json.dumps(rep), 'MPC %.4f A %.3f B %.3f' % (st['mpc500'], s['A'], s['B']), json.dumps(dev), flush=True)


def pe_irf(ge, p, s, base, d, T, vphi):
    """consumption when these households face the base economy's prices and paths d"""
    ind = bool(p.get('vchi'))
    model = M.make_model('ind' if ind else 'union', seed={k: s[k] for k in ('Va', 'Vb')})
    ss = M.model_ss(model, ge, p, s, vphi=vphi)
    inp = ['rb', 'ra', 'w', 'Pi_liq', 'T'] + ['N'] * (not ind)
    Jh = next(b for b in model.blocks if b.name == 'hh').jacobian(ss, inp, ['C'], T=T)['C']
    ch = {c: sum(Jh[i] @ d[i] for i in v if i in inp) for c, v in CHANNELS.items()}
    dC = sum(ch.values()); yr = slice(0, 4); dr = d['r'][yr].mean()
    sh = {c: float(100 * v[yr].mean() / dC[yr].mean()) for c, v in ch.items()}
    return ch, dict(table7=dict(direct=sh['direct_rb'], w=sh['labour_income'] + sh['profits'], T=sh['transfers'], ra_q=sh['ra_q']),
                    elasticity_C=float(dC[yr].mean() / s['C'] / dr), elasticity_C_direct=float(ch['direct_rb'][yr].mean() / s['C'] / dr),
                    share_pct=sh, C_impact_pct=float(100 * dC[0] / s['C']))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['own', 'swap']); ap.add_argument('--out', required=True)
    ap.add_argument('--cal'); ap.add_argument('--base'); ap.add_argument('--chain'); ap.add_argument('--T', type=int, default=300)
    ap.add_argument('--na', type=int, help='own: another a grid'); ap.add_argument('--omega', type=float, help='own: share of profits to the illiquid account (default alpha)'); ap.add_argument('--ge-only', action='store_true', help='swap: no partial equilibrium')
    a = ap.parse_args(); t = time.time()
    if a.mode == 'own':
        cal = json.load(open(a.cal)); x, na, name = cal['x'], a.na or cal.get('na', 40), a.chain or cal.get('chain', 'kmv'); ind = 'vchi' in x
        ge, p, s, x = cached(a.out + '_ss.pkl', lambda: exact_clearing(M.ge_steady(omega=a.omega), prepared(name, ind), x, na=na))
        vphi = None if ind else float(M.union_vphi(ge, s))
        print('steady', round(time.time() - t), flush=True)
        ss, dev, _, d, ch = irf(ge, p, s, a.T, vphi=vphi)
        save(a.out, x, ge, p, s, ss, dev, d, ch, report(ss, d, ch), chain=name, na=na, version='A' if ind else 'C', vphi=vphi, T=a.T, cal=a.cal)
        return
    b = json.load(open(a.base + '.json')); x, na, vphi, base = b['x'], b['na'], b['vphi'], b['ge']; ind = bool(x.get('vchi'))
    chain = prepared(a.chain, ind); meta = dict(chain=a.chain, na=na, version=b['version'], vphi=vphi, T=a.T, base=a.base)
    # partial equilibrium: everything the household faces is the base economy's
    def pe():
        p = M.hh_params(base, chain, x, na=na); return p, M.steady(p, tol=1e-6)
    if not a.ge_only:
        p, s = cached(a.out + '_pe_ss.pkl', pe); d1 = np.load(a.base + '_irf.npz')
        print('pe steady', round(time.time() - t), 'A %.3f B %.3f NE %.3f' % (s['A'], s['B'], s['NE']), flush=True)
        ch, rep = pe_irf(base, p, s, base, d1, a.T, vphi)
        save(a.out + '_pe', x, base, p, s, None, {}, None, ch, rep, **meta)
    ge, p, s, x2 = cached(a.out + '_ss.pkl', lambda: swap_ge(base, chain, x, vphi, a.out + '_ge.jsonl', na=na))
    assert x2 == x
    print('ge steady', round(time.time() - t), {k: (round(base[k], 5), round(ge[k], 5)) for k in ('K', 'N', 'rb', 'ra', 'w', 'Y', 'T')}, flush=True)
    ss, dev, _, d, ch = irf(ge, p, s, a.T, vphi=vphi)
    save(a.out, x, ge, p, s, ss, dev, d, ch, report(ss, d, ch), **meta)


if __name__ == '__main__':
    main()
