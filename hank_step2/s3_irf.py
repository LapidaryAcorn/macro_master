"""
Stage 3 (DECISIONS Sec 36): full steady state, IRF to KMV's monetary shock and
the decomposition by channel, on calibrated parameters.
  python hank_step2/s3_irf.py --cal output/twoasset/cal_kmv.json --out output/twoasset/val_kmv
"""
import argparse, json, os, pickle, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twoasset_kmv as M

SHOCK, ETA = -0.0025, 0.5
CHANNELS = {'direct_rb': ['rb'], 'labour_income': ['w', 'N'], 'profits': ['Pi_liq'], 'transfers': ['T'], 'ra_q': ['ra']}


def exact_clearing(ge, chain, x, tol=2e-4, **grid):
    """rho such that K + q = A exactly (the calibration only gets close); Bg := B"""
    A, r, s, pts = ge['K'] + ge['q'], x['rho'], None, []
    for _ in range(12):
        x = {**x, 'rho': r, 'beta': float(np.exp(-r))}
        p = M.hh_params(ge, chain, x, **grid)
        s = M.steady(p, s, tol=1e-6)
        g = np.log(s['A'] / A)
        if x.get('vchi'):
            x = {**x, 'vchi': x['vchi'] * s['NE'] ** 2}
        print('  clearing', r, s['A'], s['NE'], s['iters'], flush=True)
        pts.append((np.log(r), g))
        if abs(g) < tol and (not x.get('vchi') or abs(s['NE'] - 1) < tol):
            break
        k = (pts[-1][1] - pts[-2][1]) / (pts[-1][0] - pts[-2][0]) if len(pts) > 1 else -6.0
        r = float(np.exp(np.log(r) - g / k))
    # the residual gap (< 0.02%) is closed by the firm side
    ge = {**ge, 'Bg': s['B']}
    ge['G'] = ge['tau'] * (ge['w'] + ge['Pi_liq']) - ge['T'] - ge['rb'] * ge['Bg']
    return ge, p, s, x


def irf(ge, p, s, T=300, **kw):
    mode = 'ind' if p.get('vchi') else 'union'
    model = M.make_model(mode, seed={k: s[k] for k in ('Va', 'Vb')})
    inc = ['w', 'Pi_liq', 'T'] + ['N'] * (mode == 'union')
    outs = ['A', 'B', 'C', 'CHI', 'BCOST', 'NE' if mode == 'ind' else 'UCE']
    ss = M.model_ss(model, ge, p, s, **kw)
    dev = {k: float(ss[k]) for k in (*M.TARGETS[mode], 'goods_mkt', 'nkpc', 'equity') if k in ss}
    hh = next(b for b in model.blocks if b.name == 'hh')
    Jh = hh.jacobian(ss, ['rb', 'ra'] + inc, outs, T=T)
    eps = SHOCK * np.exp(-ETA * np.arange(T))
    d = model.solve_impulse_linear(ss, M.UNKNOWNS, M.TARGETS[mode], {'eps_m': eps}, Js={'hh': Jh})
    ch = {c: sum(Jh['C'][i] @ d[i] for i in v if i in ('rb', 'ra') or i in inc) for c, v in CHANNELS.items()}
    return ss, dev, Jh, d, ch


def report(ss, d, ch):
    yr = slice(0, 4)
    dr = d['r'][yr].mean()
    C = d['C'][yr].mean()
    el = lambda k: float(d[k][yr].mean() / ss[k] / dr)
    sh = {c: float(100 * v[yr].mean() / C) for c, v in ch.items()}
    # KMV's Table 7 (Decomposition.m): 'w' = wage + profits; dr in the first line is annualised
    t7 = {'dr_annual_pp': float(400 * dr), 'direct': sh['direct_rb'], 'w': sh['labour_income'] + sh['profits'],
          'T': sh['transfers'], 'ra_q': sh['ra_q']}
    return dict(table7=t7, dr_year1_pp=float(100 * dr), elasticity_Y=el('Y'), elasticity_I=el('I'), elasticity_C=el('C'),
                elasticity_C_direct=float(ch['direct_rb'][yr].mean() / ss['C'] / dr),
                share_pct={c: float(100 * v[yr].mean() / C) for c, v in ch.items()},
                share_sum=float(100 * sum(v[yr].mean() for v in ch.values()) / C),
                share_impact_pct={c: float(100 * v[0] / d['C'][0]) for c, v in ch.items()},
                goods_mkt_max_rel_C=float(np.abs(d['goods_mkt']).max() / np.abs(d['C']).max()),
                targets_max={k: float(np.abs(d[k]).max()) for k in ('ill_mkt', 'liq_mkt', 'fisher', 'wnkpc', 'lab_mkt') if k in d},
                C_impact_pct=float(100 * d['C'][0] / ss['C']))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cal', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--T', type=int, default=300); ap.add_argument('--kappaw', type=float, default=0.1)
    a = ap.parse_args()
    t = time.time()
    cal = json.load(open(a.cal)); x = cal['x']
    chain = M.load_kmv_chain()
    pk = a.out + '_ss.pkl'                      # steady state kept on disk: a rerun skips it
    if os.path.exists(pk):
        ge, p, s, x = pickle.load(open(pk, 'rb'))
    else:
        ge, p, s, x = exact_clearing(M.ge_steady(), M.shrink(chain) if 'vchi' in x else chain, x, na=cal.get('na', 40))
        pickle.dump((ge, p, s, x), open(pk, 'wb'))
    st = M.stats(p, s, full=True)
    print('steady', round(time.time() - t), json.dumps(st), flush=True)
    ss, dev, Jh, d, ch = irf(ge, p, s, a.T, kappaw=a.kappaw)
    rep = report(ss, d, ch)
    print('irf', round(time.time() - t), json.dumps(rep), json.dumps(dev), flush=True)
    json.dump(dict(x=x, ge=ge, stats=st, ss_residuals=dev, irf=rep, kappaw=a.kappaw, T=a.T), open(a.out + '.json', 'w'), indent=1)
    np.savez_compressed(a.out + '_irf.npz', **{k: d[k] for k in ('Y', 'C', 'I', 'K', 'N', 'w', 'r', 'rb', 'ra', 'q', 'T', 'pi',
                        'Pi_liq', 'A', 'B', 'goods_mkt', 'eps_m')}, **{'ch_' + k: v for k, v in ch.items()})


if __name__ == '__main__':
    main()
