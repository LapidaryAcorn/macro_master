"""
Stop rules of stage 4 (DECISIONS Sec 37.2, 37.8). Exit code 3 = STOP.
  own NAME          calibration criteria on the final steady state (after exact clearing) + markets;
                    S1 and S3: the three bands are only reported (Sec 37.10)
  swap NAME         markets only (S2 is not calibrated)
  verdict S1 S2     similar / different by the thresholds of 37.2, GE and PE (never stops)
  compare           conclusions of A and C (37.2): STOP if they differ
"""
import json, os, sys
O = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'output', 'twoasset')
load = lambda n: json.load(open(os.path.join(O, n + '.json')))


def own(n):
    s, t = load(n)['stats'], load('targets_s4')
    rows = [('A', s['A'] / 4, 2.92 * .95, 2.92 * 1.05), ('B', s['B'] / 4, .22, .27)]
    rows += [(k, 100 * s[k], 100 * t[k] - 3, 100 * t[k] + 3) for k in ('near_b0_a0', 'near_b0', 'b_lt_m1000')]
    ok = True
    for k, v, lo, hi in rows:
        good = lo <= v <= hi; free = k in t and k not in 'AB' and n[:2] in ('S1', 'S3'); ok &= good or free
        print(f'  {n} {k:12s} {v:8.3f}  [{lo:.3f}, {hi:.3f}] {"ok" if good else "outside, reported only" if free else "MISS"}'
              + (f'  deviation {v - (lo + hi) / 2:+.1f} pp' if k in t and k not in 'AB' else ''))
    return ok & swap(n)


def swap(n):
    d = load(n); r = dict(d['ss_residuals']); r['ill_mkt'] /= d['stats']['A']
    bad = {k: v for k, v in r.items() if not abs(v) < 1e-3}                      # steady state, relative
    g = d['irf']['goods_mkt_max_rel_C']
    print(f'  {n} markets: worst steady-state residual {max(map(abs, r.values())):.1e}, goods market in the IRF {g:.1e} of dC', bad or 'ok')
    return not bad and g < 1e-2


def diffs(a, b):
    a, b = load(a), load(b); e = a['irf']['elasticity_C']
    return dict(direct=(b['irf']['table7']['direct'] - a['irf']['table7']['direct'], 5), mpc=(100 * (b['stats']['mpc500'] - a['stats']['mpc500']), 2),
                elasticity=(100 * (b['irf']['elasticity_C'] / e - 1), 10))


def verdict(a, b):
    for lab, n in (('GE', b), ('PE', b + '_pe')):
        base = a + '_pe' if lab == 'PE' and a.startswith('X_') else a             # check: both chains at S0's prices
        d = diffs(base, n); same = all(abs(v) < lim for v, lim in d.values())
        print(f'  {base} -> {n} ({lab}):', {k: f'{v:+.2f} (limit {lim})' for k, (v, lim) in d.items()}, 'SIMILAR' if same else 'DIFFERENT')
    return True


def compare():
    A, C = diffs('S1', 'S2'), diffs('S1_C', 'S2_C'); same = lambda d: all(abs(v) < lim for v, lim in d.values())
    opp = [k for k in A if abs(A[k][0]) >= A[k][1] and abs(C[k][0]) >= C[k][1] and A[k][0] * C[k][0] < 0]
    ok = same(A) == same(C) and not opp
    print('  A vs C (GE): verdicts', same(A), same(C), 'opposite signs', opp, 'ok' if ok else 'STOP')
    return ok


if __name__ == '__main__':
    sys.exit(0 if globals()[sys.argv[1]](*sys.argv[2:]) else 3)
