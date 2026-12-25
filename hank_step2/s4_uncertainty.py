"""
DECISIONS Sec 37.16, step 3: 95% intervals for Poland - USA (version A, S1's parameters, GE).
  pick     prints the direction that changes the MPC difference most, e.g. "pl 0"
  report   intervals (a) Poland only, (b) Poland + USA with zero covariance; linearity and noise
           checks -> output/uncertainty/intervals.json. Exit code 3 if linearity fails (> 25%)
"""
import json, os, sys
import numpy as np
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'output'); O = os.path.join(R, 'twoasset')
Q = ('mpc_pp', 'direct_pp', 'elasticity_abs', 'elasticity_pct')


def y(n):
    d = json.load(open(os.path.join(O, n + '.json')))
    return np.array([100 * d['stats']['mpc500'], d['irf']['table7']['direct'], d['irf']['elasticity_C']])


def diff(a, b):
    u, v = y(a), y(b)
    return np.array([*(v - u), 100 * (v[2] / u[2] - 1)])


def grads():
    b = diff('U_S1', 'U_S2')
    return b, dict(pl=np.array([diff('U_S1', f'U_pl{i}') - b for i in range(6)]), us=np.array([diff(f'U_S1us{i}', f'U_S2us{i}') - b for i in range(6)]))


def pick(g):
    k = max(((c, i) for c in g for i in range(6)), key=lambda t: abs(g[t[0]][t[1], 0]))
    return k


def main(mode):
    b40, g = grads(); c, i = pick(g)
    if mode == 'pick':
        print(c, i); return 0
    b80 = diff('S1', 'S2'); full = {s: (diff('S1', f'L_pl{i}{s}') if c == 'pl' else diff(f'L_S1us{i}{s}', f'L_S2us{i}{s}')) - b80 for s in 'pm'}
    lin = g[c][i]; dev = {s: float(full[s][0] / (lin[0] * (1 if s == 'p' else -1)) - 1) for s in 'pm'}; ok = all(abs(v) <= .25 for v in dev.values())
    D = {k: json.load(open(os.path.join(R, 'uncertainty', k + '.json'))) for k in ('pl', 'us')}
    def var(k, V):                                            # gradient along the directions -> any covariance V (log parameters)
        E = np.array(D[k]['directions']).T                    # columns d_i, V_main = E E'
        Z = np.linalg.solve(E, np.array(D[k]['V_log'][V])); S = np.linalg.solve(E, Z.T)
        return np.array([g[k][:, q] @ S @ g[k][:, q] for q in range(4)])
    iv = {}
    for V in ('detrended_0.02', 'raw_0.02', 'detrended_0.05'):
        p, u = var('pl', V), var('us', V)
        iv[V] = {n: {q: dict(diff=float(b80[j]), se=float(np.sqrt(v[j])), lo=float(b80[j] - 1.96 * np.sqrt(v[j])), hi=float(b80[j] + 1.96 * np.sqrt(v[j]))) for j, q in enumerate(Q)}
                 for n, v in (('a_poland_only', p), ('b_poland_and_usa', p + u))}
    r = dict(diff80=b80.tolist(), diff40=b40.tolist(), quantities=Q, effects_1sd={k: v.tolist() for k, v in g.items()}, intervals=iv,
             linearity=dict(direction=f'{c}{i}', linear=lin.tolist(), full={s: v.tolist() for s, v in full.items()}, deviation_mpc=dev, ok=ok),
             noise_other_seed=(y('U_plseed') - y('U_S2')).tolist())
    json.dump(r, open(os.path.join(R, 'uncertainty', 'intervals.json'), 'w'), indent=1)
    print(json.dumps(r, indent=1)); return 0 if ok else 3


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
