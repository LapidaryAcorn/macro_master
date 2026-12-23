"""Stage 3 table (DECISIONS Sec 36.4) from the result files; prints markdown."""
import json, os
D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'output', 'twoasset')
V = [json.load(open(os.path.join(D, f'val_{k}.json'))) for k in ('ind', 'union', 'robust') if os.path.exists(os.path.join(D, f'val_{k}.json'))]
S = lambda *k, m=100, d=1: [f"{m * _g(v['stats'], k):.{d}f}" for v in V]
I = lambda *k, m=1, d=1: [f"{m * _g(v['irf'], k):.{d}f}" for v in V]


def _g(x, k):
    for i in k:
        x = x[i]
    return x


P = lambda k, m=1, d=4: [f"{m * v['x'][k]:.{d}f}" for v in V]
rows = [
    ("**targets**", "", "", [""] * len(V)),
    ("illiquid / annual GDP", "2.92", "2.92 ± 5%", S('A', m=.25, d=3)),
    ("liquid / annual GDP", "0.23", "0.26 ± 5%", S('B', m=.25, d=3)),
    ("b = 0, a = 0 (%)", "10", "10 ± 3", S('poor_htm')),
    ("b = 0, a > 0 (%)", "19", "20 ± 3", S('wealthy_htm')),
    ("b < 0 (%)", "15", "15 ± 3", S('b_neg')),
    ("\\|b\\| and a ≤ $1k (%)", "20.3 (replica)", "–", S('near_b0_a0')),
    ("\\|b\\| ≤ $1k (%)", "49.0 (replica)", "–", S('near_b0')),
    ("b < −$1k (%)", "11.2 (replica)", "–", S('b_lt_m1000')),
    ("**not targeted**", "", "", [""] * len(V)),
    ("quarterly MPC, $500 (%)", "16", "12–22", S('mpc500')),
    ("liquid: top 1 / 10% (%)", "18 / 75", "–", [f"{a} / {b}" for a, b in zip(S('liquid', 'top1', d=0), S('liquid', 'top10', d=0))]),
    ("liquid: Gini", "0.86", "–", S('liquid', 'gini', m=1, d=2)),
    ("illiquid: top 1 / 10% (%)", "40 / 88", "–", [f"{a} / {b}" for a, b in zip(S('illiquid', 'top1', d=0), S('illiquid', 'top10', d=0))]),
    ("illiquid: Gini", "0.82", "–", S('illiquid', 'gini', m=1, d=2)),
    ("share adjusting (%)", "≈ 80", "–", S('share_adjusting', d=0)),
    ("transaction costs / GDP (%)", "< 4", "–", S('chi')),
    ("**Table 7** (year 1)", "", "", [""] * len(V)),
    ("change in r_b (pp p.a.)", "−0.28", "–", I('table7', 'dr_annual_pp', d=2)),
    ("elasticity of Y / I", "−3.96 / −9.43", "–", [f"{a} / {b}" for a, b in zip(I('elasticity_Y', d=2), I('elasticity_I', d=2))]),
    ("elasticity of C", "−2.93", "–", I('elasticity_C', d=2)),
    ("partial-equilibrium elasticity of C", "−0.55", "–", I('elasticity_C_direct', d=2)),
    ("direct: r_b (%)", "19", "< 40", I('table7', 'direct')),
    ("indirect: w + profits (%)", "51", "–", I('table7', 'w')),
    ("indirect: T (%)", "32", "–", I('table7', 'T')),
    ("indirect: r_a and q (%)", "−2", "–", I('table7', 'ra_q')),
    ("sum of channels (%)", "100", "100 ± 1", I('share_sum')),
    ("goods-market error / max dC", "–", "≈ 0", [f"{v['irf']['goods_mkt_max_rel_C']:.0e}" for v in V]),
    ("**parameters**", "", "", [""] * len(V)),
    ("ρ (p.a., %)", "5.1", "–", P('rho', 400, 2)),
    ("κ₀ / κ₂", "0.044 / 0.40", "–", [f"{a} / {b}" for a, b in zip(P('kappa0', 1, 3), P('kappa2', 1, 2))]),
    ("wedge (p.a., %)", "6.0", "–", P('wedge', 400, 1)),
]
if __name__ == '__main__':
    print("| | KMV model | criterion | baseline | sticky wages | bands |"[:None if len(V) == 3 else -9] + "\n" + "|---" * (3 + len(V)) + "|")
    for n, k, c, v in rows:
        print("| " + " | ".join([n, k, c, *[x.replace('-', '−') for x in v]]) + " |")
