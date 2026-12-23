"""Household block of the two-asset model (DECISIONS Sec 36): accounting identities,
KMV's cost function, and KMV's own scheme reproducing their Table 5."""
import os, sys
import numpy as np
import pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "hank_step2"))
M = pytest.importorskip("twoasset_kmv")
CHAIN = os.path.join(ROOT, "..", "annual-review", "inputs", "kmv_process", "ymarkov_combined.txt")
needs_chain = pytest.mark.skipif(not os.path.exists(CHAIN), reason="KMV chain not available")


def test_cost_pinned_as_in_kmv():
    k1 = M.kappa1_pinned(.04383, .40176)
    assert abs(k1 - 0.48236) < 1e-4
    # withdrawing the whole stock costs the whole stock
    assert abs(M._psi(-1.0, 1.0, .04383, k1, .40176) - 1) < 1e-9


def test_firm_side_clears():
    g = M.ge_steady()
    assert abs(g['K'] + g['q'] - 2.92 * 4) < 1e-9 and abs(g['ra'] * 4 - .057) < 1e-3
    I = g['delta'] * g['K']
    assert g['w'] + g['Pi_liq'] + g['omega'] * g['Prof'] + (g['ra'] + g['delta']) * g['K'] == pytest.approx(1)
    assert I < 1


@needs_chain
def test_household_budget_and_mass():
    p = M.hh_params(M.ge_steady(), M.shrink(M.load_kmv_chain()),
                    dict(beta=float(np.exp(-0.0155)), kappa0=.04383, kappa2=.40176, wedge=.0148846, vchi=.72))
    s = M.steady(p, tol=1e-4)
    inc = (1 - p['tau']) * (p['w'] * s['NE'] + p['Pi_liq']) + p['T'] + p['rb'] * s['B'] + p['ra'] * s['A'] - s['BCOST']
    assert s['D'].sum() == pytest.approx(1)
    assert abs(inc - s['C'] - s['CHI']) < 1e-5            # aggregate budget constraint of households
    assert (s['b'] >= p['b_grid'][0] - 1e-12).all() and (s['a'] >= 0).all()


@needs_chain
def test_kmv_scheme_reproduces_table5():
    import kmv_fd
    st, _ = kmv_fd.solve(verbose=False)
    assert abs(st['A'] / 4 - 2.92) < .01 and abs(st['B'] / 4 - .23) < .005
    assert abs(st['poor_htm'] - .10) < .005 and abs(st['wealthy_htm'] - .19) < .005 and abs(st['b_neg'] - .15) < .005
