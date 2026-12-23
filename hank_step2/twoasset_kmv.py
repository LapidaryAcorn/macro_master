"""
DECISIONS Sec 36 / STEP2_LOG S8: the two-asset HANK of
sequence_jacobian.examples.two_asset moved towards KMV (2018).

Unit of time: a quarter. Unit of account: quarterly output, Y = 1.

Household (HetBlock `hh`, states e x b x a), beginning-of-period (b, a):
  c + b' + a' + Psi(d, a) = y(e) + Rb(b) b + Ra a,   d = a' - Ra a,
  Psi(d, a) = kappa0 |d| + kappa1^(-kappa2)/(1+kappa2) |d|^(1+kappa2) amax^(-kappa2),
  amax = max(a, abar)                                (KMV, Procedures.f90 l. 58-79)
  Rb = (1+rb)/(1-zeta) for b >= 0, (1+rb+wedge)/(1-zeta) for b < 0;
  Ra = (1+ra)/(1-zeta); effective discount factor beta (1-zeta);
  b' >= bmin, a' >= 0; the dead are replaced at b = a = 0 with the same e
  (KMV, StationaryDistribution.f90 l. 108).
  y(e) = [(1-tau) (w N + (1-omega) Pi)] e + T.
With individual labour supply (labour='ind', KMV: separable, Frisch 1, eis 1)
hours are h = (1-tau) w e u'(c) / vchi and the wage clears the labour market;
with labour='union' (the SSJ example) all supply N and wages are sticky.
Solved by EGM in b with an exact treatment of both kinks:
  * the inaction region d = 0 of the linear cost: for every (e, b', a) the
    marginal-value ratio at a' = Ra a is compared with 1 -/+ kappa0, otherwise a
    one-dimensional root is solved with the one-sided marginal cost;
  * the borrowing-rate kink: the liquid grid has two points at zero, -EPS and 0,
    so the marginal value of b' jumps there and households bunch at b' = 0.
  * at b' = bmin the first-order condition for a' is solved directly.
"""
from __future__ import annotations

import os
import numpy as np
from numba import config as _nbc, njit, prange, set_num_threads
from scipy.linalg import expm

import sequence_jacobian as sj
from sequence_jacobian import simple, solved, create_model
from sequence_jacobian.blocks.het_block import HetBlock
from sequence_jacobian.blocks.support.het_support import (
    PolicyLottery2D, ForwardShockablePolicyLottery2D, lottery_2d)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
set_num_threads(min(2, _nbc.NUMBA_NUM_THREADS))                # the machine powers off under load: never more than two
EPS = 1e-5
LTAU = 15.0                       # KMV: tax on a near the top of the grid (see gross_a)
ZETA = 1 / 180
USD = 1 / (115_000 / 4)          # one dollar in units of quarterly output (KMV: 115,000 a year)


# ---------------------------------------------------------------- household --

def gross_a(ag, ra, zeta_d):
    """a before the deposit, and its derivative. KMV (IterateBellman.f90 l. 17) add
    a tax ltau0 a^ltau that makes the drift of a zero at the top of the grid; it is
    a numerical device with no effect where there are households."""
    r = (1 + ra) / (1 - zeta_d) - 1
    x = (ag / (0.999 * ag[-1])) ** (LTAU - 1)
    return ag + r * ag * (1 - x), 1 + r * (1 - LTAU * x)


@njit(cache=True)
def _cons(R, kl):
    """c + (all other uses) = R + kl / c, i.e. labour income after tax is kl/c"""
    return R if kl == 0 else 0.5 * (R + np.sqrt(R * R + 4 * kl)) if R > 0 else 2 * kl / (np.sqrt(R * R + 4 * kl) - R)


@njit(cache=True)
def _psi(d, at, k0, k1, k2):
    x = abs(d)
    return k0 * x + k1 ** (-k2) / (1 + k2) * x ** (1 + k2) * at ** (-k2)


@njit(cache=True)
def _psi_d(d, at, k0, k1, k2):
    if d > 0:
        return k0 + (d / (k1 * at)) ** k2
    return -k0 - (-d / (k1 * at)) ** k2


@njit(cache=True)
def _lin(x, g, v):
    """linear interpolation, flat outside; g increasing"""
    n = len(g)
    if x <= g[0]:
        return v[0]
    if x >= g[n - 1]:
        return v[n - 1]
    i = np.searchsorted(g, x) - 1
    w = (x - g[i]) / (g[i + 1] - g[i])
    return v[i] + w * (v[i + 1] - v[i])


@njit(cache=True)
def _gap(ap, a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con):
    """marginal value of one more unit of a' over its marginal cost.
    con = False: W_a/W_b - 1 - Psi_d;  con = True: W_a/u'(c) - 1 - Psi_d with c
    from the budget (res = resources before a' and Psi)."""
    d = ap - a0
    if con:
        c = _cons(res - ap - _psi(d, at, k0, k1, k2), kl)
        if c <= 0:
            return -1e6 if d >= 0 else -1e3
        r = _lin(ap, ag, wa) * c ** (1 / eis)
    else:
        r = _lin(ap, ag, wa) / _lin(ap, ag, wb)
    return r - 1 - _psi_d(d, at, k0, k1, k2)


@njit(cache=True)
def _choose_a(a, a0, abar, res, kl, wa, wb, ag, k0, k1, k2, eis, con):
    """optimal a' and the effective marginal value m = 1 + Psi_d (W_a over the
    marginal utility inside the inaction region)."""
    at = max(a, abar)
    n = len(ag)
    if con:
        c0 = _cons(res - a0, kl)
        r0 = _lin(a0, ag, wa) * c0 ** (1 / eis) if c0 > 0 else 0.0
    else:
        r0 = _lin(a0, ag, wa) / _lin(a0, ag, wb)
    if a0 >= ag[n - 1] and r0 >= 1 - k0:
        return ag[n - 1], min(r0, 1 + k0)
    if r0 > 1 + k0:
        lo = a0
        i = np.searchsorted(ag, a0, side='right')
        while i < n and _gap(ag[i], a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con) > 0:
            lo = ag[i]
            i += 1
        if i == n:
            return ag[n - 1], 1 + _psi_d(ag[n - 1] - a0, at, k0, k1, k2)
        hi = ag[i]
        up = True
    elif r0 < 1 - k0:
        if a0 <= 0:
            return 0.0, 1 - k0
        hi = a0
        i = np.searchsorted(ag, a0, side='left') - 1
        while i >= 0 and _gap(ag[i], a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con) < 0:
            hi = ag[i]
            i -= 1
        if i < 0:
            return ag[0], 1 + _psi_d(ag[0] - a0, at, k0, k1, k2)
        lo = ag[i]
        up = False
    else:
        return a0, r0
    # root of a decreasing function on [lo, hi], Illinois; the end at a0 uses the one-sided cost
    flo = (r0 - 1 - k0) if (up and lo == a0) else _gap(lo, a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con)
    fhi = (r0 - 1 + k0) if (not up and hi == a0) else _gap(hi, a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con)
    side = 0
    x = lo
    for it in range(100):
        x = 0.5 * (lo + hi) if (it % 4 == 3 or fhi < -1e2) else (lo * fhi - hi * flo) / (fhi - flo)
        f = _gap(x, a0, at, res, kl, wa, wb, ag, k0, k1, k2, eis, con)
        if abs(f) < 1e-12 or hi - lo < 1e-13 * (1 + hi):
            break
        if f > 0:
            lo, flo = x, f
            if side == 1:
                fhi *= 0.5
            side = 1
        else:
            hi, fhi = x, f
            if side == -1:
                flo *= 0.5
            side = -1
    return x, 1 + _psi_d(x - a0, at, k0, k1, k2)


@njit(cache=True, parallel=True)
def _step(Va_p, Vb_p, ag, bg, y, kl, bb, Rpos, Rneg, ga, dga, k0, k1, k2, abar, eis):
    nz, nb, na = Va_p.shape
    Va = np.empty((nz, nb, na)); Vb = np.empty((nz, nb, na))
    A = np.empty((nz, nb, na)); B = np.empty((nz, nb, na)); C = np.empty((nz, nb, na))
    for z in prange(nz):
        be = np.empty(nb); ae = np.empty(nb); me = np.empty(nb)
        for j in range(na):
            a = ag[j]
            a0 = ga[j]
            at = max(a, abar)
            for k in range(nb):
                wa = bb * Va_p[z, k]
                wb = bb * Vb_p[z, k]
                ap, m = _choose_a(a, a0, abar, 0.0, kl[z], wa, wb, ag, k0, k1, k2, eis, False)
                c = _lin(ap, ag, wb) ** (-eis)
                x = c + ap + _psi(ap - a0, at, k0, k1, k2) - y[z] - kl[z] / c - a0 + bg[k]
                be[k] = x / Rpos if x >= 0 else x / Rneg
                ae[k] = ap
                me[k] = m
            for i in range(nb):
                b = bg[i]
                Rb = Rpos if b >= 0 else Rneg
                if b <= be[0]:
                    bp = bg[0]
                    ap, m = _choose_a(a, a0, abar, y[z] + Rb * b + a0 - bp, kl[z], bb * Va_p[z, 0],
                                      bb * Vb_p[z, 0], ag, k0, k1, k2, eis, True)
                else:
                    bp = _lin(b, be, bg)
                    ap = _lin(b, be, ae)
                    m = _lin(b, be, me)
                d = ap - a0
                if abs(d) < 1e-12:
                    d = 0.0
                c = max(_cons(y[z] + Rb * b + a0 - bp - ap - _psi(d, at, k0, k1, k2), kl[z]), 1e-8)
                uc = c ** (-1 / eis)
                pa = -k2 / (1 + k2) * k1 ** (-k2) * abs(d) ** (1 + k2) * at ** (-k2 - 1) if a > abar else 0.0
                A[z, i, j] = ap; B[z, i, j] = bp; C[z, i, j] = c
                Va[z, i, j] = (dga[j] * m - pa) * uc
                Vb[z, i, j] = Rb * uc
    return Va, Vb, A, B, C


def hh_init(y, kl, b_grid, a_grid, eis):
    y = y + np.sqrt(kl)
    c = np.maximum(0.05 * (a_grid + np.maximum(b_grid, 0)[:, None]) + 0.9 * y[:, None, None], 1e-3)
    uc = c ** (-1 / eis)
    return 1.01 * uc, 1.005 * uc


def _hh(Va_p, Vb_p, a_grid, b_grid, e_grid, y, kl, beta, eis, rb, ra, wedge, kappa0, kappa1, kappa2, abar,
        zeta_d):
    s = 1 - zeta_d
    Va, Vb, a, b, c = _step(Va_p, Vb_p, a_grid, b_grid, y, kl, beta * s, (1 + rb) / s, (1 + rb + wedge) / s,
                            *gross_a(a_grid, ra, zeta_d), kappa0, kappa1, kappa2, abar, eis)
    uce = e_grid[:, None, None] * c ** (-1 / eis)
    return Va, Vb, a, b, c, uce


def costs(a, b_grid, a_grid, ra, wedge, kappa0, kappa1, kappa2, abar, zeta_d):
    """transaction cost chi and the borrowing wedge paid (financial services)"""
    d = a - gross_a(a_grid, ra, zeta_d)[0]
    x = np.abs(d)
    chi = kappa0 * x + kappa1 ** (-kappa2) / (1 + kappa2) * x ** (1 + kappa2) \
        * np.maximum(a_grid, abar) ** (-kappa2)
    bcost = wedge / (1 - zeta_d) * np.maximum(-b_grid, 0)[None, :, None] * np.ones_like(a)
    return chi, bcost


def income(e_grid, tau, w, N, Pi_liq, T):
    y = (1 - tau) * (w * N + Pi_liq) * e_grid + T
    kl = 0 * e_grid
    return y, kl


def income_ind(e_grid, tau, w, Pi_liq, T, vchi):
    y = (1 - tau) * Pi_liq * e_grid + T
    kl = ((1 - tau) * w * e_grid) ** 2 / vchi
    return y, kl


def labour(c, kl, tau, w):
    """effective hours e h"""
    ne = kl[:, None, None] / c / ((1 - tau) * w)
    return ne


# death in the law of motion (the 2-D analogue of death.py, incl. its Jacobian fix)

class DeathLottery2D(PolicyLottery2D):
    def _setd(self, zeta, ib0):
        self.zeta, self.ib0 = float(zeta), int(ib0)
        return self

    def forward(self, D):
        out = (1 - self.zeta) * super().forward(D)
        out[:, self.ib0, 0] += self.zeta * D.sum(axis=(1, 2))
        return out

    def expectation(self, X):
        return (1 - self.zeta) * super().expectation(X) + self.zeta * X[:, self.ib0, 0][:, None, None]

    def forward_shockable(self, Dss):
        return ShockableDeathLottery2D(self.i1.reshape(self.shape), self.pi1.reshape(self.shape),
                                       self.i2.reshape(self.shape), self.pi2.reshape(self.shape),
                                       self.grid1, self.grid2, Dss)._setd(self.zeta, self.ib0)


class ShockableDeathLottery2D(DeathLottery2D, ForwardShockablePolicyLottery2D):
    def __init__(self, i1, pi1, i2, pi2, grid1, grid2, Dss):
        ForwardShockablePolicyLottery2D.__init__(self, i1, pi1, i2, pi2, grid1, grid2, Dss)

    def forward_shock(self, da):
        return (1 - self.zeta) * ForwardShockablePolicyLottery2D.forward_shock(self, da)


class HetBlockDeath2D(HetBlock):
    zeta_death = ZETA
    seed = {}

    def backward_steady_state(self, ss, tol=1e-8, maxit=5000):
        """converged Va, Vb come from `steady` through self.seed: one step gives the policies"""
        ss = {**ss, **self.seed}
        exog = self.make_exog_law_of_motion(ss)
        for k in self.backward:
            ss[k + '_p'] = exog.expectation(ss.pop(k))
        ss.update(self.backward_fun(ss))
        for k in self.backward:
            del ss[k + '_p']
        return ss

    def forward_steady_state(self, ss, tol=None, maxit=None):
        """GMRES instead of iterating (zeta = 1/180 makes iteration slow)"""
        from sequence_jacobian.utilities.discretize import stationary
        q = dict(Pi=ss['Pi'], b_grid=ss['b_grid'], a_grid=ss['a_grid'], zeta_d=ss['zeta_d'],
                 pi_e=stationary(ss['Pi']))
        assert abs(ss['zeta_d'] - self.zeta_death) < 1e-15
        D, _ = distribution(q, ss['a'], ss['b'], None, rtol=1e-12)
        return self.make_endog_law_of_motion(ss).forward(D), D

    def _jacobian(self, ss, inputs, outputs, T, h=1E-4, twosided=False):
        """as in HetBlock, but the expectation vectors are built one output at a time:
        with 135 x 51 x 80 states and T = 300 each set takes 1.3 GB"""
        from sequence_jacobian.blocks.support.law_of_motion import CombinedTransition
        from sequence_jacobian.classes import JacobianDict
        ss = self.extract_ss_dict(ss)
        outputs = self.M_outputs.inv @ outputs
        exog, endog = self.make_exog_law_of_motion(ss), self.make_endog_law_of_motion(ss)
        dback, dhin, dhout = self.jac_backward_prelim(ss, h, exog, twosided)
        law = CombinedTransition([exog, endog]).forward_shockable(ss['Dbeg'])
        by_out = {k: exog.expectation_shockable(ss[k]) for k in outputs | self.backward}
        Y, D = {}, {}
        for i in inputs:
            Y[i], D[i] = self.backward_fakenews(i, outputs, T, dback, dhin, dhout, law, by_out)
        J = {}
        for o in outputs:
            E = self.expectation_vectors(ss[o], T - 1, law)
            J[o.upper()] = {i: HetBlock.J_from_F(HetBlock.build_F(Y[i][o], D[i], E)) for i in inputs}
        return JacobianDict(J, name=self.name, T=T)

    def make_endog_law_of_motion(self, d, monotonic=False):
        L = lottery_2d(d['b'], d['a'], d['b_grid'], d['a_grid'], False)
        ib0 = int(np.flatnonzero(d['b_grid'] == 0.0)[0])
        return DeathLottery2D(L.i1.reshape(L.shape), L.pi1.reshape(L.shape), L.i2.reshape(L.shape),
                              L.pi2.reshape(L.shape), L.grid1, L.grid2)._setd(self.zeta_death, ib0)


def make_hh(labour_mode='ind', seed=None):
    h = HetBlockDeath2D(_hh, exogenous='Pi', policy=['b', 'a'], backward=['Vb', 'Va'],
                        backward_init=hh_init)
    if labour_mode == 'ind':
        h = h.add_hetinputs([income_ind]).add_hetoutputs([costs, labour])
    else:
        h = h.add_hetinputs([income]).add_hetoutputs([costs])
    h.name = 'hh'
    h.seed = seed or {}
    return h


def make_grids(bmin, nneg=10, npos=40, na=40, bmax=40.0, amax=2000.0):
    """KMV's grids (Grids.f90 / Parameters.f90): power-spaced, curvature 0.35 for
    b > 0, 0.15 for a with the first 10 points evenly spaced; b < 0 denser at both
    ends; plus the point -EPS."""
    a = amax * np.linspace(0, 1, na) ** (1 / 0.15)
    a[:9] = np.arange(9) * a[9] / 9
    bp = bmax * np.linspace(0, 1, npos) ** (1 / 0.35)
    h = (nneg + 1) // 2
    x = 0.5 * np.linspace(0, 1, h + 1) ** (1 / 0.4)
    s = np.unique(np.concatenate([x, 1 - x]))
    bn = bmin * (1 - s[:-1])
    return np.concatenate([bn, [-EPS], bp]), a


KMV_Y = (40_000 * 0.30 / 115_000) / 0.06   # KMV's quarterly output in their code units: T = 0.1043 there, 6% of output
FRISCH_ADJ = 0.85                          # KMV, SetParameters.f90 l. 43-44, Grids.f90 l. 28


def shrink(chain, frisch=1.0):
    """KMV's treatment of the earnings process when hours are chosen: log
    productivity = log earnings state / (1 + 0.85 Frisch), because hours amplify
    productivity differences."""
    P, e, _ = chain
    return finish_chain(P, e ** (1 / (1 + FRISCH_ADJ * frisch)))


def load_kmv_chain():
    d = os.path.join(ROOT, "..", "annual-review", "inputs", "kmv_process")
    P = expm(np.loadtxt(os.path.join(d, "ymarkov_combined.txt")))
    P /= P.sum(1, keepdims=True)
    return finish_chain(P, np.exp(np.loadtxt(os.path.join(d, "ygrid_combined.txt"))))


def load_chain(name):
    """'kmv' or a directory written by scripts/qchain_export.py"""
    if name == 'kmv':
        return load_kmv_chain()
    P = np.loadtxt(os.path.join(name, 'combined_P.txt'))
    return finish_chain(P / P.sum(1, keepdims=True), np.loadtxt(os.path.join(name, 'combined_grid.txt')).ravel())


def finish_chain(P, e):
    from sequence_jacobian.utilities.discretize import stationary
    pi = stationary(P)
    return P, e / (pi @ e), pi


# ----------------------------------------------------------- fast steady state --

@njit(cache=True)
def _forward(D, Pi, ib, wb, ia, wa, zeta, ib0):
    nz, nb, na = D.shape
    E = np.zeros((nz, nb, na))
    for z in range(nz):
        tot = 0.0
        for i in range(nb):
            for j in range(na):
                m = D[z, i, j]
                if m == 0:
                    continue
                tot += m
                m *= 1 - zeta
                p, q = ib[z, i, j], ia[z, i, j]
                u, v = wb[z, i, j], wa[z, i, j]
                E[z, p, q] += m * u * v
                E[z, p + 1, q] += m * (1 - u) * v
                E[z, p, q + 1] += m * u * (1 - v)
                E[z, p + 1, q + 1] += m * (1 - u) * (1 - v)
        E[z, ib0, 0] += zeta * tot
    return E


def _lott(g, x):
    i = np.clip(np.searchsorted(g, x, side='right') - 1, 0, len(g) - 2)
    return i, np.clip((g[i + 1] - x) / (g[i + 1] - g[i]), 0, 1)


def _mix(P, X):
    return (P @ X.reshape(len(P), -1)).reshape(X.shape)


def distribution(p, a, b, D0=None, rtol=1e-11):
    """stationary distribution after the income draw. The mass of newborns is known
    (zeta pi(e) at b = a = 0), so this is a linear system; GMRES."""
    from scipy.sparse.linalg import LinearOperator, gmres
    Pi, bg, ag, z = p['Pi'], p['b_grid'], p['a_grid'], p['zeta_d']
    ib, wb = _lott(bg, b)
    ia, wa = _lott(ag, a)
    ib0 = int(np.flatnonzero(bg == 0)[0])
    PT, sh, n = Pi.T.copy(), a.shape, [0]

    def op(x):
        n[0] += 1
        x = x.reshape(sh)
        y = _forward(x, Pi, ib, wb, ia, wa, z, ib0)
        y[:, ib0, 0] -= z * x.sum((1, 2))
        return (x - _mix(PT, y)).ravel()
    rhs = np.zeros(sh)
    rhs[:, ib0, 0] = z * (PT @ p['pi_e'])
    x, info = gmres(LinearOperator((a.size, a.size), op), rhs.ravel(), x0=None if D0 is None else D0.ravel(),
                    rtol=rtol, restart=60, maxiter=60)
    if info:
        raise ValueError("distribution did not converge")
    x = x.reshape(sh)
    if x.min() < -1e-9 or abs(x.sum() - 1) > 1e-8:
        raise ValueError(f"bad distribution {x.min()} {x.sum()}")
    return np.maximum(x, 0) / np.maximum(x, 0).sum(), n[0]


def steady(p, warm=None, tol=1e-6, maxit=20000, verbose=False):
    """household steady state by my own loops (same step function); `warm` =
    a previous result. D is the distribution after the income draw."""
    if p.get('vchi'):
        assert p['eis'] == 1.0                                  # closed form of _cons: eis = Frisch = 1
        y, kl = income_ind(p['e_grid'], p['tau'], p['w'], p['Pi_liq'], p['T'], p['vchi'])
    else:
        y, kl = income(p['e_grid'], p['tau'], p['w'], p['N'], p['Pi_liq'], p['T'])
    Pi, bg, ag = p['Pi'], p['b_grid'], p['a_grid']
    s = 1 - p['zeta_d']
    args = (ag, bg, y, kl, p['beta'] * s, (1 + p['rb']) / s, (1 + p['rb'] + p['wedge']) / s,
            *gross_a(ag, p['ra'], p['zeta_d']), p['kappa0'], p['kappa1'], p['kappa2'], p['abar'], p['eis'])
    if warm is None:
        Va, Vb = (np.broadcast_to(v, (len(y), len(bg), len(ag))).copy() for v in hh_init(y, kl, bg, ag, p['eis']))
        D = None
    else:
        Va, Vb, D = warm['Va'], warm['Vb'], warm['D']
    it, jt = 0, 0
    old = None
    while True:
        # policies: stop when the change over 50 steps, weighted by the distribution, is small
        for _ in range(50):
            Va, Vb, a, b, c = _step(_mix(Pi, Va), _mix(Pi, Vb), *args)
            it += 1
        err = np.inf if old is None else np.abs(np.stack([c, a, b]) - old)
        if verbose and it % 200 == 0 and np.ndim(err):
            print('   it', it, 'median', np.median(err[0] / c), 'weighted',
                  None if D is None else [float((D * e).sum()) for e in err], flush=True)
        old = np.stack([c, a, b])
        if D is not None and np.ndim(err) and max((D * e).sum() for e in err) < tol:
            break
        if it >= maxit:
            raise ValueError("policies did not converge")
        if D is None and np.ndim(err) and np.median(err[0] / c) < 1e-3 or D is not None and it % 400 == 0:
            D, n = distribution(p, a, b, D)
            jt += n
    D, n = distribution(p, a, b, D)
    jt += n
    Dn = D
    chi, bc = costs(a, bg, ag, p['ra'], p['wedge'], p['kappa0'], p['kappa1'], p['kappa2'], p['abar'],
                    p['zeta_d'])
    return dict(Va=Va, Vb=Vb, a=a, b=b, c=c, D=Dn, A=float((Dn * a).sum()), B=float((Dn * b).sum()),
                C=float((Dn * c).sum()),
                NE=float((Dn * labour(c, kl, p['tau'], p['w'])).sum()), CHI=float((Dn * chi).sum()), BCOST=float((Dn * bc).sum()),
                UCE=float((Dn * p['e_grid'][:, None, None] / c ** (1 / p['eis'])).sum()),
                iters=(it, jt))


def stats(p, s, full=False):
    """HtM shares (exact mass at b = 0, both zero points), wealth, MPCs."""
    D, bg, ag, c = s['D'], p['b_grid'], p['a_grid'], s['c']
    zero = np.abs(bg) <= EPS * 1.01
    neg = bg < -EPS * 1.01
    out = dict(A=s['A'], B=s['B'], NE=s['NE'], poor_htm=float(D[:, zero, 0].sum()),
               wealthy_htm=float(D[:, zero, 1:].sum()), b_neg=float(D[:, neg].sum()),
               at_limit=float(D[:, 0].sum()), a_zero=float(D[:, :, 0].sum()), chi=s['CHI'],
               near_b0=float(D[:, np.abs(bg) <= 1000 * USD].sum()),          # comparable across grids and schemes
               near_b0_a0=float(D[:, np.abs(bg) <= 1000 * USD][:, :, ag <= 1000 * USD].sum()),
               near_a0=float(D[:, :, ag <= 1000 * USD].sum()), b_lt_m1000=float(D[:, bg < -1000 * USD].sum()),
               amax_mass=float(D[:, :, -1].sum()), bmax_mass=float(D[:, -1].sum()))
    if not full:
        return out

    def mpc(x):
        i, w = _lott(bg, bg + x)
        cx = w[None, :, None] * c[:, i] + (1 - w)[None, :, None] * c[:, i + 1]
        top = bg + x > bg[-1]
        cx[:, top] = c[:, top] + x * (c[:, -1:] - c[:, -2:-1]) / (bg[-1] - bg[-2])
        return (cx - c) / x

    m = mpc(500 * USD)
    out['mpc500'] = float((D * m).sum())
    for nm, mk in (("neg", neg), ("zero", zero), ("pos", ~(neg | zero))):
        out[f'mpc500_b_{nm}'] = float((D * m)[:, mk].sum() / D[:, mk].sum())
    out['mpc500_poor_htm'] = float((D * m)[:, zero, 0].sum() / D[:, zero, 0].sum())
    out['mpc500_wealthy_htm'] = float((D * m)[:, zero, 1:].sum() / D[:, zero, 1:].sum())
    out['mpc_other_sizes'] = {str(k): float((D * mpc(k * USD)).sum()) for k in (50, 100, 1000, 2500, 5000)}
    o = np.argsort(m.ravel())
    cw = np.cumsum(D.ravel()[o])
    out['mpc500_pctl'] = {f'p{q}': float(m.ravel()[o][np.searchsorted(cw, q / 100)]) for q in (10, 25, 50, 75, 90, 95)}

    def conc(g, mass):
        F = np.r_[0, np.cumsum(mass)]
        L = np.r_[0, np.cumsum(mass * g)] / (mass @ g)
        q = lambda x: float(np.interp(x, F, L))
        return dict(top01=1 - q(.999), top1=1 - q(.99), top10=1 - q(.9), bottom50=q(.5), bottom25=q(.25),
                    gini=float(1 - np.sum((F[1:] - F[:-1]) * (L[1:] + L[:-1]))))
    out['liquid'] = conc(bg, D.sum((0, 2)))
    out['illiquid'] = conc(ag, D.sum((0, 1)))
    W = (bg[:, None] + ag[None, :]).ravel()
    o = np.argsort(W)
    out['networth'] = conc(W[o], D.sum(0).ravel()[o])
    dol = 1000 * USD
    near = np.abs(bg) <= dol
    out['share_abs_b_lt_1000usd'] = float(D[:, near].sum())
    d = s['a'] - gross_a(ag, p['ra'], p['zeta_d'])[0]
    out['share_adjusting'] = float(D[np.abs(d) > 1e-9].sum())
    out['var_log_c'] = float((D * np.log(c) ** 2).sum() - (D * np.log(c)).sum() ** 2)
    return out


# ------------------------------------------------------------ steady-state GE --

def ge_steady(A_target=2.92 * 4, Bg=0.26 * 4, alpha=0.33, eps=10.0, delta=0.07 / 4, tau=0.30, T=0.06,
              rb=0.02 / 4, omega=None):
    """prices implied by the firm side when households hold A_target = K + q"""
    from scipy.optimize import brentq
    omega = alpha if omega is None else omega
    mc = 1 - 1 / eps
    prof = 1 - mc
    f = lambda K: K + omega * prof / (alpha * mc / K - delta) - A_target
    K = brentq(f, 1.0, alpha * mc / delta - 1e-6)
    ra = alpha * mc / K - delta
    wN = mc * (1 - alpha)
    Pl = (1 - omega) * prof
    return dict(Y=1.0, N=1.0, K=K, q=omega * prof / ra, ra=ra, rb=rb, mc=mc, w=wN, Pi_liq=Pl, Prof=prof,
                Z=K ** (-alpha), tau=tau, T=T, Bg=Bg, G=tau * (wN + Pl) - T - rb * Bg, alpha=alpha,
                delta=delta, omega=omega, eps_d=eps, mup=eps / (eps - 1))


def ge_given_policy(ge, K, N, rb):
    """S2: firm side and government budget with technology Z, bonds Bg, spending G and
    tau of another economy `ge` kept fixed; K, N, rb are the unknowns"""
    a, d, om, mc, tau = (ge[k] for k in ('alpha', 'delta', 'omega', 'mc', 'tau'))
    Y = ge['Z'] * K ** a * N ** (1 - a)
    ra, w, prof = a * mc * Y / K - d, mc * (1 - a) * Y / N, (1 - mc) * Y
    Pl = (1 - om) * prof
    return {**ge, 'Y': Y, 'N': N, 'K': K, 'q': om * prof / ra, 'ra': ra, 'rb': rb, 'w': w, 'Pi_liq': Pl, 'Prof': prof,
            'T': tau * (w * N + Pl) - ge['G'] - rb * ge['Bg']}


def kappa1_pinned(k0, k2):
    """KMV, SetParameters.f90: withdrawing the whole stock costs the whole stock"""
    return ((1 - k0) * (1 + k2)) ** (-1 / k2)


def hh_params(ge, chain, x, nneg=10, npos=40, na=40, eis=1.0, zeta_d=ZETA, wedge=None):
    """x = dict(beta, kappa0, kappa2, wedge[, kappa1, vchi]); vchi => individual labour supply"""
    P, e, pi = chain                                 # e has mean 1 in every economy
    bg, ag = make_grids(-16_500 * USD, nneg, npos, na)
    k1 = x.get('kappa1') or kappa1_pinned(x['kappa0'], x['kappa2'])
    return dict(Pi=P, e_grid=e, pi_e=pi, b_grid=bg, a_grid=ag, eis=eis, zeta_d=zeta_d, beta=x['beta'],
                kappa0=x['kappa0'], kappa1=k1, kappa2=x['kappa2'], wedge=x['wedge'],
                abar=0.03 * 2.92 / 4 / KMV_Y, vchi=x.get('vchi'), **{k: ge[k] for k in ('tau', 'w', 'N', 'Pi_liq', 'T', 'rb', 'ra')})


# ------------------------------------------------------------------ GE blocks --

@simple
def production(Y, w, K, Z, alpha):
    N = (Y / Z / K(-1) ** alpha) ** (1 / (1 - alpha))
    mc = w * N / (1 - alpha) / Y
    rk = alpha * mc * Y / K(-1)
    return N, mc, rk


@solved(unknowns={'pi': (-0.1, 0.1)}, targets=['nkpc'], solver="brentq")
def pricing(pi, mc, Y, rk, delta, kappap, mup):
    # KMV eq. 19: future is discounted at the illiquid return
    nkpc = kappap * (mc - 1 / mup) + Y(+1) / Y * (1 + pi(+1)).apply(np.log) / (1 + rk(+1) - delta) \
        - (1 + pi).apply(np.log)
    return nkpc


@simple
def profits(Y, mc, pi, mup, kappap, omega):
    psip = mup / (mup - 1) / 2 / kappap * (1 + pi).apply(np.log) ** 2 * Y
    Prof = (1 - mc) * Y - psip
    Pi_liq = (1 - omega) * Prof
    return psip, Prof, Pi_liq


@solved(unknowns={'q': (0.1, 50)}, targets=['equity'], solver="brentq")
def equity_price(q, Prof, rk, delta, omega):
    equity = q(+1) + omega * Prof(+1) - q * (1 + rk(+1) - delta)
    return equity


@simple
def fund(rk, K, q, Prof, delta, omega):
    ra = ((1 + rk - delta) * K(-1) + q + omega * Prof) / (K(-1) + q(-1)) - 1
    I = K - (1 - delta) * K(-1)
    return ra, I


@simple
def monetary(rstar, eps_m, phi, pi, r):
    i = rstar + phi * pi + eps_m
    fisher = (1 + i) / (1 + pi(+1)) - 1 - r
    rb = r(-1)                                  # real bonds: the return is set one quarter ahead
    return i, fisher, rb


@simple
def fiscal(tau, w, N, Pi_liq, G, Bg, rb):
    T = tau * (w * N + Pi_liq) - G - rb * Bg    # KMV baseline: lump-sum transfers adjust
    return T


@simple
def union(pi, w, N, tau, UCE, kappaw, muw, vphi, frisch, beta):
    piw = (1 + pi) * w / w(-1) - 1
    wnkpc = (vphi * N ** (1 + 1 / frisch) - (1 - tau) * w * N * UCE / muw) \
        + (beta * (1 + piw(+1)).apply(np.log) - (1 + piw).apply(np.log)) / kappaw
    return piw, wnkpc


@simple
def labour_market(N, NE):
    lab_mkt = N - NE
    return lab_mkt


@simple
def clearing(A, B, K, q, Bg, C, I, G, CHI, BCOST, psip, Y):
    ill_mkt = K + q - A
    liq_mkt = Bg - B
    goods_mkt = Y - C - I - G - CHI - BCOST - psip
    return ill_mkt, liq_mkt, goods_mkt


UNKNOWNS = ['Y', 'w', 'r', 'K']
TARGETS = {'union': ['ill_mkt', 'liq_mkt', 'fisher', 'wnkpc'], 'ind': ['ill_mkt', 'liq_mkt', 'fisher', 'lab_mkt']}


def make_model(labour_mode='ind', seed=None):
    return create_model([make_hh(labour_mode, seed), production, pricing, profits, equity_price, fund, monetary, fiscal,
                         labour_market if labour_mode == 'ind' else union, clearing], name="two-asset HANK, KMV")


def union_vphi(ge, s, muw=1.1):
    """labour disutility for which the union supplies N = 1 (S2 keeps the value of S1)"""
    return (1 - ge['tau']) * ge['w'] * s['UCE'] / muw


def model_ss(model, ge, p, s, kappaw=0.1, phi=1.25, kappap=0.1, frisch=1.0, muw=1.1, vphi=None):
    """full steady state through sequence_jacobian, started from the converged s"""
    cal = {**{k: ge[k] for k in ('Y', 'w', 'K', 'Z', 'alpha', 'delta', 'mup', 'omega', 'tau', 'G', 'Bg')},
           **{k: p[k] for k in ('Pi', 'e_grid', 'b_grid', 'a_grid', 'eis', 'zeta_d', 'beta', 'kappa0',
                                'kappa1', 'kappa2', 'wedge', 'abar')},
           'r': ge['rb'], 'rstar': ge['rb'], 'eps_m': 0.0, 'phi': phi, 'kappap': kappap,
           'pi': 0.0, 'q': ge['q']}
    if p.get('vchi'):
        cal['vchi'] = p['vchi']
    else:
        cal.update(kappaw=kappaw, muw=muw, frisch=frisch, vphi=vphi or union_vphi(ge, s, muw))
    return model.steady_state(cal)
