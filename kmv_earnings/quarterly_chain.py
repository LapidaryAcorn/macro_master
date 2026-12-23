"""
DECISIONS Sec 35 (1c): a QUARTERLY chain for HANK built on the quarterly MEAN
of the income flow, not on the point state.

Why. The 5 x 15 chain (discretize_process) is a continuous-time chain; HANK
uses P = expm(Q) and holds the z1 state for the whole quarter. With
beta1_c >= 3 the process's z1 dies within days, so the quarter's income
averages it out, while the chain's quarterly state does not: the annual
moments HANK sees (sum of 4 quarters) differ from the process (Sec 34.2 pt 5).

Construction (reset process, continuous rates per quarter):
  quarterly income  Y_q = int_q exp(z1 + z2) dt  ~=  exp(z2_q) * X_q,
  X_q = int_q exp(z1(t)) dt            (z2 held within the quarter, as in the
                                         estimation model exact_sim M = 1)
  * z2: as before -- discretize_process grid (15 points, variance rescaled to
    the exact stationary variance), P2 = expm(Q2), at quarterly points;
  * z1: X_q simulated exactly (Ei integral, exact jump times) for W workers x
    Q quarters from the stationary law; quantized in log X by the 1-D optimal
    (Lloyd-Max / k-means) quantizer with n points; grid value = log of the
    conditional mean of X in the cell (keeps E[X] exactly); transition matrix
    P1 = empirical cell-to-cell frequencies of consecutive quarters (so the
    persistence of X_q is kept: ~iid at large beta1, not at beta1 ~ 1);
    pi1 = stationary distribution of P1.
  * combined: P = kron(P1, P2), e = exp(g1) (x) exp(g2), mean normalised to 1.
No global rescale, nothing fitted to the annual moments.

annual_panel_hank(): the chain as HANK sees it -- quarterly states drawn
from P, annual income = sum of the 4 quarterly e's.
"""
from __future__ import annotations

import os

import numpy as np
from scipy.linalg import expm

from .exact_sim import seg_integral
from .discretize import component_grid_and_edges, component_generator, stationary_dist, \
    theoretical_stationary_var


def simulate_z1_quarter_means(lam, beta, sigma, n_workers=200_000, n_quarters=200, seed=2027,
                              kmax=10):
    """X (n_workers x n_quarters): quarterly integral of exp(z1), z1 the reset
    process (rate lam, decay beta, N(0, sigma^2) resets), started from its
    exact stationary law (z1 = eps exp(-beta age), age ~ Exp(lam))."""
    rng = np.random.default_rng(seed)
    W = n_workers
    a = rng.standard_normal(W) * sigma * np.exp(-beta * rng.exponential(1.0 / lam, W))
    X = np.empty((W, n_quarters))
    for q in range(n_quarters):
        n = np.minimum(rng.poisson(lam, W), kmax)
        t = np.sort(np.where(np.arange(kmax)[None, :] < n[:, None], rng.random((W, kmax)), 2.0), axis=1)
        eps = rng.standard_normal((W, kmax)) * sigma
        flow = np.zeros(W)
        tprev = np.zeros(W)
        for k in range(kmax):
            m = n > k
            if not m.any():
                break
            idx = np.flatnonzero(m)
            dt = t[idx, k] - tprev[idx]
            flow[idx] += seg_integral(a[idx], beta, dt)
            a[idx] = eps[idx, k]
            tprev[idx] = t[idx, k]
        flow += seg_integral(a, beta, 1.0 - tprev)
        a = a * np.exp(-beta * (1.0 - tprev))
        X[:, q] = flow
    return X


def lloyd_max(x, n, iters=200, tol=1e-12):
    """1-D optimal quantizer (k-means) of the sample x into n cells; returns
    the sorted cell edges (n - 1 interior) found from quantile initial centres."""
    xs = np.sort(x)
    c = np.quantile(xs, (np.arange(n) + 0.5) / n)
    for _ in range(iters):
        e = 0.5 * (c[1:] + c[:-1])
        lab = np.searchsorted(e, xs)
        cs = np.bincount(lab, weights=xs, minlength=n)
        cnt = np.bincount(lab, minlength=n)
        new = np.where(cnt > 0, cs / np.maximum(cnt, 1), c)
        if np.max(np.abs(new - c)) < tol:
            c = new
            break
        c = new
    return 0.5 * (c[1:] + c[:-1])


def z1_quarter_chain(X, n):
    """Markov chain for log X_q with n cells (Lloyd-Max in log X)."""
    lx = np.log(X)
    edges = lloyd_max(lx.ravel(), n)
    lab = np.searchsorted(edges, lx)
    W, T = X.shape
    cnt = np.bincount(lab.ravel(), minlength=n)
    sx = np.bincount(lab.ravel(), weights=X.ravel(), minlength=n)
    g = np.log(sx / cnt)
    trans = np.zeros((n, n))
    np.add.at(trans, (lab[:, :-1].ravel(), lab[:, 1:].ravel()), 1.0)
    P = trans / trans.sum(1, keepdims=True)
    pi = stationary_dist(P)
    lxc = lx - lx.mean()
    ac = float(np.mean(lxc[:, 1:] * lxc[:, :-1]) / np.mean(lxc ** 2))
    return {"grid": g, "P": P, "pi": pi, "edges": edges, "cell_share": cnt / cnt.sum(),
            "ac_logX_sample": ac, "mean_X_sample": float(X.mean()), "mean_X_chain": float(pi @ np.exp(g))}


def z2_chain(lam, beta, sigma, n=15, zmax_mult=3.5, curv=1.5):
    """As discretize_process for component 2 (reset jumps, variance rescale)."""
    grid, edges = component_grid_and_edges(n, sigma, zmax_mult, curv)
    Q = component_generator(grid, edges, lam, beta, sigma, True)
    P = expm(Q)
    pi = stationary_dist(P)
    v_chain = float(pi @ (grid - pi @ grid) ** 2)
    grid = grid * np.sqrt(theoretical_stationary_var(lam, beta, sigma, True) / v_chain)
    return {"grid": grid, "P": P, "pi": pi, "Q": Q}


def build_quarterly_chain(params, n1, n2=15, X=None, **zkw):
    if X is None:
        X = simulate_z1_quarter_means(params["lambda1"], params["beta1"], params["sigma1"], **zkw)
    c1 = z1_quarter_chain(X, n1)
    c2 = z2_chain(params["lambda2"], params["beta2"], params["sigma2"], n2)
    P = np.kron(c1["P"], c2["P"])
    pi = np.kron(c1["pi"], c2["pi"])
    lz = (c1["grid"][:, None] + c2["grid"][None, :]).ravel()
    e = np.exp(lz)
    e = e / (pi @ e)
    return {"1": c1, "2": c2, "combined": {"P": P, "pi": pi, "zgrid": np.log(e), "egrid": e}}


def annual_panel_hank(chain, n_workers=400_000, n_years=11, seed=987654):
    """Log annual income of the chain as HANK sees it: quarterly states from P1,
    P2 (independent components), annual = sum of 4 quarterly e's."""
    rng = np.random.default_rng(seed)
    st, cum, g = {}, {}, {}
    for k in ("1", "2"):
        c = chain[k]
        cpi = np.cumsum(c["pi"])
        st[k] = np.minimum(np.searchsorted(cpi / cpi[-1], rng.random(n_workers)), len(cpi) - 1)
        cm = np.cumsum(c["P"], axis=1)
        cum[k] = cm / cm[:, -1:]
        g[k] = c["grid"]
    out = np.empty((n_workers, n_years))
    flow = np.zeros(n_workers)
    for q in range(4 * n_years):
        if q > 0:
            for k in ("1", "2"):
                u = rng.random(n_workers)
                st[k] = np.minimum((u[:, None] > cum[k][st[k]]).sum(1), len(g[k]) - 1)
        flow += np.exp(g["1"][st["1"]] + g["2"][st["2"]])
        if q % 4 == 3:
            out[:, q // 4] = np.log(flow)
            flow[:] = 0.0
    return out


def export_quarterly_chain(chain, outdir, prefix="income_process"):
    """Discrete-time quarterly chain: *_P.txt (rows sum to 1), *_grid.txt
    (levels, mean 1), *_zgrid.txt, *_pi.txt, plus the components. No *_Q.txt:
    this chain is defined at quarterly frequency only."""
    os.makedirs(outdir, exist_ok=True)
    c = chain["combined"]
    assert np.allclose(c["P"].sum(1), 1) and (c["P"] >= 0).all()
    assert abs(c["pi"] @ c["egrid"] - 1) < 1e-10
    np.savetxt(os.path.join(outdir, f"{prefix}_P.txt"), c["P"])
    np.savetxt(os.path.join(outdir, f"{prefix}_grid.txt"), c["egrid"])
    np.savetxt(os.path.join(outdir, f"{prefix}_zgrid.txt"), c["zgrid"])
    np.savetxt(os.path.join(outdir, f"{prefix}_pi.txt"), c["pi"])
    for k in ("1", "2"):
        np.savetxt(os.path.join(outdir, f"z{k}_P.txt"), chain[k]["P"])
        np.savetxt(os.path.join(outdir, f"z{k}_grid.txt"), chain[k]["grid"])


# ------------------------------------------- maximum entropy (Sec 35.4) --

MAXENT_BAND = 0.05        # |log X| < band = "quiet quarter", one grid point


def _maxent(q, T, tbar):
    """Tanaka-Toda (2013): p minimizing KL(p || q) s.t. T @ p = tbar.
    T (L x n) = moment functions on the grid. Returns (p, max abs residual
    in units of each function's spread)."""
    from scipy.optimize import minimize
    from scipy.optimize import linprog
    s0 = np.maximum(np.abs(tbar), 1e-3)
    lp = linprog(np.zeros(len(q)), A_eq=np.vstack([T / s0[:, None], np.ones(len(q))]),
                 b_eq=np.append(tbar / s0, 1.0), bounds=(0, None))
    if lp.status != 0:
        raise ValueError("maximum entropy infeasible: no probabilities on this grid match the moments")
    sc = np.ptp(T, axis=1)
    D = (T - tbar[:, None]) / sc[:, None]

    def dual(lam):
        u = lam @ D + np.log(q)
        m = u.max()
        w = np.exp(u - m)
        s = w.sum()
        p = w / s
        g = D @ p
        return m + np.log(s), g, (D * p) @ D.T - np.outer(g, g)

    r = minimize(lambda l: dual(l)[:2], np.zeros(len(tbar)), jac=True,
                 hess=lambda l: dual(l)[2], method="trust-exact",
                 options=dict(gtol=1e-11, maxiter=2000))
    u = r.x @ D + np.log(q)
    p = np.exp(u - u.max())
    p /= p.sum()
    return p, float(np.abs(D @ p).max())


def z1_quarter_chain_maxent(X, n):
    """Markov chain for log X_q by maximum entropy; only the distribution of X
    under the process is used (never the annual moments, never data targets).
      grid: one point for quiet quarters (|log X| < MAXENT_BAND) and (n-1)/2 on
        each side, Lloyd-Max cells of log X within the side, values = cell
        means of log X;
      pi:  min KL from the cell masses s.t. E[X], E[log X], var and fourth
        central moment of log X, and the mass of quiet quarters;
      P:   min KL from the empirical joint frequencies of consecutive quarters
        s.t. both marginals = pi (iterative proportional fitting) and the
        lag-1 autocovariance of log X (scalar exponential tilt)."""
    from scipy.optimize import brentq
    lx = np.log(X)
    v = lx.ravel()
    m = (n - 1) // 2
    lo, hi = v[v <= -MAXENT_BAND], v[v >= MAXENT_BAND]
    edges = np.concatenate([lloyd_max(lo, m), [-MAXENT_BAND, MAXENT_BAND], lloyd_max(hi, m)])
    lab = np.searchsorted(edges, lx)
    cnt = np.bincount(lab.ravel(), minlength=n)
    g = np.bincount(lab.ravel(), weights=v, minlength=n) / cnt
    q = cnt / cnt.sum()
    mu = v.mean()
    c = v - mu
    T = np.array([np.exp(g), g, (g - mu) ** 2, (g - mu) ** 4, (np.arange(n) == m).astype(float)])
    tbar = np.array([X.mean(), mu, np.mean(c ** 2), np.mean(c ** 4), q[m]])
    pi, res = _maxent(q, T, tbar)

    J0 = np.zeros((n, n))
    np.add.at(J0, (lab[:, :-1].ravel(), lab[:, 1:].ravel()), 1.0)
    J0 = np.maximum(J0 / J0.sum(), 1e-14)
    acov = float(np.mean((lx[:, 1:] - mu) * (lx[:, :-1] - mu)))
    gc = g - mu

    def joint(th):
        from scipy.special import logsumexp
        lK = np.log(J0) + th * np.outer(gc, gc)
        lp, la = np.log(pi), np.zeros(n)
        for _ in range(20000):
            lb = lp - logsumexp(la[:, None] + lK, axis=0)
            new = lp - logsumexp(lK + lb[None, :], axis=1)
            done = np.max(np.abs(new - la)) < 1e-13
            la = new
            if done:
                break
        return np.exp(la[:, None] + lK + lb[None, :])

    f = lambda t: gc @ joint(t) @ gc - acov       # increasing in t
    h = 0.01
    while f(-h) > 0 or f(h) < 0:
        h *= 2
        if h > 5:
            raise ValueError("lag-1 autocovariance not attainable on this grid")
    th = brentq(f, -h, h, xtol=1e-10)
    J = joint(th)
    P = J / J.sum(1, keepdims=True)
    pis = stationary_dist(P)
    vg = pis @ (g - pis @ g) ** 2
    return {"grid": g, "P": P, "pi": pis, "edges": edges, "cell_share": q,
            "maxent_residual": res, "tilt": float(th),
            "check": {"EX": [float(pis @ np.exp(g)), float(X.mean())],
                      "var_logX": [float(vg), float(np.var(v))],
                      "kurt_logX": [float(pis @ (g - pis @ g) ** 4 / vg ** 2),
                                    float(np.mean(c ** 4) / np.mean(c ** 2) ** 2)],
                      "mass_quiet": [float(pis[m]), float(q[m])],
                      "ac1_logX": [float(gc @ (pis[:, None] * P) @ gc / vg), acov / float(np.var(v))]}}
