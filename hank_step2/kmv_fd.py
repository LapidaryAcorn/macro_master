"""
DECISIONS Sec 36: KMV's own steady-state solver (Fortran replication files:
Grids, HJBUpdate, OptimalConsumption, StationaryDistribution), rewritten in Python
in their code units and with their published parameters. Used only to check the
discrete-time model: same scheme (continuous time, implicit upwind finite
differences, delta = 1e6, Jacobi over income states), same grids (40 a x 50 b x 33 y).
  python hank_step2/kmv_fd.py [na] [nbpos] [nbneg]   -> output/twoasset/kmv_fd.json
"""
import json, os, sys, time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

rho, death, rb, wedge = 0.01272892513, 1 / 180, 0.02 / 4, 0.0148846
k0, k2, k3 = 0.04383, 0.40176, 0.03 * 2.92 / 4
k1 = ((1 - k0) * (1 + k2)) ** (-1 / k2)
alpha, mc, deprec, omega, tau = 0.33, 0.9, 0.07 / 4, 0.33, 0.30
T = 40_000 * tau / 115_000


def grids(na=40, nbp=40, nbn=10, amax=2000., bmax=40., blim=-1.0):
    a = amax * np.linspace(0, 1, na) ** (1 / 0.15)
    a[:9] = np.arange(9) * a[9] / 9
    bp = bmax * np.linspace(0, 1, nbp) ** (1 / 0.35)
    h = nbn // 2
    lo = blim + (0.5 * (blim + 0) - blim) * np.linspace(0, 1, h + 1) ** (1 / 0.4)
    bn = np.empty(nbn); bn[:h + 1] = lo
    for i in range(h + 1, nbn):                      # mirror, as in Grids.f90 l. 84-86
        bn[i] = -(bn[nbn - i] - bn[0])
    return a, np.concatenate([bn, bp])


def psi(d, am):
    x = np.abs(d) / am
    return (k0 * x + x ** (1 + k2) * k1 ** (-k2) / (1 + k2)) * am


def dinv(q, am):
    up = k1 * np.maximum(q - k0, 0) ** (1 / k2)
    dn = -k1 * np.maximum(-q - k0, 0) ** (1 / k2)
    return np.minimum((up + dn) * am, 1e10)


def solve(na=40, nbp=40, nbn=10, frisch_adj=0.85, verbose=True):
    d_ = os.path.join(ROOT, "..", "annual-review", "inputs", "kmv_process")
    Q = np.loadtxt(os.path.join(d_, "ymarkov_combined.txt"))
    lz = np.loadtxt(os.path.join(d_, "ygrid_combined.txt")).ravel() / (1 + frisch_adj)
    Q[np.diag_indices_from(Q)] -= Q.sum(1)
    ny = len(lz)
    pi = np.linalg.lstsq(np.vstack([Q.T, np.ones(ny)]), np.r_[np.zeros(ny), 1], rcond=None)[0]
    # firm side at the target K/Y (SetParameters.f90 l. 226-256)
    At = 2.92 * 4
    la, lb, lc = -deprec, mc * alpha + At * deprec + (1 - mc) * omega, -At * mc * alpha
    KY = (-lb + np.sqrt(lb ** 2 - 4 * la * lc)) / (2 * la)
    KN = KY ** (1 / (1 - alpha)); wage = mc * (1 - alpha) * KN ** alpha; ra = mc * alpha / KY - deprec
    leff = KY / KN * 3
    z = leff * np.exp(lz) / (pi @ np.exp(lz))
    chi = leff / (0.75 ** -1 * (1 / 3))
    a, b = grids(na, nbp, nbn)
    nb = len(b); i0 = nbn
    da, db = np.diff(a), np.diff(b)
    A, B = a[:, None, None], b[None, :, None]
    Z = z[None, None, :]
    am = np.maximum(k3, A)
    adrift = (ra + death) * a - (ra + death) * (0.999 * a[-1]) ** (1 - 15) * a ** 15
    bdrift = np.where(b > 0, (rb + death) * b, (rb + wedge + death) * b)[None, :, None]
    nw = (1 - tau) * wage * Z
    h = np.full((1, 1, ny), 1 / 3)
    profit, dis = (1 - mc) * 16 / KY, lambda h: h ** 2 / 2
    Dq, Qo = np.diag(Q), Q - np.diag(np.diag(Q))
    V = (np.log(nw / 3 + T + (rb + death) * B) - chi * dis(1 / 3)) / (rho + death) * np.ones((na, nb, 1)) \
        if (nw.min() / 3 + T + (rb + death) * b[0]) > 0 else None
    N = na * nb
    ix = np.arange(N).reshape(na, nb)

    def rates(aB, aF, bB, bF):
        """sparse generator from drifts (na, nb), one income state"""
        R, C, X = [], [], []
        dg = np.zeros((na, nb))
        for (rt, src, dst) in ((-aB[1:] / da[:, None], ix[1:], ix[:-1]), (aF[:-1] / da[:, None], ix[:-1], ix[1:]),
                               (-bB[:, 1:] / db, ix[:, 1:], ix[:, :-1]), (bF[:, :-1] / db, ix[:, :-1], ix[:, 1:])):
            R.append(src.ravel()); C.append(dst.ravel()); X.append(rt.ravel())
            dg.ravel()[src.ravel()] -= rt.ravel()
        R.append(ix.ravel()); C.append(ix.ravel()); X.append(dg.ravel())
        return sp.csc_matrix((np.concatenate(X), (np.concatenate(R), np.concatenate(C))), shape=(N, N))

    t0 = time.time(); g = None
    for outer in range(12):
        base = bdrift + T + (1 - tau) * (1 - omega) * profit * Z / leff
        # consumption with zero drift: h solves chi h = nw / (base + nw h), h <= 1
        h0 = np.minimum((-base + np.sqrt(base ** 2 + 4 * nw ** 2 / chi)) / (2 * nw), 1.0)
        c0 = base + nw * h0; H0 = np.log(c0) - chi * dis(h0)
        for it in range(2000):
            Va = np.maximum(np.diff(V, axis=0) / da[:, None, None], 1e-8)
            Vb = np.maximum(np.diff(V, axis=1) / db[None, :, None], 1e-8)
            VaF = np.concatenate([Va, Va[-1:]], 0); VaB = np.concatenate([Va[:1], Va], 0)
            VbF = np.concatenate([Vb, Vb[:, -1:]], 1); VbB = np.concatenate([Vb[:, :1], Vb], 1)

            def oc(vb):
                hh = np.minimum(nw * vb / chi, 1.0); cc = 1 / vb; ss = base + nw * hh - cc
                return cc, hh, ss, np.log(cc) - chi * dis(hh) + vb * ss
            cF, hF, sF, HF = oc(VbF); cB, hB, sB, HB = oc(VbB)
            sF[:, -1] = 0; HF[:, -1] = -1e12
            cB[:, :1], hB[:, :1], sB[:, :1], HB[:, :1] = (np.broadcast_to(v, V.shape)[:, :1] for v in (c0, h0, 0 * c0, H0))
            f = (sF > 0) & (~(sB < 0) | (HF >= HB)) & (HF >= H0)
            bk = ~f & (sB < 0) & (~(sF > 0) | (HB >= HF)) & (HB >= H0)
            c = np.where(f, cF, np.where(bk, cB, c0)); h = np.where(f, hF, np.where(bk, hB, h0))
            s = np.where(f, sF, np.where(bk, sB, 0.0))
            # deposits
            dFB = dinv(VaF / VbB - 1, am); HFB = VaF * dFB - VbB * (dFB + psi(dFB, am))
            vFB = (dFB > 0) & (HFB > 0); vFB[-1] = False; vFB[:, 0] = False
            dBF = dinv(VaB / VbF - 1, am); HBF = VaB * dBF - VbF * (dBF + psi(dBF, am))
            vBF = (dBF <= -psi(dBF, am)) & (HBF > 0); vBF[0] = False; vBF[:, -1] = False
            VbBB = VbB.copy(); VbBB[:, 0] = 1 / cB[:, 0]
            dBB = dinv(VaB / VbBB - 1, am); HBB = VaB * dBB - VbBB * (dBB + psi(dBB, am))
            vBB = (dBB > -psi(dBB, am)) & (dBB <= 0) & (HBB > 0); vBB[0] = False
            H = np.stack([np.where(v, x, 0.0) for v, x in ((vFB, HFB), (vBF, HBF), (vBB, HBB))])
            w = H.argmax(0)
            d = np.where(H.max(0) > 0, np.choose(w, [dFB, dBF, dBB]), 0.0)
            u = np.log(c) - chi * dis(h)
            nd = -d - psi(d, am)
            ad = adrift[:, None]
            Vn = np.empty_like(V)
            cross = V @ Qo.T
            for y in range(ny):
                G = rates(np.minimum(d[..., y], 0) + np.minimum(ad, 0), np.maximum(d[..., y], 0) + np.maximum(ad, 0),
                          np.minimum(nd[..., y], 0) + np.minimum(s[..., y], 0), np.maximum(nd[..., y], 0) + np.maximum(s[..., y], 0))
                rhs = u[..., y] + cross[..., y] + V[..., y] / 1e6
                Vn[..., y] = splu(sp.identity(N, format='csc') * (rho + death - Dq[y] + 1e-6) - G,
                                  permc_spec='COLAMD').solve(rhs.ravel()).reshape(na, nb)
            e = np.abs(Vn - V).max(); V = Vn
            if verbose and it % 50 == 0:
                print('   HJB', it, e, round(time.time() - t0), flush=True)
            if e < 1e-6:
                break
        # distribution (masses)
        dd, ss_ = d.copy(), s
        dd[:, -1] = d[:, -2]
        ndd = -dd - psi(dd, am)
        LU = []
        for y in range(ny):
            G = rates(np.minimum(dd[..., y] + ad, 0), np.maximum(dd[..., y] + ad, 0),
                      np.minimum(ss_[..., y] + ndd[..., y], 0), np.maximum(ss_[..., y] + ndd[..., y], 0))
            LU.append(splu(sp.identity(N, format='csc') * (death - Dq[y] + 1e-6) - G.T.tocsc()))
        if g is None:
            g = np.zeros((na, nb, ny)); g[0, i0] = pi
        for jt in range(5000):
            r = g @ Qo + g / 1e6
            r[0, i0] += death * g.sum((0, 1))
            gn = np.stack([LU[y].solve(r[..., y].ravel()).reshape(na, nb) for y in range(ny)], -1)
            e = np.abs(gn - g).sum(); g = gn
            if e < 1e-10:
                break
        L = (g * z * h).sum(); Y = L * KN / KY
        pr = (1 - mc) * Y
        st = dict(Y=Y, hours=(g * h).sum(), hours_at_cap=g[h >= 1].sum(), A=(g * A).sum() / Y, B=(g * B).sum() / Y,
                  C=(g * c).sum() / Y, chi=(g * psi(d, am)).sum() / Y, poor_htm=g[0, i0].sum(), wealthy_htm=g[1:, i0].sum(),
                  b_neg=g[:, :i0].sum(), a_zero=g[0].sum(), adjusting=g[np.abs(d) > 0].sum(), mass=g.sum(),
                  T_Y=T / Y, ra=ra, K_plus_q_over_Y=KY + omega * (1 - mc) / ra, hjb_it=it, kfe_it=jt, sec=time.time() - t0)
        usd = Y / 28_750
        nb0 = np.abs(b) <= 1000 * usd; na0 = a <= 1000 * usd
        st.update(near_b0=g[:, nb0].sum(), near_b0_a0=g[np.ix_(na0, nb0)].sum(), near_a0=g[na0].sum(),
                  b_lt_m1000=g[:, b < -1000 * usd].sum())
        st = {k: float(v) for k, v in st.items()}
        if verbose:
            print(outer, json.dumps(st), flush=True)
        if abs(pr / profit - 1) < 1e-3:
            break
        profit = pr
    return st, dict(V=V, g=g, c=c, d=d, h=h, a=a, b=b)


if __name__ == '__main__':
    n = [int(x) for x in sys.argv[1:4]] or [40, 40, 10]
    st, _ = solve(*n)
    f = os.path.join(ROOT, 'output/twoasset/kmv_fd.json')
    R = json.load(open(f)) if os.path.exists(f) else {}
    R['x'.join(map(str, n))] = st
    json.dump(R, open(f, 'w'), indent=1)
