"""
DECISIONS Sec 37.16, step 1: sandwich covariance of the process parameters (Poland (c)
and the USA, exact integral) and the perturbed quarterly chains.

  V = (G'WG)^-1 G'W (Om_data + Om_sim) W G (G'WG)^-1 in LOG parameters
  G        central differences, 800k CRN panel, h = 0.02 (main) and 0.05 (check)
  W        diag(w / m_hat^2), KMV's weights: the objective of the estimates
  Om_sim   100 seeds of the 200k estimation panel
  Om_data  annual GRID statistics around linear trends, years independent (as Sec 27, 32.3);
           USA: the RELATIVE deviations of GRID USA applied to KMV's target values (assumption)
           "raw" = without detrending, sensitivity
  directions d_i = sqrt(l_i) v_i of the detrended V (one standard deviation each, sum d d' = V)
  python scripts/qchain_uncertainty.py -> output/uncertainty/{pl,us}.json,
      output/qchain/chain_u_<pl|us><i><p|m>/ (p = +1, m = -1), chain_u_plseed (other seed)
"""
import csv, json, os, re, sys, time
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts")); os.chdir(ROOT)
import pol_v3_smm_se as s3, pol_v4 as v4
from kmv_earnings import kmv_method as km, quarterly_chain as qc
from kmv_earnings.grid_loader import fractions_from_percentiles
from kmv_earnings.simulate import MOMENT_ORDER as MO, PARAM_ORDER as PO, model_moments

OUT = "output/uncertainty"; os.makedirs(OUT, exist_ok=True)


def years_pl():
    pan = pd.read_csv(s3.PANEL)
    return pd.DataFrame({"year": pan.year, **{k: pan[c] for k, c in s3.COLS.items()}})


def years_us():
    a = pd.read_csv("data/Stats_20260720145608.csv"); a = a[a.country == "USA"].set_index("year")
    b = pd.read_csv("data/std resid.csv"); b = b[b.country == "USA"].set_index("year")
    cols = [(c, float(m[1].replace("_", ".")) / 100) for c in a.columns if (m := re.fullmatch(r"p(\d+(?:_\d+)?)_res_1yr_log_chg", c)) and "99_99" not in c and float(m[1].replace("_", ".")) < 100]
    rows = []
    for y, r in a.iterrows():
        d = dict(year=y, var_log_earns=b.std_resid[y] ** 2, var_d1=r.std_res_1yr_log_chg ** 2, var_d5=r.std_res_5yr_log_chg ** 2,
                 kurt_d1=r.kurt_res_1yr_log_chg, kurt_d5=r.kurt_res_5yr_log_chg)
        v = np.array([r[c] for c, _ in cols], float); fr = [np.nan] * 3
        if np.isfinite(v).all():
            fr = fractions_from_percentiles(np.array([q for _, q in cols]), v)
            fr = list(fr.values()) if isinstance(fr, dict) else list(fr)
        d.update(zip(MO[5:], fr)); rows.append(d)
    return pd.DataFrame(rows)


def omega(Y, scale):
    """covariance of the time means; scale = target / mean over years (1 for Poland)"""
    out = {}
    for name, dd in (("detrended", 2), ("raw", 1)):
        R = pd.DataFrame({"year": Y.year})
        for k in MO:
            ok = Y[k].notna(); x = Y.year[ok].to_numpy(float); y = Y[k][ok].to_numpy()
            fit = np.polyval(np.polyfit(x, y, 1), x) if dd == 2 else y.mean()
            R.loc[ok, k] = (y - fit) * scale[k]
        out[name] = s3.omega_data(R, ddof=dd)
    return out


def country(key, p, that, cfg, Y, relative):
    f = f"{OUT}/{key}.json"
    if os.path.exists(f):
        return json.load(open(f))
    t0 = time.time(); m = lambda q, **kw: np.array([model_moments(q, **dict(cfg["sim"], **kw))[k] for k in MO])
    G = {}
    for h in (.02, .05):
        G[h] = np.column_stack([(m({**p, k: p[k] * np.exp(h)}, n_workers=800_000, seed=1234) - m({**p, k: p[k] * np.exp(-h)}, n_workers=800_000, seed=1234)) / (2 * h) for k in PO])
        print(key, "G", h, round(time.time() - t0), flush=True)
    Os = np.cov(np.array([m(p, seed=s) for s in range(5000, 5100)]).T); print(key, "Om_sim", round(time.time() - t0), flush=True)
    W = np.diag([cfg["weights"][k] / that[k] ** 2 for k in MO])
    Od = omega(Y, {k: that[k] / Y[k].mean() if relative else 1.0 for k in MO})
    V = {(n, h): s3.sandwich(G[h], W, O + Os) for n, O in Od.items() for h in G}
    M = G[.02].T @ W @ G[.02]; v = V["detrended", .02]; se = np.sqrt(np.diag(v))
    l, U = np.linalg.eigh(v); o = np.argsort(l)[::-1]; l, U = l[o], U[:, o]
    U = U * np.sign(U[np.abs(U).argmax(0), range(6)]); D = U * np.sqrt(np.maximum(l, 0))
    r = dict(params=p, order=PO, targets=that, W=np.diag(W).tolist(), G={str(h): g.tolist() for h, g in G.items()}, Omega_sim=Os.tolist(),
             Omega_data={n: O.tolist() for n, O in Od.items()}, V_log={f"{n}_{h}": x.tolist() for (n, h), x in V.items()},
             rel_se={f"{n}_{h}": np.sqrt(np.diag(x)).tolist() for (n, h), x in V.items()}, corr=(v / np.outer(se, se)).tolist(),
             cond_corr=float(np.linalg.cond(v / np.outer(se, se))), cond_V=float(l[0] / l[-1]), cond_GWG=float(np.linalg.cond(M)),
             cond_G_scaled=float(np.linalg.cond(np.sqrt(W) @ G[.02])), sd_directions=np.sqrt(np.maximum(l, 0)).tolist(), directions=D.T.tolist(),
             years=Y.to_dict("list"), sec=time.time() - t0)
    json.dump(r, open(f, "w"), indent=1, default=float); return r


def chain(name, p, **kw):
    d = f"output/qchain/chain_{name}"
    if not os.path.exists(d + "/combined_zgrid.txt") or not os.path.exists(d + "/z2_grid.txt"):
        qc.export_quarterly_chain(qc.build_quarterly_chain(p, 9, **kw), d, "combined"); print(name, {k: round(x, 5) for k, x in p.items()}, flush=True)


if __name__ == "__main__":
    PL = json.load(open("output/beta1_chains/report.json"))["c"]["params_c"]; US = json.load(open("output/usa_exact/chosen.json"))["params_c"]
    T = json.load(open("targets/pol_grid_v4.json"))
    for key, p, that, cfg, Y, rel in (("pl", PL, {k: T[k] for k in MO}, v4.config("pex"), years_pl(), False),
                                      ("us", US, dict(km.KMV_TARGETS), v4.config("uex"), years_us(), True)):
        p = {k: p[k] for k in PO}; r = country(key, p, that, cfg, Y, rel)
        print(key, "rel SE %", dict(zip(PO, np.round(100 * np.array(r["rel_se"]["detrended_0.02"]), 1))), "cond corr %.0f V %.0f GWG %.0f" % (r["cond_corr"], r["cond_V"], r["cond_GWG"]))
        print(np.round(r["corr"], 2)); print("directions (log units)\n", np.round(r["directions"], 3), flush=True)
        for i, d in enumerate(r["directions"]):
            for s, c in ((1, "p"), (-1, "m")):
                q = {k: p[k] * float(np.exp(s * d[j])) for j, k in enumerate(PO)}
                chain(f"u_{key}{i}{c}", q)
    chain("u_plseed", {k: PL[k] for k in PO}, seed=31)
    print("DONE")
