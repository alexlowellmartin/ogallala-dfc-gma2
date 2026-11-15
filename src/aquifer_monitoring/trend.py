"""Bayesian spatio-temporal model of winter water-level changes (study/DESIGN.md, section 5).

The model is fitted to the change of each well between consecutive measured winters (gaps of
up to ``max_gap`` winters). The latent water level of well i rises or falls each year by

    r_i + b1 (t - t_ref) + c_t + u_t(s_i) + process noise,

and each reading adds its own error, so an observed change over a gap of k winters is

    dz = k r_i + b1 sum(t - t_ref) + sum(c_t + u_t(s_i)) + e,
    e ~ Student-t(nu, 0, sqrt(2 sigma_e^2 + k sigma_p^2)).

- ``r_i``: decline rate (ft/yr) at t_ref = b(s_i) + d_i, with b(s) = b0 + a Gaussian process
  over location (Matern 5/2, Hilbert-space approximation with ``m_rate`` x ``m_rate`` basis
  functions) and a well deviation d_i ~ Normal(0, tau) (local pumping). Area averages use
  the regional field b(s). ``b1`` lets the regional rate change linearly over time.
- ``c_t``: region-wide year increment. ``u_t(s)``: spatial year increment, one field per
  winter sharing a Matern 5/2 covariance (``m_anom`` x ``m_anom`` basis functions). Both
  are constrained to be orthogonal to a constant and a line over the fitted years, so b0 and
  b1 carry the trend.
- ``sigma_e``: reading error, which enters a change twice. ``sigma_p``: well-level year
  noise. The negative correlation between consecutive changes that a shared reading causes
  is ignored in the likelihood; the marginal forecast of a change from the last reading is
  exact under the model.

A forecast for a well is its last reading plus the predicted change. Modelling changes
instead of levels was adopted after the level model failed the V1 forward test (see
study/DESIGN.md, deviations). Coordinates are in km, time in years. Draws are saved to
``models/ogallala_gma2/``; only the two full-data fits (models A and B) are tracked.
"""

from __future__ import annotations

import json
import time
from dataclasses import dataclass

import numpy as np
import pandas as pd

from aquifer_monitoring.config import Paths

# --------------------------------------------------------------------------- data


@dataclass
class Data:
    panel: pd.DataFrame          # site_id, winter, z, w (well index), t (winter index)
    wells: pd.DataFrame          # site_id, x_km, y_km, county, ... (row = well index)
    winters: np.ndarray          # fitted winters, ascending
    t_ref: float


def load(p: Paths, max_winter: int | None = None, min_winters: int = 3) -> Data:
    pw = pd.read_csv(p.processed / "panel.csv", dtype={"site_id": str})
    wells = pd.read_csv(p.processed / "wells.csv", dtype={"site_id": str})
    if max_winter is not None:
        pw = pw[pw["winter"] <= max_winter]
    n = pw.groupby("site_id")["winter"].transform("nunique")
    pw = pw[n >= min_winters]
    wells = wells[wells["site_id"].isin(pw["site_id"])].reset_index(drop=True)
    wells["x_km"], wells["y_km"] = wells["x"] / 1000, wells["y"] / 1000
    widx = pd.Series(np.arange(len(wells)), index=wells["site_id"])
    winters = np.sort(pw["winter"].unique())
    tidx = pd.Series(np.arange(len(winters)), index=winters)
    pw = pw.assign(w=pw["site_id"].map(widx).to_numpy(), t=pw["winter"].map(tidx).to_numpy())
    return Data(pw.reset_index(drop=True), wells, winters, float(np.mean(winters)))


def subset(d: Data, panel: pd.DataFrame) -> Data:
    """A Data object for a modified panel (rows with site_id, winter, z), re-indexed."""
    wells = d.wells[d.wells["site_id"].isin(panel["site_id"])].reset_index(drop=True)
    widx = pd.Series(np.arange(len(wells)), index=wells["site_id"])
    winters = np.sort(panel["winter"].unique())
    tidx = pd.Series(np.arange(len(winters)), index=winters)
    pw = panel.assign(w=panel["site_id"].map(widx).to_numpy(),
                      t=panel["winter"].map(tidx).to_numpy()).reset_index(drop=True)
    return Data(pw, wells, winters, float(np.mean(winters)))


# --------------------------------------------------------------------------- basis


@dataclass
class Basis:
    """Hilbert-space GP basis on the box [-L, L] around ``center``. Columns are centred by
    ``col_mean`` (their means over the fitted wells), so a field built from them averages
    zero over the wells and the separate intercept terms are identified."""

    center: np.ndarray
    L: np.ndarray
    m: int
    col_mean: np.ndarray | None = None

    def raw(self, X: np.ndarray) -> np.ndarray:
        Xc = X - self.center
        j1, j2 = self._idx()
        s1 = np.pi * (j1 + 1) / (2 * self.L[0])
        s2 = np.pi * (j2 + 1) / (2 * self.L[1])
        return (np.sin(s1[None] * (Xc[:, [0]] + self.L[0])) / np.sqrt(self.L[0])
                * np.sin(s2[None] * (Xc[:, [1]] + self.L[1])) / np.sqrt(self.L[1]))

    def phi(self, X: np.ndarray) -> np.ndarray:
        r = self.raw(X)
        return r if self.col_mean is None else r - self.col_mean[None]

    def omega(self) -> np.ndarray:
        """Square roots of the eigenvalues (m^2 x 2), for the spectral density."""
        j1, j2 = self._idx()
        return np.c_[np.pi * (j1 + 1) / (2 * self.L[0]), np.pi * (j2 + 1) / (2 * self.L[1])]

    def _idx(self):
        j1, j2 = np.meshgrid(np.arange(self.m), np.arange(self.m), indexing="ij")
        return j1.ravel(), j2.ravel()


def make_basis(X: np.ndarray, m: int, c: float = 1.4) -> Basis:
    center = (X.max(0) + X.min(0)) / 2
    half = (X.max(0) - X.min(0)) / 2
    B = Basis(center, c * half, m)
    B.col_mean = B.raw(X).mean(0)
    return B


def detrend_basis(T: int) -> np.ndarray:
    """Orthonormal basis (T x (T-2)) of vectors orthogonal to a constant and a line."""
    t = np.arange(T, dtype=float)
    A = np.c_[np.ones(T), t - t.mean()]
    Q, _ = np.linalg.qr(np.c_[A, np.eye(T)])
    return Q[:, 2:T]


# --------------------------------------------------------------------------- changes


@dataclass
class Changes:
    """Observed changes of a well between consecutive measured winters."""

    w: np.ndarray        # well index
    t1: np.ndarray       # index of the end winter among the increment years
    k: np.ndarray        # gap in winters (1 = consecutive)
    dz: np.ndarray       # change in water-level elevation (ft)
    tsum: np.ndarray     # sum over the k increment years of (year - t_ref)


def inc_years(d: Data) -> np.ndarray:
    """Increment years: winter t's increment is the change from winter t - 1 to t."""
    return np.arange(int(d.winters[0]) + 1, int(d.winters[-1]) + 1)


def changes(d: Data, max_gap: int) -> Changes:
    pw = d.panel.sort_values(["w", "winter"])
    w = pw["w"].to_numpy()
    yr = pw["winter"].to_numpy()
    z = pw["z"].to_numpy()
    same = w[1:] == w[:-1]
    k = (yr[1:] - yr[:-1])
    keep = same & (k >= 1) & (k <= max_gap)
    w1, y1, k, dz = w[1:][keep], yr[1:][keep], k[keep], (z[1:] - z[:-1])[keep]
    t1 = y1 - (int(d.winters[0]) + 1)
    tsum = k * (y1 - (k - 1) / 2.0 - d.t_ref)
    return Changes(w1, t1, k, dz, tsum)


def gcd_index(d: Data) -> tuple[list[str], np.ndarray]:
    """Groundwater conservation district of each well: (levels, index per well row)."""
    g = d.wells["gcd"].fillna("none").astype(str)
    levels = sorted(g.unique())
    return levels, g.map({v: i for i, v in enumerate(levels)}).to_numpy()


def last_reading(d: Data) -> tuple[np.ndarray, np.ndarray]:
    """Winter and value of each well's latest reading (row = well index)."""
    last = d.panel.sort_values("winter").groupby("w").tail(1).set_index("w").sort_index()
    return last["winter"].to_numpy(), last["z"].to_numpy()


# --------------------------------------------------------------------------- model


def build_model(d: Data, opts: dict):
    import pymc as pm
    import pytensor.tensor as pt

    X = d.wells[["x_km", "y_km"]].to_numpy()
    Bb, Bu = make_basis(X, opts["m_rate"]), make_basis(X, opts["m_anom"])
    phi_b, phi_u = Bb.phi(X), Bu.phi(X)
    T = len(inc_years(d))
    Q = detrend_basis(T)
    K = int(opts.get("max_gap", 4))
    ch = changes(d, K)
    kf = ch.k.astype(float)

    with pm.Model() as model:
        b0 = pm.Normal("b0", -1.0, 1.0)
        b1 = pm.Normal("b1", 0.0, 0.1)
        eta_b = pm.HalfNormal("eta_b", 1.5)
        ls_b = pm.LogNormal("ls_b", np.log(40.0), 0.5)
        sb = pm.Deterministic("sqrt_psd_b", pt.sqrt(
            eta_b**2 * pm.gp.cov.Matern52(2, ls=ls_b).power_spectral_density(Bb.omega())))
        z_b = pm.Normal("z_b", 0, 1, shape=phi_b.shape[1])
        tau = pm.HalfNormal("tau", 1.0)
        z_d = pm.Normal("z_d", 0, 1, shape=len(d.wells))
        rate = b0 + pt.dot(phi_b, sb * z_b) + tau * z_d

        sigma_c = pm.HalfNormal("sigma_c", 1.0)
        z_c = pm.Normal("z_c", 0, 1, shape=T - 2)
        c = pt.dot(Q, z_c) * sigma_c

        eta_u = pm.HalfNormal("eta_u", 1.5)
        ls_u = pm.LogNormal("ls_u", np.log(60.0), 0.4)
        su = pm.Deterministic("sqrt_psd_u", pt.sqrt(
            eta_u**2 * pm.gp.cov.Matern52(2, ls=ls_u).power_spectral_density(Bu.omega())))
        z_u = pm.Normal("z_u", 0, 1, shape=(T - 2, phi_u.shape[1]))
        U = pt.dot(Q, z_u) * su[None, :]            # T x M_u
        anom = pt.dot(phi_u, U.T)                    # wells x T

        yrs = 0.0
        for j in range(K):                           # sum the year terms over each gap
            m = (ch.k > j).astype(float)
            idx = np.maximum(ch.t1 - j, 0)
            yrs = yrs + m * (c[idx] + anom[ch.w, idx])
        mu = kf * rate[ch.w] + b1 * ch.tsum + yrs

        sigma_e = pm.HalfNormal("sigma_e", 1.5)      # reading error (enters each change twice)
        sigma_p = pm.HalfNormal("sigma_p", 1.5)      # well-level process noise per year
        scale = pt.sqrt(2 * sigma_e**2 + kf * sigma_p**2)
        if opts.get("noise", "constant") == "varying":
            # Noise multiplier exp(a_t + g_district): a random walk over the end year of each
            # change, and a district effect; both centred so sigma_e, sigma_p stay the levels.
            tau_a = pm.HalfNormal("tau_a", 0.2)
            z_a = pm.Normal("z_a", 0, 1, shape=T - 1)
            rw = pt.concatenate([pt.zeros(1), pt.cumsum(z_a * tau_a)])
            a = pm.Deterministic("a", rw - rw.mean())
            _, gi = gcd_index(d)
            tau_g = pm.HalfNormal("tau_g", 0.5)
            z_g = pm.Normal("z_g", 0, 1, shape=int(gi.max()) + 1)
            g = pm.Deterministic("g", tau_g * z_g - (tau_g * z_g).mean())
            scale = scale * pt.exp(a[ch.t1] + g[gi[ch.w]])
        nu = pm.Gamma("nu", 2.0, 0.1)
        pm.StudentT("dz", nu=nu, mu=mu, sigma=scale, observed=ch.dz)
    return model, {"Bb": Bb, "Bu": Bu, "Q": Q, "changes": ch}


SCALARS = ["b0", "b1", "eta_b", "ls_b", "tau", "sigma_c", "eta_u", "ls_u", "sigma_e",
           "sigma_p", "nu"]
VECTORS = ["z_b", "z_d", "z_c", "z_u"]


def fit(d: Data, opts: dict, tag: str, p: Paths, log=print) -> dict:
    """Sample with nutpie; save compact draws and diagnostics. Returns the posterior dict."""
    import arviz as az
    import nutpie

    model, aux = build_model(d, opts)
    t0 = time.time()
    cm = nutpie.compile_pymc_model(model, backend="numba")
    log(f"  [{tag}] {len(aux['changes'].dz)} changes, {len(d.wells)} wells; compiled in "
        f"{time.time() - t0:.0f}s; sampling ...")
    # Memory: keep post-warmup draws only and run at most ``cores`` chains at a time.
    tr = nutpie.sample(cm, draws=opts["draws"], tune=opts["tune"], chains=opts["chains"],
                       cores=opts.get("cores", 2), seed=opts["seed"], save_warmup=False,
                       progress_bar=False)
    del cm
    secs = time.time() - t0
    post = tr.posterior
    div = int(tr.sample_stats["diverging"].sum())
    varying = "a" in post
    scalars = SCALARS + (["tau_a", "tau_g"] if varying else [])
    summ = az.summary(tr, var_names=scalars, kind="diagnostics")
    per_var = {}
    for v in VECTORS + (["z_a", "z_g"] if varying else []):                                   # one variable at a time (memory)
        per_var[v] = {"rhat_max": float(az.rhat(post[v]).to_array().max()),
                      "ess_bulk_min": float(az.ess(post[v]).to_array().min())}
    diag = {"seconds": round(secs, 1), "divergences": div,
            "rhat_max_scalar": float(summ["r_hat"].max()),
            "ess_bulk_min_scalar": float(summ["ess_bulk"].min()),
            "rhat_max_all": max(max(x["rhat_max"] for x in per_var.values()),
                                float(summ["r_hat"].max())),
            "ess_bulk_min_all": min(min(x["ess_bulk_min"] for x in per_var.values()),
                                    float(summ["ess_bulk"].min())),
            "per_vector": per_var,
            "n_changes": len(aux["changes"].dz), "n_obs": len(d.panel),
            "n_wells": len(d.wells), "winters": [int(d.winters[0]), int(d.winters[-1])]}

    def flat(v):
        a = post[v].to_numpy()
        return a.reshape(-1, *a.shape[2:])

    Q = aux["Q"]
    zc, zu = flat("z_c"), flat("z_u")
    s_e, s_p = flat("sigma_e"), flat("sigma_p")
    out = {
        "b0": flat("b0"), "b1": flat("b1"), "w_b": flat("sqrt_psd_b") * flat("z_b"),
        "d": flat("z_d") * flat("tau")[:, None], "tau": flat("tau"),
        "c": np.einsum("tk,sk->st", Q, zc) * flat("sigma_c")[:, None],
        "U": np.einsum("tk,skm->stm", Q, zu) * flat("sqrt_psd_u")[:, None, :],
        "sqrt_psd_u": flat("sqrt_psd_u"), "sigma_c": flat("sigma_c"),
        "sigma_e": s_e, "sigma_p": s_p, "sigma": np.sqrt(2 * s_e**2 + s_p**2),
        "nu": flat("nu"), "ls_b": flat("ls_b"), "ls_u": flat("ls_u"),
        "eta_b": flat("eta_b"), "eta_u": flat("eta_u"),
    }
    if varying:
        out.update({"a": flat("a"), "g": flat("g"), "tau_a": flat("tau_a")})
    t_last, z_last = last_reading(d)
    meta = {"tag": tag, "model": "changes", "t_ref": d.t_ref,
            "winters": d.winters.tolist(), "inc_years": inc_years(d).tolist(),
            "t_last": t_last.tolist(), "z_last": z_last.tolist(),
            "Bb": [aux["Bb"].center.tolist(), aux["Bb"].L.tolist(), aux["Bb"].m,
                   aux["Bb"].col_mean.tolist()],
            "Bu": [aux["Bu"].center.tolist(), aux["Bu"].L.tolist(), aux["Bu"].m,
                   aux["Bu"].col_mean.tolist()],
            "site_ids": d.wells["site_id"].tolist(), "diagnostics": diag,
            "noise": "varying" if varying else "constant",
            "gcd_levels": gcd_index(d)[0], "gcd_idx": gcd_index(d)[1].tolist(),
            "scalars": summ.round(3).reset_index().to_dict("records")}
    save(p, tag, out, meta)
    log(f"  [{tag}] done in {secs:.0f}s; divergences {div}; "
        f"max R-hat {diag['rhat_max_all']:.3f}; min ESS {diag['ess_bulk_min_all']:.0f}")
    return {**out, "meta": meta}


def save(p: Paths, tag: str, post: dict, meta: dict) -> None:
    p.models.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(p.models / f"{p.processed.name}_trend_{tag}.npz",
                        **{k: v.astype(np.float32) for k, v in post.items()})
    (p.results / f"trend_{tag}_meta.json").write_text(json.dumps(meta, indent=2))


def load_post(p: Paths, tag: str) -> dict:
    z = np.load(p.models / f"{p.processed.name}_trend_{tag}.npz")
    meta = json.loads((p.results / f"trend_{tag}_meta.json").read_text())
    return {**{k: z[k].astype(float) for k in z.files}, "meta": meta}


def bases(post: dict) -> tuple[Basis, Basis]:
    m = post["meta"]
    return (Basis(np.array(m["Bb"][0]), np.array(m["Bb"][1]), m["Bb"][2],
                  np.array(m["Bb"][3])),
            Basis(np.array(m["Bu"][0]), np.array(m["Bu"][1]), m["Bu"][2],
                  np.array(m["Bu"][3])))


# --------------------------------------------------------------------------- prediction


def rate(post: dict, X: np.ndarray) -> np.ndarray:
    """Regional decline-rate draws (draws x points) at the reference year t_ref, ft/yr
    (negative = falling). The rate in year t is this plus b1 (t - t_ref)."""
    Bb, _ = bases(post)
    return post["b0"][:, None] + post["w_b"] @ Bb.phi(X).T


class _YearTerms:
    """Year increments c_t + u_t(s) at fixed points. Years outside the fitted range are drawn
    once per year from the prior given each draw's hyperparameters."""

    def __init__(self, post: dict, X: np.ndarray, rng):
        _, Bu = bases(post)
        self.phi = Bu.phi(X)
        self.post, self.rng = post, rng
        self.fitted = {int(y): j for j, y in enumerate(post["meta"]["inc_years"])}
        self.S = post["b0"].shape[0]

    def __call__(self, year: int) -> np.ndarray:
        p = self.post
        if year in self.fitted:
            j = self.fitted[year]
            c, U = p["c"][:, j], p["U"][:, j, :]
        else:
            c = self.rng.standard_normal(self.S) * p["sigma_c"]
            U = self.rng.standard_normal((self.S, self.phi.shape[1])) * p["sqrt_psd_u"]
        return c[:, None] + U @ self.phi.T


def year_terms(post: dict, X: np.ndarray, years, rng) -> np.ndarray:
    """Year increments c_t + u_t(s) (draws x points x years)."""
    yt = _YearTerms(post, X, rng)
    return np.stack([yt(int(y)) for y in years], axis=2)


def latent_change(post: dict, X: np.ndarray, t0: int, t1: int, rng) -> np.ndarray:
    """Draws of the regional water-level change from winter t0 to t1 at points X (ft)."""
    yt = _YearTerms(post, X, rng)
    r = rate(post, X)
    tr = post["meta"]["t_ref"]
    out = np.zeros_like(r)
    for y in range(t0 + 1, t1 + 1):
        out += r + post["b1"][:, None] * (y - tr) + yt(y)
    return out


def noise_mult(post: dict, gidx, years, rng) -> np.ndarray | float:
    """Noise multiplier exp(a_year + g_district) (draws x points) for the varying-noise
    model; 1 for the constant-noise model. Years after the fit continue the random walk
    from its last value; ``gidx`` of -1 (district not in the fit) uses the district mean."""
    if "a" not in post:
        return 1.0
    yrs = [int(y) for y in post["meta"]["inc_years"]]
    years = np.asarray(years).astype(int)
    S = post["a"].shape[0]
    cols = {}
    for y in np.unique(years):
        if y in yrs:
            cols[y] = post["a"][:, yrs.index(y)]
        else:
            h = max(int(y) - yrs[-1], 1)
            cols[y] = post["a"][:, -1] + post["tau_a"] * np.sqrt(h) * rng.standard_normal(S)
    a = np.stack([cols[int(y)] for y in years], axis=1)
    gidx = np.asarray(gidx)
    g = np.where(gidx[None] >= 0, post["g"][:, np.maximum(gidx, 0)], 0.0)
    return np.exp(a + g)


def gcd_of(post: dict, names) -> np.ndarray:
    """District index (in the fit's levels) for district names; -1 if absent."""
    lv = {v: i for i, v in enumerate(post["meta"].get("gcd_levels", []))}
    return np.array([lv.get("none" if pd.isna(n) else str(n), -1) for n in names])


def predict_wells(post: dict, site_ids, X: np.ndarray, winters: np.ndarray, rng,
                  noise: bool = True) -> np.ndarray:
    """Predictive draws (draws x len(site_ids)) of y for (well, winter) pairs after each
    well's last fitted reading: last reading + predicted change; the wells must be in the
    fitted set."""
    m = post["meta"]
    ids = pd.Series(np.arange(len(m["site_ids"])), index=m["site_ids"])
    wi = ids.loc[list(site_ids)].to_numpy()
    t_last = np.asarray(m["t_last"])[wi]
    z_last = np.asarray(m["z_last"])[wi]
    winters = np.asarray(winters)
    h = winters - t_last
    if np.any(h < 1):
        raise ValueError("predict_wells forecasts only winters after a well's last reading")
    yt = _YearTerms(post, X, rng)
    r = rate(post, X) + post["d"][:, wi]
    tr = m["t_ref"]
    mu = np.repeat(z_last[None], r.shape[0], axis=0).astype(float)
    for y in range(int(t_last.min()) + 1, int(winters.max()) + 1):
        inc = (t_last < y) & (y <= winters)
        if inc.any():
            mu += inc[None] * (r + post["b1"][:, None] * (y - tr) + yt(y))
    if noise:
        S = mu.shape[0]
        sc = np.sqrt(2 * post["sigma_e"][:, None] ** 2 + h[None] * post["sigma_p"][:, None] ** 2)
        if "a" in post:
            sc = sc * noise_mult(post, np.asarray(m["gcd_idx"])[wi], winters, rng)
        mu = mu + rng.standard_t(post["nu"][:, None], size=(S, len(wi))) * sc
    return mu


def predict_changes(post: dict, X: np.ndarray, winters: np.ndarray, rng,
                    new_wells: bool = True, gcd=None) -> np.ndarray:
    """Predictive draws of the one-winter change ending at each winter, at points X (wells
    not in the fit when ``new_wells``: their slope deviation is drawn from N(0, tau))."""
    S = post["b0"].shape[0]
    winters = np.asarray(winters)
    r = rate(post, X)
    if new_wells:
        r = r + rng.standard_normal((S, len(X))) * post["tau"][:, None]
    uw = sorted(set(winters.tolist()))
    yt = year_terms(post, X, uw, rng)
    pos = np.array([uw.index(w) for w in winters])
    dy = yt[:, np.arange(len(X)), pos]
    mean = r + post["b1"][:, None] * (winters - post["meta"]["t_ref"])[None] + dy
    sc = post["sigma"][:, None]
    if "a" in post:
        gi = gcd_of(post, gcd) if gcd is not None else np.full(len(X), -1)
        sc = sc * noise_mult(post, gi, winters, rng)
    return mean + rng.standard_t(post["nu"][:, None], size=(S, len(X))) * sc


# --------------------------------------------------------------------------- scoring


def crps_samples(y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """CRPS of sample forecasts X (draws x n) for observations y (n)."""
    S = X.shape[0]
    Xs = np.sort(X, axis=0)
    t1 = np.mean(np.abs(Xs - y[None]), axis=0)
    w = (2 * np.arange(1, S + 1) - S - 1)[:, None]
    t2 = (2.0 / S**2) * np.sum(w * Xs, axis=0)
    return t1 - 0.5 * t2


def interval_cover(y: np.ndarray, X: np.ndarray, level: float = 0.9) -> np.ndarray:
    lo, hi = np.quantile(X, [(1 - level) / 2, (1 + level) / 2], axis=0)
    return (y >= lo) & (y <= hi)
