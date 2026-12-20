"""Offline joint profiling for the TIC 454543162 primary clock and velocities.

Times are BTJD (TDB), timing residuals in minutes, RV in km/s.  Everything in
this file starts from the archived observations, not earlier fitted curves.
"""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

from dataclasses import dataclass, replace
from pathlib import Path
from functools import lru_cache

import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import minimize, least_squares

iers.conf.auto_download = False
HERE = Path(__file__).resolve().parent
H = HERE.parent / "historical"
OLD = HERE.parents[2] / "eclipses" / "third-body"
P = 2.486734591567
EPOCH = 1599.228596533
C = 299792.458
TAU = 2.0 * np.pi
RAD = TAU / (P * 1440)
FROZEN = 2227.3216273519884
STEPS = (1153, 1226, 1330, 1450)
FILES = (OLD/"primary_times.csv", OLD/"gaia_offsets.csv",
         H/"tested.csv", H/"gaia_rv.csv")


def ref(n):
    return EPOCH + n * P


@dataclass(frozen=True)
class Trial:
    tag: str = "season"
    floor: float = .5      # Common timing uncertainty per season, minutes
    scatter: float = .060  # Effective scatter per ASAS observing day, mag
    yearly: bool = True
    width: float = 90.     # Eclipse half-width in minutes
    source: str = "cut"
    strict: bool = False
    jitter: float = 0.     # Additional RV scatter, km/s
    phot: str = "MAG_0"
    grade_a: bool = False
    omit_gaia: bool = False
    drop_rv: int = -1
    shift: float = 0.
    omit_season: int = 0
    no_asas: bool = False
    no_rv: bool = False
    rv_mask: str = "all"
    sector_floor: float = 0.
    near_pair: bool = False


SEASON = Trial()
FORMAL = Trial("formal", 0., .045, False)
WIDE = Trial("wide", 1., .060, True, 105.)


@lru_cache(None)
def data():
    t, g, d, v = (pd.read_csv(f) for f in FILES)
    g = g[~g.edge].copy()
    assert len(g) == 2 and len(d) == 783 and not d.duplicated(["field", "FRAME"]).any()
    assert len(v) == 27 and v.transit_id.is_unique and v.rv_validity_flag.all()
    assert set(v.source_id) == {5228121577547916800}
    assert not v.rv_assumed_sb2.any() and not v.emission_lines.any()
    assert np.max(abs(ref(d.cycle) - d.linear)) < 1.e-7
    v["t"] = Time(v.obs_time_rv.to_numpy() + 2455197.5, format="jd",
                  scale="tcb").tdb.jd - 2457000
    return t, g, d, v


class Observations:
    def __init__(self, trial=SEASON):
        self.trial = trial
        t, g, d, v = data()
        t = t[t.source == trial.source]
        if trial.omit_season:
            t = t[~t.sector.isin([trial.omit_season, trial.omit_season+1])]
        if trial.omit_gaia:
            g = g.iloc[:0]
        if trial.near_pair:
            g = g.copy()
            g.loc[g.season == 2017, "cycle"] = -329
        self.n = np.r_[t.cycle, np.rint(g.cycle)]
        self.oc = np.r_[1440*(t.t-ref(t.cycle)), g.offset_min]
        sig = np.r_[1440*t.err, (g.hi_min-g.lo_min)/2]
        cov = np.diag(sig**2)
        for sector in (11, 37, 64):
            h = np.r_[t.sector.isin([sector, sector+1]).astype(float), np.zeros(len(g))]
            cov += trial.floor**2 * np.outer(h, h)
        for sector in np.unique(t.sector):
            h = np.r_[(t.sector == sector).astype(float), np.zeros(len(g))]
            cov += trial.sector_floor**2 * np.outer(h, h)
        if len(g):
            cov[-len(g):, -len(g):] += np.eye(len(g)) * trial.floor**2
        self.W = np.linalg.inv(np.linalg.cholesky(cov))
        self.target = self.W @ self.oc
        self.cov = cov
        if trial.grade_a:
            d = d[d.GRADE == "A"]
        if trial.no_asas:
            d = d.iloc[:0]
        self.an = d.cycle.to_numpy()
        self.dt = (d.btjd.to_numpy() - ref(self.an)) * 1440 + trial.shift
        self.brightness = d[trial.phot].to_numpy()
        assert np.all(abs(self.brightness - 11.8) < 1)
        groups = d.field
        if trial.yearly:
            groups = groups + (d.HJD//365.25).astype(int).astype(str)
        self.gid = pd.factorize(groups)[0]
        nights, idx, reps = np.unique(d.HJD.astype(int), return_inverse=True, return_counts=True)
        self.nights = nights
        self.aw = 1./(reps[idx]*trial.scatter**2)
        self.gw = np.bincount(self.gid, weights=self.aw)
        self.centered = self.center(self.brightness)
        self.wy = self.aw*self.centered
        strict = ((v.radial_velocity_status.to_numpy("int64") >> 55) & 3) == 0
        keep = strict if trial.strict else np.ones(len(v), bool)
        if trial.drop_rv >= 0:
            keep[trial.drop_rv] = False
        if trial.no_rv:
            keep[:] = False
        if trial.rv_mask == "early":
            keep &= (v.t < 1050.)
        if trial.rv_mask == "late":
            keep &= (v.t >= 1050.)
        self.idx = np.flatnonzero(keep)
        self.vn = (v.t.to_numpy()[keep]-EPOCH)/P
        self.angle = TAU*(self.vn-np.rint(self.vn))
        self.vel = v.radial_velocity.to_numpy()[keep]
        self.ve = np.hypot(v.radial_velocity_error.to_numpy()[keep], trial.jitter)
        self.vw = 1./self.ve**2
        self.vwsum = self.vw.sum()

    def center(self, y):
        return y-(np.bincount(self.gid, weights=self.aw*y)/self.gw)[self.gid]

    def photometry(self, oc):
        """Positive depth times a cosine bell, with free field or field-year offsets."""
        a = np.pi*np.clip((self.dt - oc)/self.trial.width, -1., 1.)
        x = self.center(.5 + .5*np.cos(a))
        d = .5*np.pi/self.trial.width*np.sin(a)  # derivative w.r.t. OC
        cross = self.wy @ x
        depth = max(0., cross / max(1.e-10, (self.aw*x) @ x))
        return depth*cross, depth, d, self.centered-depth*x

    def velocity(self, oc, dv, vel=None):
        """Variable projection of systemic velocity and inner semi-amplitude."""
        if not len(self.vel):
            return 0., 0., 0., self.vel, self.vel
        if vel is None:
            vel = self.vel
        phi = self.angle - RAD*oc
        x = -np.sin(phi)
        y = vel - dv
        mx, my = self.vw @ x / self.vwsum, self.vw @ y / self.vwsum
        wx = self.vw*(x-mx)
        amp = wx @ (y-my) / (wx @ (x-mx))
        gamma = my - mx*amp
        residual = gamma + amp*x - y
        return (self.vw*residual) @ residual, amp, gamma, RAD*amp*np.cos(phi), residual


def columns(n, kind, setting):
    """Timing matrix and outer velocity derivative. Phase modulation is common to all."""
    x = n/600.
    z = np.zeros_like(n)
    X, V = [np.ones_like(n), x], [z, z]
    if kind in ("linked", "intrinsic"):
        w = TAU / setting
        theta = w*ref(n)
        a, b = np.sin(theta), np.cos(theta)
        X.extend((a, b))
        V.extend((w*C/1440*b, -w*C/1440*a) if kind == "linked" else (z, z))
    elif kind in ("jump", "ramp"):
        X.append((np.maximum(n-setting, 0.)/600.)**(1 if kind == "jump" else 2))
        V.append(z)
    elif kind == "quadratic":
        X.append(x*x)
        V.append(z)
    elif kind != "linear":
        raise ValueError(kind)
    return np.column_stack(X), np.column_stack(V)


class Fit:
    """One period or break point. All coefficients refitted jointly."""
    def __init__(self, obs, kind, setting):
        self.o, self.kind, self.setting = obs, kind, setting
        self.T = obs.W @ columns(obs.n, kind, setting)[0]
        self.A = columns(obs.an, kind, setting)[0]
        self.V, self.D = columns(obs.vn, kind, setting)
        self.q, self.r = np.linalg.qr(self.T)
        if np.linalg.cond(self.r) > 1.e8:
            raise ValueError("singular timing basis")
        # In the whitened timing coordinate z, the cost of moving away from
        # the timing-only estimate by z is exactly z dot z.
        self.base = self.q.T @ obs.target
        self.bias = self.q @ self.base-obs.target
        self.floor = self.bias @ self.bias
        self.inverse = np.linalg.inv(self.r)
        self.a, self.v, self.dv = [M @ self.inverse for M in (self.A, self.V, self.D)]
        self.zero = np.zeros_like(self.base)

    def cost(self, z, details=False, vel=None):
        o = self.o
        b = self.base + z
        hist = self.a @ b
        gain, dep, df, r = o.photometry(hist)
        rv, amp, gamma, dh, rvres = o.velocity(self.v @ b, self.dv @ b, vel)
        time = self.floor + z@z
        loss = time - gain + rv
        if details:
            coef = self.inverse @ b
            row = dict(test=o.trial.tag, model=self.kind, setting=self.setting,
                       loss=loss, timing=time, gain=gain, rv=rv, K=amp, gamma=gamma,
                       depth=dep, maxoffset=np.max(np.abs(hist), initial=0.),
                       **{f"b{i}": c for i, c in enumerate(coef)})
            if self.kind in ("linked", "intrinsic"):
                row["delay"] = np.linalg.norm(coef[2:])
                row["Kouter"] = C*TAU*row["delay"]/(1440.*self.setting) if self.kind == "linked" else 0.
            for step in STEPS:
                row[f"oc{step}"] = (columns(np.array([step]), self.kind, self.setting)[0]@coef)[0]
            return row
        grad = z - dep * (self.a.T @ (df * o.aw * r))
        grad += self.v.T @ (dh * o.vw * rvres) + self.dv.T @ (o.vw * rvres)
        return loss, 2*grad

    def solve(self, starts=(0.,), extra=(), vel=None):
        direction = self.a.mean(axis=0) if len(self.a) else np.ones_like(self.zero)
        direction /= max(1.e-15, np.linalg.norm(direction))
        starts = [p * direction for p in starts] + [self.r @ x - self.base for x in extra]
        best = None
        for z in starts:
            fit = minimize(self.cost, z, args=(False, vel), jac=True, method="BFGS",
                           options={"gtol": 2.e-6, "maxiter": 80})
            norm = np.linalg.norm(fit.jac)
            if not np.isfinite(fit.fun) or norm > .002:
                continue
            if best is not None and best["loss"] <= fit.fun:
                continue
            row = self.cost(fit.x, True, vel)
            if row["maxoffset"]+self.o.trial.width >= .88*1440:
                continue
            row["gradient"] = norm
            best = row
        return best

    def verify(self, row, vel=None):
        """Direct residual sum, independently of the QR fit and profiled gains."""
        b = coefs(row)
        o = self.o
        yt = self.T@b - o.target
        hist = self.A@b
        a = np.pi * np.minimum(1., abs(o.dt-hist)/o.trial.width)
        ym = o.center(o.brightness - row["depth"] * np.cos(a/2.)**2)
        if vel is None:
            vel = o.vel
        yv = (row["gamma"] - row["K"] * np.sin(o.angle - RAD*(self.V@b)) + self.D@b - vel)/o.ve
        score = yt@yt + o.aw @ (ym**2-o.centered**2) + yv@yv
        np.testing.assert_allclose(score, row["loss"], atol=1.e-5, rtol=1.e-8)


def coefs(row):
    return np.array([row[f"b{i}"] for i in range(4) if np.isfinite(row.get(f"b{i}", np.nan))])
