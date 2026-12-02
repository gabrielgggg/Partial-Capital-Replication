"""episodes.py -- default episodes in simulations of the solved model.

Simulates the solution on paths of log productivity and finds its default episodes: a spell of default with no
interruption of a year or more that lasts at least a year, kept when it follows three years without default.
make_figures.py and text_numbers.py use these functions; the script has no command line of its own.
"""
import json
from pathlib import Path

import numpy as np

DT = 0.02            # Euler step, years
KEEP = 5             # store every KEEP steps: 0.1 year
BURN = 100.0         # years discarded at the start of a path
PRE, POST = 5.0, 25.0


def load(res_dir):
    """A saved solution: fields indexed [B, K, z], the grids, and meta.json."""
    res_dir = Path(res_dir)
    meta = json.loads((res_dir / "meta.json").read_text())
    nB, nK, nz = (int(meta["grid"][k]) for k in ("nB", "nK", "nz"))
    g = np.fromfile(res_dir / "grids.bin")
    a = np.fromfile(res_dir / "solution.bin").reshape((8, nB, nK, nz))
    sol = dict(zip(["V", "q", "SB", "SK", "c", "d", "inv", "g"], a))
    sol.update(B=g[:nB], K=g[nB:nB + nK], z=g[nB + nK:], meta=meta, name=res_dir.name)
    return sol


def interp3(F, sol, Bv, Kv, zv):
    """Trilinear interpolation of a field at the points (Bv, Kv, zv)."""
    B, K, z = sol["B"], sol["K"], sol["z"]
    out = []
    for x, grid in ((Bv, B), (Kv, K), (zv, z)):
        f = (x - grid[0]) / (grid[1] - grid[0])
        i = np.clip(np.floor(f).astype(np.int64), 0, grid.size - 2)
        out.append((i, np.clip(f - i, 0.0, 1.0)))
    (i, wB), (j, wK), (k, wz) = out
    c00 = F[i, j, k] * (1 - wz) + F[i, j, k + 1] * wz
    c01 = F[i, j + 1, k] * (1 - wz) + F[i, j + 1, k + 1] * wz
    c10 = F[i + 1, j, k] * (1 - wz) + F[i + 1, j, k + 1] * wz
    c11 = F[i + 1, j + 1, k] * (1 - wz) + F[i + 1, j + 1, k + 1] * wz
    return (c00 * (1 - wK) + c01 * wK) * (1 - wB) + (c10 * (1 - wK) + c11 * wK) * wB


def nearest(F, sol, Bv, Kv, zv):
    """The field at the nearest node: for the default intensity, which jumps at the threshold."""
    idx = []
    for x, grid in ((Bv, sol["B"]), (Kv, sol["K"]), (zv, sol["z"])):
        idx.append(np.clip(np.rint((x - grid[0]) / (grid[1] - grid[0])).astype(np.int64), 0, grid.size - 1))
    return F[idx[0], idx[1], idx[2]]


def output(sol, d, K, z):
    """Output net of the default cost, and full-repayment output."""
    p = sol["meta"]["params"]
    ypot = p["A_prod"] * np.exp(z) * K ** p["alpha"]
    F = np.where(z >= p["ztilde"], np.maximum(1 - p["g2"] * (np.exp(z) - np.exp(p["ztilde"])), 0.10), 1.0)
    phi = np.where(d > 1e-9, (1 - p["g0"] * np.maximum(d, 0.0) ** p["g1"]) * F, 1.0)
    return phi * ypot, ypot


def z_paths(p, z_grid, n_paths, years, seed):
    """Paths of log productivity at every Euler step, reflected at the ends of the grid."""
    n = int(round(years / DT))
    rng = np.random.default_rng(seed)
    z = np.zeros((n_paths, n + 1), dtype=np.float32)
    z[:, 0] = rng.standard_normal(n_paths) * p["sd_z"]
    lo, hi, s = z_grid[0], z_grid[-1], p["sigma"] * np.sqrt(DT)
    for t in range(n):
        x = z[:, t] * (1 - p["mu"] * DT) + s * rng.standard_normal(n_paths)
        x = np.where(x < lo, 2 * lo - x, x)
        x = np.where(x > hi, 2 * hi - x, x)
        z[:, t + 1] = np.clip(x, lo, hi)
    return z


def simulate(sol, zf, B0, K0, t0=None, steps=None):
    """Paths of the economy `sol` on the productivity paths zf.

    zf: (n, steps + 1) at Euler steps, or with t0 (one start index per row) a slice of `steps` steps from there.
    Returns arrays (n, stored) at intervals of KEEP steps: B, K, z, Y, I, d, issue (new issues), arr (arrears)."""
    p = sol["meta"]["params"]
    n = zf.shape[0]
    steps = zf.shape[1] - 1 if steps is None else steps
    rows = np.arange(n)
    t0 = np.zeros(n, dtype=np.int64) if t0 is None else t0
    coupon = p["delta"] + p["lam"]
    B = np.array(B0, dtype=np.float64) * np.ones(n)
    K = np.array(K0, dtype=np.float64) * np.ones(n)
    m = steps // KEEP + 1
    out = {k: np.zeros((n, m), dtype=np.float32) for k in ("B", "K", "z", "Y", "I", "d", "issue", "arr")}
    Bg, Kg = sol["B"], sol["K"]
    for t in range(steps + 1):
        z = zf[rows, np.minimum(t0 + t, zf.shape[1] - 1)].astype(np.float64)
        d = nearest(sol["d"], sol, B, K, z)
        sb = interp3(sol["SB"], sol, B, K, z)
        sk = interp3(sol["SK"], sol, B, K, z)
        if t % KEEP == 0:
            j = t // KEEP
            Y, _ = output(sol, d, K, z)
            arr = p["kappa"] * coupon * d * B
            for k, v in (("B", B), ("K", K), ("z", z), ("Y", Y), ("I", sk + p["delta_K"] * K), ("d", d),
                         ("issue", sb + p["delta"] * B - arr), ("arr", arr)):
                out[k][:, j] = v
        B = np.clip(B + sb * DT, Bg[0], Bg[-1])
        K = np.clip(K + sk * DT, Kg[0], Kg[-1])
    return out


def find_episodes(d, burn_idx):
    """Default episodes in stored paths of the default intensity: the smoothed indicator and (path, onset, years)."""
    h = DT * KEEP
    year, quiet, npre, npost = int(round(1 / h)), int(round(3 / h)), int(round(PRE / h)), int(round(POST / h))
    ind = d > 1e-9
    events = []
    for i in range(ind.shape[0]):
        x = ind[i].copy()
        e = np.diff(np.concatenate([[0], (~x).astype(np.int8), [0]]))
        for u, v in zip(np.nonzero(e == 1)[0], np.nonzero(e == -1)[0]):       # fill interruptions under a year
            if v - u < year and u > 0 and v < x.size:
                x[u:v] = True
        e = np.diff(np.concatenate([[0], x.astype(np.int8), [0]]))
        for u, v in zip(np.nonzero(e == 1)[0], np.nonzero(e == -1)[0]):       # drop spells under a year
            if v - u < year:
                x[u:v] = False
        ind[i] = x
        for k in np.nonzero(x[1:] & ~x[:-1])[0] + 1:
            if k - npre < burn_idx or k + npost >= x.size or x[k - quiet:k].any():
                continue
            off = np.nonzero(~x[k:])[0]
            events.append((i, int(k), (off[0] if off.size else x.size - k) * h))
    return ind, events


def window(a, events):
    """Rows of a stored array around each first default, from PRE years before to POST years after."""
    h = DT * KEEP
    w = np.arange(-int(round(PRE / h)), int(round(POST / h)) + 1)
    return np.array([a[i, k + w] for i, k, _ in events], dtype=np.float64)


def at(x, years):
    """Column of a window array at `years` after the first default."""
    return x[:, int(round((PRE + years) / (DT * KEEP)))]


def relapse_durations(ind, events, quiet_years=3.0):
    """Length of each episode when it ends only at `quiet_years` of full repayment, so that a relapse
    before then is part of the same episode (the rule that find_episodes applies to the start)."""
    h = DT * KEEP
    q = int(round(quiet_years / h))
    out = []
    for i, k, _ in events:
        x = ind[i]
        c = np.concatenate([[0], np.cumsum(x)])
        n, t = x.size, k
        while True:
            off = np.nonzero(~x[t:])[0]
            if off.size == 0 or t + off[0] + q > n:
                t = n
                break
            t += off[0]
            if c[t + q] == c[t]:
                break
            t += np.nonzero(x[t:])[0][0]
        out.append((t - k) * h)
    return np.array(out)
