"""make_figures.py -- the figures of the paper from the solved model.

Rendered through pdflatex (pgf backend) with the mathpazo font of the main text: line plots told apart by line
style and color in the Ohio State palette (scarlet, gray) plus a navy, no markers, minimal labeling.

  episodes.pdf      default episodes aligned at the first default: output, investment, capital, debt, default,
                    and the additions to debt, with published estimates on top (BENCH)
  experiments.pdf   the same episodes with half the debt and with none at the first default (output, investment,
                    capital), and with ten percent more capital at the first default and three years earlier
                    (the share in default, the share withheld, debt)

Usage:
  python code/make_figures.py RESULTS_DIR [--out output] [--paths 2000] [--years 300]
"""
import argparse
import os
import sys
import time

import numpy as np
import matplotlib

matplotlib.use("pgf")
import matplotlib.pyplot as plt
from cycler import cycler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import episodes as ep

SCARLET, NAVY, INK, MIDGRAY = "#ba0c2f", "#1c3f6e", "#212325", "#868e92"
LIGHT_60 = "#dfe3e5"
DATA = SCARLET       # published estimates
plt.rcParams.update({
    "pgf.texsystem": "pdflatex", "pgf.rcfonts": False, "text.usetex": False, "font.family": "serif",
    "pgf.preamble": r"\usepackage[sc]{mathpazo}\usepackage{amsmath}\usepackage{amssymb}",
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.0, "lines.markersize": 3.2,
    "legend.frameon": False, "axes.prop_cycle": cycler(color=[NAVY, SCARLET, INK, MIDGRAY]),
    "figure.dpi": 100, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
W = 6.3      # text width in inches
XMAX = 20.0  # years after the first default shown


def episode_data(res_dir, paths, years, seed=11):
    """Simulate the economy, find its episodes, and run the four experiments on them."""
    sol = ep.load(res_dir)
    p, e = sol["meta"]["params"], sol["meta"]["ergodic"]
    zf = ep.z_paths(p, sol["z"], paths, ep.BURN + years, seed)
    h = ep.DT * ep.KEEP
    burn = int(round(ep.BURN / h))
    sim = ep.simulate(sol, zf, e["B_mean"], e["K_mean"])
    ind, ev = ep.find_episodes(sim["d"], burn)
    rows = np.array([i for i, _, _ in ev])
    k0 = np.array([k for _, k, _ in ev])
    D = dict(t=np.arange(-int(round(ep.PRE / h)), int(round(ep.POST / h)) + 1) * h, n=len(ev),
             dur=np.array([x[2] for x in ev]),
             means={k: float(sim[k][:, burn:].mean()) for k in ("B", "K", "Y", "I")})
    D["means"]["BY"] = float((sim["B"][:, burn:] / sim["Y"][:, burn:]).mean())
    # output over the year up to each date, the denominator of an annual debt-to-output ratio
    per = int(round(1 / h))
    cs = np.cumsum(sim["Y"].astype(np.float64), axis=1)
    sim["Ya"] = np.empty_like(sim["Y"])
    sim["Ya"][:, per:] = (cs[:, per:] - cs[:, :-per]) / per
    sim["Ya"][:, :per] = sim["Y"][:, :per]
    D["base"] = {k: ep.window(sim[k], ev) for k in ("B", "K", "Y", "Ya", "I", "d", "issue", "arr")}
    # debt to output as in Arellano, Mateos-Planas, and Rios-Rull (2023), Table 1: a year before the first
    # default, at the end of its first year, in the middle of the episode, and at its end (episodes that end
    # inside the simulation), means across episodes
    amr = []
    for i, k, dur in ev:
        kend = k + int(round(dur / h))
        if kend < sim["B"].shape[1]:
            amr.append([sim["B"][i, j] / sim["Ya"][i, j]
                        for j in (k - per, k + per - 1, k + int(round(dur / 2 / h)), kend)])
    D["amr"] = 100 * np.array(amr, dtype=np.float64).mean(0)
    D["base"]["in"] = ep.window(ind.astype(np.float32), ev)

    def twin(lead, b_scale, k_scale):
        s0 = k0 - int(round(lead / h))
        t = ep.simulate(sol, zf[rows], b_scale * sim["B"][rows, s0].astype(np.float64),
                        k_scale * sim["K"][rows, s0].astype(np.float64), t0=s0 * ep.KEEP,
                        steps=int(round((ep.POST + lead) / ep.DT)))
        return {k: v.astype(np.float64) for k, v in t.items()}, lead

    D["none"], D["half"] = twin(0.0, 0.0, 1.0), twin(0.0, 0.5, 1.0)
    D["rich0"], D["rich3"] = twin(0.0, 1.0, 1.10), twin(3.0, 1.0, 1.10)
    D["sol"], D["sim"], D["ev"], D["burn"] = sol, sim, ev, burn      # for code/text_numbers.py
    return D


def tw(D, key):
    """Time axis of a twin, in years from the first default."""
    t, lead = D[key]
    return np.arange(t["B"].shape[1]) * ep.DT * ep.KEEP - lead


def band(ax, t, x, color=LIGHT_60):
    lo, md, hi = np.percentile(x, [25, 50, 75], axis=0)
    ax.fill_between(t, lo, hi, color=color, lw=0)
    ax.plot(t, md, color=INK, ls="-", label="episodes")


def finish(ax, title, zero=True):
    ax.set_title(title)
    ax.set_xlim(-ep.PRE, XMAX)
    ax.set_xticks([-5, 0, 5, 10, 15, 20])
    ax.axvline(0, color=MIDGRAY, lw=0.6)
    if zero:
        ax.axhline(0, color=INK, lw=0.5)


# Published estimates, each checked against the source (table or page in the comment). Annual estimates for
# "year h", with the default year as year 1, are placed at h - 1/2.
Z90 = 1.645
_kz = lambda h, b, se, s=1.0: dict(x=h - 0.5, y=-b / s, range=(-(b + Z90 * se) / s, -(b - Z90 * se) / s))
BENCH = {
    # output per capita against a counterfactual
    "Y": [
        # Kuvshinov and Zimmermann (2019), Table 4, baseline (IPSWRA) row: 92 defaults, 2609 observations,
        # effect on cumulative growth of GDP per capita (clustered s.e.) -2.69 (0.60), -3.63 (1.16), -3.74 (1.54)
        # in years 1, 3, 5; 90 percent bands
        dict(_kz(1, 2.69, 0.60), label="KZ", text=(0.5, 0.6), ha="center", va="bottom"),
        dict(_kz(3, 3.63, 1.16), label="", text=(0, 0)),
        dict(_kz(5, 3.74, 1.54), label="", text=(0, 0)),
        # Farah-Yacoub, Graf von Luckner, and Reinhart (2024), abstract and Section 5.1: synthetic control,
        # 135 defaults 1828-2020, a gap of 8.5 percent after three years; no interval reported
        dict(x=3.0, y=-8.5, label="FGR", text=(2.6, -8.6), ha="right"),
    ],
    # investment
    "I": [
        # Gordon and Guerron-Quintana (2018), Figure 1 (p. 74): 10 defaults in 9 countries, quarterly, mean log
        # deviation from an HP(1600) trend; investment is about 15 percent below trend in the quarter of default,
        # a value read from the figure. Their text gives changes, not levels: a 20 percent drop at default (p. 74)
        # and 27 log points from four quarters before default to one after (Table 8).
        dict(x=0.0, y=-15.0, label="GGQ", text=(-0.6, -15.0), ha="right"),
        # Kuvshinov and Zimmermann (2019), Table 7: the change in investment in percent of GDP of the year before
        # default, -2.96 (0.78), -3.34 (1.04), -3.22 (1.17) in years 1, 3, 5, over the investment share of
        # defaulters, "about 18%" (p. 18)
        dict(_kz(1, 2.96, 0.78, 0.18), label="", text=(0, 0)),
        dict(_kz(3, 3.34, 1.04, 0.18), label="KZ", text=(4.5, -29.6), ha="center", va="top"),
        dict(_kz(5, 3.22, 1.17, 0.18), label="", text=(0, 0)),
    ],
    # default
    "default": [
        # share of episodes still in default: 65 percent last more than 2 years (Arellano et al., Table 1);
        # the median default lasts 6 years (Farah-Yacoub et al., p. 4, 221 defaults)
        dict(x=2.0, y=0.65, label="AMR", text=(2.5, 0.70)),
        dict(x=6.0, y=0.50, label="FGR", text=(6.4, 0.40)),
    ],
}


def bench(ax, panel):
    """Published estimates on a panel: a diamond for a point, a capped bar for a range."""
    for b in BENCH.get(panel, []):
        if "level" in b:                                 # a level with no date: a horizontal line over a span
            ax.plot(b["span"], [b["level"]] * 2, color=DATA, lw=1.1, ls=(0, (4, 2)), zorder=5)
            ax.text(*b["text"], b["label"], color=DATA, fontsize=6.5, ha="center", va=b["va"], zorder=6)
            continue
        x, lab = b["x"], b["label"]
        if "range" in b:
            lo, hi = b["range"]
            if b.get("horizontal"):                      # a range of years, drawn at height x
                ax.plot([lo, hi], [x, x], color=DATA, lw=1.3, solid_capstyle="butt", zorder=5)
                cap = b.get("cap", 0.03)
                for v in (lo, hi):
                    ax.plot([v, v], [x - cap, x + cap], color=DATA, lw=0.9, zorder=5)
            else:
                ax.plot([x, x], [lo, hi], color=DATA, lw=1.3, solid_capstyle="butt", zorder=5)
                for v in (lo, hi):
                    ax.plot([x - 0.3, x + 0.3], [v, v], color=DATA, lw=0.9, zorder=5)
        if "y" in b:
            ax.plot(x, b["y"], marker="D", ms=3.4, color=DATA, mec="white", mew=0.4, ls="none", zorder=6)
        tx, ty = b["text"]
        ax.text(tx, ty, lab, color=DATA, fontsize=6.5, ha=b.get("ha", "left"), va=b.get("va", "center"), zorder=6)


def fig_episodes(D, out):
    """The model's default episodes, with published estimates on top."""
    t, b, m = D["t"], D["base"], D["means"]
    fig, axes = plt.subplots(3, 2, figsize=(W, 0.95 * W))
    for ax, key, title in ((axes[0, 0], "Y", r"output, \% from mean"), (axes[0, 1], "I", r"investment, \% from mean"),
                           (axes[2, 0], "K", r"capital, \% from mean")):
        band(ax, t, 100 * (b[key] / m[key] - 1))
        bench(ax, key)
        finish(ax, title)
    # what debt does to output on the same productivity path: each episode less its twin without debt, the
    # counterpart of an estimate against a counterfactual
    ax = axes[0, 0]
    ax.plot(tw(D, "none"), np.median(debt_effect(D, "Y"), axis=0), color=NAVY, ls="--", lw=1.0)
    ax.text(12.5, 1.2, "episodes less no-debt twins", color=NAVY, fontsize=6.5, ha="center", va="bottom")
    axes[0, 1].plot(tw(D, "none"), np.median(debt_effect(D, "I"), axis=0), color=NAVY, ls="--", lw=1.0)
    ax = axes[1, 1]
    band(ax, t, 100 * b["B"] / b["Ya"])
    # AMR, Table 1 (64 episodes in 37 emerging markets, 1970-2019): 32, 34, 40, 33 percent of output a year
    # before, at the beginning, in the middle, and at the end of an episode. The middle and the end have no date:
    # they are placed at half and all of the mean length of an episode in their sample, 9 years. The model's
    # counterparts (D["amr"]) are measured the same way and drawn at the same places.
    xs = np.array((-1.0, 1.0, 4.5, 9.0))
    amr = np.array((32.0, 34.0, 40.0, 33.0))
    off = 0.35                                            # the pair at each stage side by side
    ax.plot(xs - off, amr, marker="D", ms=3.6, color=DATA, mec="white", mew=0.4, ls="none", zorder=6)
    ax.plot(xs + off, D["amr"], marker="o", ms=3.8, mfc="white", mec=INK, mew=0.9, ls="none", zorder=7)
    for x, a, m_, s, above in zip(xs, amr, D["amr"], ("before", "start", "middle", "end"), (False, True, True, False)):
        y = max(a, m_) + 1.5 if above else min(a, m_) - 1.5
        ax.text(x, y, s, color=INK, fontsize=6.5, ha="center", va="bottom" if above else "top")
    for y, s, col, mk in ((22.0, "AMR", DATA, dict(marker="D", ms=3.6, color=DATA, mec="white", mew=0.4)),
                          (18.0, "model, measured as AMR", INK, dict(marker="o", ms=3.8, mfc="white", mec=INK, mew=0.9))):
        ax.plot([-4.2], [y], ls="none", **mk)
        ax.text(-3.5, y, s, color=col, fontsize=6.5, ha="left", va="center")
    ax.set_ylim(15, 50)
    finish(ax, r"debt to output, \%", zero=False)

    ax = axes[1, 0]
    raw = b["d"] > 1e-9
    withheld = np.where(raw.sum(0) > 50, np.where(raw, b["d"], 0).sum(0) / np.maximum(raw.sum(0), 1), np.nan)
    withheld[t < 0] = np.nan
    ax.plot(t, withheld, color=INK, ls="-", label="share of debt service withheld")
    ax.plot(t, b["in"].mean(0), color=MIDGRAY, ls=":", label="share in default")
    bench(ax, "default")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="upper right")
    finish(ax, "default", zero=False)

    ax = axes[2, 1]
    ax.plot(t, 100 * b["issue"].mean(0) / m["Y"], color=INK, ls="-", label="new issues")
    ax.plot(t, 100 * b["arr"].mean(0) / m["Y"], color=MIDGRAY, ls="--", label="arrears")
    ax.legend(loc="center right")
    finish(ax, r"additions to debt, \% of mean output a year")

    for ax in axes[2]:
        ax.set_xlabel("years from the first default")
    fig.tight_layout(w_pad=1.2, h_pad=1.0)
    fig.savefig(os.path.join(out, "episodes.pdf"))
    plt.close(fig)


def fig_experiments(D, out):
    """The same episodes with less debt (top row) and with more capital (bottom row)."""
    t, b, m = D["t"], D["base"], D["means"]
    fig, axes = plt.subplots(2, 3, figsize=(W, 0.68 * W))
    twins = [("half", "half the debt", dict(color=NAVY, ls="--")), ("none", "no debt", dict(color=SCARLET, ls=":"))]
    for ax, key, title in zip(axes[0], "YIK", (r"output, \% from mean", r"investment, \% from mean", r"capital, \% from mean")):
        ax.plot(t, np.median(100 * (b[key] / m[key] - 1), axis=0), color=INK, ls="-", label="episodes")
        for name, lab, st in twins:
            ax.plot(tw(D, name), np.median(100 * (D[name][0][key] / m[key] - 1), axis=0), label=lab, **st)
        finish(ax, title)
    axes[0, 1].legend(loc="lower right", handlelength=1.8)

    twins = [("rich0", "more capital at the first default", dict(color=NAVY, ls="--")),
             ("rich3", "more capital three years earlier", dict(color=SCARLET, ls=":"))]
    series = [("share in default", lambda x: (x["d"] > 1e-9).mean(0), b["in"].mean(0)),
              ("share withheld, mean", lambda x: x["d"].mean(0), b["d"].mean(0)),
              (r"debt, \% from mean", lambda x: np.median(100 * (x["B"] / m["B"] - 1), axis=0),
               np.median(100 * (b["B"] / m["B"] - 1), axis=0))]
    for ax, (title, f, base) in zip(axes[1], series):
        ax.plot(t, base, color=INK, ls="-", label="episodes")
        for name, lab, st in twins:
            ax.plot(tw(D, name), f(D[name][0]), label=lab, **st)
        finish(ax, title, zero=title.startswith("debt"))
        ax.set_xlabel("years from the first default")
    axes[1, 0].set_ylim(0, 1.05)
    h, l = axes[1, 0].get_legend_handles_labels()
    fig.legend(h[1:], l[1:], loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(w_pad=1.0, h_pad=1.0)
    fig.savefig(os.path.join(out, "experiments.pdf"))
    plt.close(fig)


def debt_effect(D, key):
    """Each episode less its twin without debt, from the first default on, in percent of the simulation mean."""
    twin = D["none"][0][key]
    j0 = int(round(ep.PRE / (ep.DT * ep.KEEP)))
    return 100 * (D["base"][key][:, j0:j0 + twin.shape[1]] - twin) / D["means"][key]


def return_terms(sol, Bv, Kv, zv, dv, lv):
    """The three places where default enters the return to capital, in basis points a year: the output cost on
    the marginal product, (1 - phi) y_K; the price impact of issuance in the shadow rate, l (-q_B) / q; and the
    support that capital gives to the price of new issues, q_K l. Also the price."""
    p, q = sol["meta"]["params"], sol["q"]
    if "qB" not in sol:
        sol["qB"], sol["qK"] = np.gradient(q, sol["B"], axis=0), np.gradient(q, sol["K"], axis=1)
    qq = ep.interp3(q, sol, Bv, Kv, zv)
    impact = lv * (-ep.interp3(sol["qB"], sol, Bv, Kv, zv)) / np.maximum(qq, 1e-9)
    support = lv * ep.interp3(sol["qK"], sol, Bv, Kv, zv)
    mpk = p["alpha"] * p["A_prod"] * np.exp(zv) * Kv ** (p["alpha"] - 1)
    Yv, yp = ep.output(sol, dv, Kv, zv)
    return 1e4 * (1 - Yv / yp) * mpk, 1e4 * impact, 1e4 * support, qq


def mechanism_data(D):
    """Windows around the first default of the three return terms (basis points) and of the value of installed
    capital Q = 1 + chi (I / K - delta_K), for the episodes; Q for the twins without debt."""
    sol, sim, ev = D["sol"], D["sim"], D["ev"]
    p = sol["meta"]["params"]
    f = lambda k: sim[k].ravel().astype(np.float64)
    cost, impact, support, _ = return_terms(sol, f("B"), f("K"), f("z"), f("d"), f("issue"))
    shape = sim["B"].shape
    M = {k: ep.window(v.reshape(shape), ev) for k, v in (("cost", cost), ("impact", impact), ("support", support))}
    Q = lambda x: 1 + p["chi"] * (x["I"] / x["K"] - p["delta_K"])
    M["Q"], M["Q_none"] = Q(D["base"]), Q(D["none"][0])
    return M


def fig_mechanism(D, out):
    """Why investment falls: the terms of the return to capital along the episode, and the value of capital."""
    t, M = D["t"], mechanism_data(D)
    fig, axes = plt.subplots(1, 2, figsize=(W, 0.36 * W))
    ax = axes[0]
    for key, lab, st in (("impact", "price impact of borrowing", dict(color=INK, ls="-")),
                         ("support", "price support from capital", dict(color=NAVY, ls="--")),
                         ("cost", "output cost of default", dict(color=SCARLET, ls=":"))):
        ax.plot(t, M[key].mean(0), label=lab, **st)
    ax.legend(loc="center right")
    finish(ax, "terms of the return to capital, basis points")
    ax = axes[1]
    band(ax, t, M["Q"])
    ax.plot(tw(D, "none"), np.median(M["Q_none"], axis=0), color=SCARLET, ls=":", label="no debt")
    ax.axhline(1, color=INK, lw=0.5)
    ax.legend(loc="lower right")
    finish(ax, r"value of installed capital, $\mathcal{Q}$", zero=False)
    for ax in axes:
        ax.set_xlabel("years from the first default")
    fig.tight_layout(w_pad=1.2)
    fig.savefig(os.path.join(out, "mechanism.pdf"))
    plt.close(fig)


def capacity(p):
    """Debt capacity over output at mean productivity and the risk-free price, and the rest point on the curve."""
    F = 1 - p["g2"] * (1 - np.exp(p["ztilde"])) if 0 >= p["ztilde"] else 1.0
    g1 = p["g1"]
    mpd = ((g1 / (g1 - 1)) * (1 - F) * (p["g0"] * g1 * F) ** (1 / (g1 - 1))) ** ((g1 - 1) / g1)
    bhat = mpd / ((1 - p["kappa"]) * (p["delta"] + p["lam"]))
    Ks = (p["alpha"] * p["A_prod"] * (1 + (p["rho"] - p["r"]) * bhat) / (p["rho"] + p["delta_K"])) ** (1 / (1 - p["alpha"]))
    return bhat, Ks


def default_rule(sol, Bv, Kv, zv):
    """The default intensity of Proposition 1 at the equilibrium price: zero up to the debt capacity, the interior
    intensity above it. Returns the intensity and the default burden over its threshold."""
    p = sol["meta"]["params"]
    F = np.where(zv >= p["ztilde"], 1 - p["g2"] * (np.exp(zv) - np.exp(p["ztilde"])), 1.0)
    g0, g1 = p["g0"], p["g1"]
    q = ep.interp3(sol["q"], sol, Bv, Kv, zv)
    y = p["A_prod"] * np.exp(zv) * Kv ** p["alpha"]
    m = (1 - p["kappa"] * q) * (p["delta"] + p["lam"]) * Bv / y
    mpd = ((g1 / (g1 - 1)) * (1 - F) * (g0 * g1 * F) ** (1 / (g1 - 1))) ** ((g1 - 1) / g1)
    d = np.minimum(1.0, (m / (g0 * g1 * F)) ** (1 / (g1 - 1)))
    return np.where(m > mpd, d, 0.0), m / mpd


def fig_state(D, out):
    """The state space at mean productivity. Left: the default intensity of Proposition 1 at the equilibrium
    price, with the debt capacity in equilibrium and at the risk-free price. Right: the loci where capital and
    debt are stationary, the direction of the drift, and the stationary distribution."""
    sol = D["sol"]
    p, Bg, Kg = sol["meta"]["params"], sol["B"], sol["K"]
    jz = int(np.argmin(np.abs(sol["z"])))
    z0 = float(sol["z"][jz])
    bhat, Ks = capacity(p)
    Kf, Bf = np.linspace(1.0, 3.6, 261), np.linspace(0.0, 0.9, 361)
    KK, BB = np.meshgrid(Kf, Bf)
    d, ratio = default_rule(sol, BB.ravel(), KK.ravel(), np.full(KK.size, z0))
    d, ratio = d.reshape(KK.shape), ratio.reshape(KK.shape)
    # the rule against the solver's policy on its own nodes, where the underwriting standard is slack
    KN, BN = np.meshgrid(Kg, Bg)
    dn, _ = default_rule(sol, BN.ravel(), KN.ravel(), np.full(KN.size, z0))
    slack = sol["q"][:, :, jz] > p["q_floor"] + p.get("q_band", 0.0)
    gap = np.abs(dn.reshape(KN.shape) - sol["d"][:, :, jz])
    agree = (gap < 0.02) | ~slack
    print("  state figure: Proposition 1 at the equilibrium price against the solver's default policy at mean productivity: "
          "within 0.02 at %.1f%% of the nodes where the standard is slack; first default intensity %.2f"
          % (100 * agree[slack].mean(), d[d > 0].min()))
    G = bhat * p["A_prod"] * Kf ** p["alpha"]
    g = sol["g"].sum(axis=2)
    g = g / g.sum()
    order = np.sort(g.ravel())[::-1]
    levels = sorted(order[np.searchsorted(np.cumsum(order), c)] for c in (0.50, 0.90, 0.99))

    fig, axes = plt.subplots(1, 2, figsize=(W, 0.46 * W), sharey=True)
    ax = axes[0]
    lo = float(d[d > 0].min())
    cm = plt.get_cmap("Greys")
    cf = ax.pcolormesh(Kf, Bf, np.ma.masked_where(d <= 0, d), cmap=cm, vmin=lo - 0.35, vmax=1.25, shading="nearest", rasterized=True)
    ax.contour(Kf, Bf, ratio, levels=[1.0], colors=[INK], linewidths=1.0)
    ax.plot(Kf, G, color=SCARLET, ls="--", label=r"at the risk-free price, $\hat b\,y(K)$")
    ax.plot([], [], color=INK, label="in equilibrium")
    ax.text(3.05, 0.40, "full repayment", fontsize=7, color=INK, ha="center")
    ax.legend(loc="lower right", fontsize=7, title="debt capacity", title_fontsize=7)
    cax = ax.inset_axes([0.05, 0.10, 0.28, 0.035])
    sm = plt.cm.ScalarMappable(norm=plt.Normalize(lo - 0.35, 1.25), cmap=cm)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", boundaries=np.linspace(lo, 1.0, 101), ticks=[0.6, 0.8, 1.0])
    cb.ax.tick_params(labelsize=6.5, length=2)
    cb.ax.set_title("default intensity", fontsize=7, pad=3)
    cb.outline.set_linewidth(0.4)
    ax.set_title("default intensity and debt capacity")

    ax = axes[1]
    sB, sK = sol["SB"][:, :, jz], sol["SK"][:, :, jz]

    def smooth(x, n=2):                                   # binomial average over neighboring nodes, for the contours
        for _ in range(n):
            x = np.pad(x, 1, mode="edge")
            x = (x[:-2] + 2 * x[1:-1] + x[2:]) / 4
            x = (x[:, :-2] + 2 * x[:, 1:-1] + x[:, 2:]) / 4
        return x

    gs = smooth(g)
    order = np.sort(gs.ravel())[::-1]
    levels = sorted(order[np.searchsorted(np.cumsum(order) / order.sum(), c)] for c in (0.50, 0.90, 0.99))
    ax.contour(Kg, Bg, gs, levels=levels, colors=[NAVY], linewidths=[0.5, 0.8, 1.1])
    # direction of the drift, every arrow the same length on the page
    iB, iK = np.arange(3, len(Bg) - 8, 5), np.arange(4, len(Kg) - 11, 2)
    u = sK[np.ix_(iB, iK)] / (Kf[-1] - Kf[0])
    v = sB[np.ix_(iB, iK)] / (Bf[-1] - Bf[0]) * 0.46 / 0.5
    n = np.hypot(u, v) + 1e-12
    ax.quiver(Kg[iK], Bg[iB], u / n, v / n, color=MIDGRAY, angles="uv", scale=26, width=0.0035, headwidth=4, headlength=5, pivot="mid")
    ax.contour(Kg, Bg, smooth(sK), levels=[0.0], colors=[INK], linewidths=1.0)
    ax.contour(Kg, Bg, smooth(sB), levels=[0.0], colors=[SCARLET], linewidths=1.0, linestyles=["--"])
    ax.plot([], [], color=INK, label=r"$\dot K=0$")
    ax.plot([], [], color=SCARLET, ls="--", label=r"$\dot B=0$")
    ax.plot([], [], color=NAVY, lw=0.8, label="stationary distribution")
    ax.legend(loc="upper right", fontsize=7, frameon=True, framealpha=0.9, edgecolor="none")
    ax.set_title("drift of capital and debt")
    for ax in axes:
        ax.set_xlim(1.0, 3.6)
        ax.set_ylim(0.0, 0.9)
        ax.set_xlabel("capital")
    axes[0].set_ylabel("debt")
    fig.tight_layout(w_pad=1.0)
    fig.savefig(os.path.join(out, "state.pdf"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--out", default="output")
    ap.add_argument("--paths", type=int, default=2000)
    ap.add_argument("--years", type=float, default=300.0)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()
    D = episode_data(args.results, args.paths, args.years)
    print("%d episodes, median length %.1f years, mean %.1f (%.0f s)" % (D["n"], np.median(D["dur"]), D["dur"].mean(), time.time() - t0))
    for f in (fig_episodes, fig_experiments, fig_mechanism, fig_state):
        t0 = time.time()
        f(D, args.out)
        print("  %s (%.0f s)" % (f.__name__, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
