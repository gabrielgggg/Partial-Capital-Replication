"""text_numbers.py -- every number quoted in the text of the paper that is not in the table or in numbers.tex.

Usage: python code/text_numbers.py RESULT_DIR [--paths 2000] [--years 300]

Uses the same simulation as the figures (make_figures.episode_data, same seed), so the numbers are those drawn.
Sections: A episodes, B debt, C investment, capital and output, D what the fall in output is made of,
E the experiments, F the return to capital in default, G the deterministic model at debt capacity."""
import sys, os, argparse, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import matplotlib
matplotlib.use("Agg")
import episodes as ep
import make_figures as mf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--paths", type=int, default=2000)
    ap.add_argument("--years", type=float, default=300.0)
    a = ap.parse_args()
    D = mf.episode_data(a.results, a.paths, a.years)
    sol, sim, ev, burn = D["sol"], D["sim"], D["ev"], D["burn"]
    p, b, m, t = sol["meta"]["params"], D["base"], D["means"], D["t"]
    h = ep.DT * ep.KEEP
    at = ep.at
    med = lambda x: float(np.median(x))
    pct = lambda x, k: 100 * (x / m[k] - 1)
    col = lambda yr: int(round((ep.PRE + yr) / h))

    print("A. Episodes")
    dur = D["dur"]
    print("  number %d; median length %.1f years, mean %.1f" % (D["n"], np.median(dur), dur.mean()))
    print("  share of episodes longer than 2 years %.2f, 6 years %.2f, 10 years %.2f" % tuple((dur > y).mean() for y in (2, 6, 10)))
    rel = ep.relapse_durations(ep.find_episodes(sim["d"], burn)[0], ev, 3.0)
    print("  with a relapse within 3 years part of the same episode: median length %.1f years, mean %.1f; longer than 2 years %.2f, 6 years %.2f, 10 years %.2f"
          % ((np.median(rel), rel.mean()) + tuple((rel > y).mean() for y in (2, 6, 10))))
    for yr in (1, 2, 5, 6, 10, 20):
        print("  share of episodes in default %2d years after the first default: %.2f" % (yr, at(b["in"], yr).mean()))
    for yr in (0, 1, 5, 10, 20):
        d = at(b["d"], yr)
        print("  share withheld among those in default at %2d years: %.2f" % (yr, d[d > 1e-9].mean()))

    print("B. Debt")
    for yr in (1, 3, 5, 10):
        r = at(b["B"], yr) / at(b["B"], 0)
        print("  debt at %2d years over debt at the first default: median of ratios %+.1f%%, ratio of medians %+.1f%%"
              % (yr, 100 * (med(r) - 1), 100 * (med(at(b["B"], yr)) / med(at(b["B"], 0)) - 1)))
    print("  debt to output as AMR measure it (before, start, middle, end): " + ", ".join("%.1f" % v for v in D["amr"]))
    iss, arr = 100 * b["issue"].mean(0) / m["Y"], 100 * b["arr"].mean(0) / m["Y"]
    post = t >= 0
    print("  new issues, %% of mean output a year: mean over years -3 to -0.5 %.2f; lowest after the first default %.2f at %.1f years"
          % (iss[(t >= -3) & (t < -0.5)].mean(), iss[post].min(), t[post][iss[post].argmin()]))
    for yr in (0, 1, 3, 5, 10, 20):
        print("    at %2d years: new issues %.2f, arrears %.2f" % (yr, iss[col(yr)], arr[col(yr)]))

    print("C. Investment, capital, output (median, % from the mean of the simulation)")
    for k in ("I", "K", "Y"):
        x = np.median(pct(b[k], k), axis=0)
        j = x[post].argmin()
        print("  %s: lowest %.1f at %.1f years; " % (k, x[post][j], t[post][j])
              + "; ".join("%g y %.1f" % (yr, x[col(yr)]) for yr in (-1, 0, 0.5, 1, 2.5, 3, 4.5, 5, 10, 20)))
    print("  output at 3 years: quartiles %.1f, %.1f, %.1f" % tuple(np.percentile(pct(at(b["Y"], 3), "Y"), [25, 50, 75])))

    print("D. What the fall in output is made of (means across episodes, log points x 100 from the simulation mean)")
    z, K, Y = (sim[k].astype(float) for k in ("z", "K", "Y"))
    ypot = p["A_prod"] * np.exp(z) * K ** p["alpha"]
    parts = dict(lY=np.log(Y), z=z, aK=p["alpha"] * np.log(K), cost=np.log(Y / ypot))
    mu = {k: v[:, burn:].mean() for k, v in parts.items()}
    mu["cost"] = 0.0
    W = {k: ep.window(v, ev) for k, v in parts.items()}
    print("  %5s %8s %8s %8s %8s" % ("year", "output", "product.", "capital", "cost"))
    for yr in (-1, 0, 1, 3, 5, 10):
        print("  %5g %8.1f %8.1f %8.1f %8.1f" % ((yr,) + tuple(100 * (at(W[k], yr).mean() - mu[k]) for k in ("lY", "z", "aK", "cost"))))
    d0 = at(b["d"], 0)
    print("  output cost of default among those in default at the first default: %.2f%%" % (100 * (1 - np.exp(at(W["cost"], 0)[d0 > 1e-9].mean()))))

    print("E. Experiments (twins on the same productivity paths)")
    none, half, rich0, rich3 = (D[k][0] for k in ("none", "half", "rich0", "rich3"))
    tw = lambda x, yr, lead=0.0: x[:, int(round((lead + yr) / h))]
    for name, T in (("no debt", none), ("half the debt", half)):
        print("  %s at the first default:" % name)
        for k in ("I", "K", "Y"):
            print("    %s, median gap to the episode in %% of the mean: " % k
                  + "; ".join("%g y %+.1f" % (yr, 100 * (med(tw(T[k], yr)) - med(at(b[k], yr))) / m[k]) for yr in (0, 1, 3, 5, 10, 15, 20)))
    i0, i0n, i0h = med(at(b["I"], 0)), med(tw(none["I"], 0)), med(tw(half["I"], 0))
    print("  investment at the first default: episode %.1f%% from mean, no-debt twin %.1f%%, half-debt twin %.1f%%; share of the fall removed %.2f and %.2f"
          % (100 * (i0 / m["I"] - 1), 100 * (i0n / m["I"] - 1), 100 * (i0h / m["I"] - 1), (i0n - i0) / (m["I"] - i0), (i0h - i0) / (m["I"] - i0)))
    for name, T, lead in (("10% more capital at the first default", rich0, 0.0), ("10% more capital three years earlier", rich3, 3.0)):
        print("  %s:" % name)
        print("    share in default: " + "; ".join("%g y %.2f (episodes %.2f)" % (yr, (tw(T["d"], yr, lead) > 1e-9).mean(), at(b["in"], yr).mean()) for yr in (0, 1, 3, 5, 10)))
        print("    mean share withheld over mean in the episodes: " + "; ".join("%g y %.2f" % (yr, tw(T["d"], yr, lead).mean() / at(b["d"], yr).mean()) for yr in (1, 3, 5, 10)))
        print("    median debt, %% of mean, gap to the episodes: " + "; ".join("%g y %+.1f" % (yr, 100 * (med(tw(T["B"], yr, lead)) - med(at(b["B"], yr))) / m["B"]) for yr in (1, 3, 5, 10)))

    print("F. The return to capital (basis points a year)")
    q = sol["q"]
    qB, qK = np.gradient(q, sol["B"], axis=0), np.gradient(q, sol["K"], axis=1)

    terms = lambda *x: mf.return_terms(sol, *x)

    f = lambda k: sim[k][:, burn:].ravel().astype(float)
    dv = f("d")
    cost, dil, sup, qq = terms(f("B"), f("K"), f("z"), dv, f("issue"))
    slack = qq > p["q_floor"] + p.get("q_band", 0.0)
    for name, k in (("all dates", np.ones_like(dv, bool)), ("full repayment", dv <= 1e-9), ("in default", dv > 1e-9),
                    ("in default, standard slack", (dv > 1e-9) & slack)):
        print("  %-27s share %.2f: output cost x marginal product, median %4.0f mean %4.0f; dilution l(-q_B)/q, median %4.0f mean %4.0f; price support q_K l, median %4.0f mean %4.0f"
              % (name, k.mean(), np.median(cost[k]), cost[k].mean(), np.median(dil[k]), dil[k].mean(), np.median(sup[k]), sup[k].mean()))
    w = np.maximum(ep.interp3(sol["c"], sol, f("B"), f("K"), f("z")), 1e-6) ** (-p["nu"])     # marginal utility
    print("  shadow rate without the risk term, r + l(-q_B)/q, percent: mean %.2f, mean weighted by marginal utility %.2f; rho %.2f, r %.2f"
          % (100 * p["r"] + dil.mean() / 100, 100 * p["r"] + (w * dil).sum() / w.sum() / 100, 100 * p["rho"], 100 * p["r"]))
    for yr in (0, 1, 3):
        g = lambda k: at(ep.window(sim[k], ev), yr)
        c, dl, sp, _ = terms(g("B"), g("K"), g("z"), g("d"), g("issue"))
        k = g("d") > 1e-9
        print("  episodes in default at %d years: output cost %4.0f, dilution %4.0f, price support %4.0f (medians)" % (yr, np.median(c[k]), np.median(dl[k]), np.median(sp[k])))

    print("H. The mechanism figure (means across all episodes at each date, basis points; Q medians)")
    M = mf.mechanism_data(D)
    for yr in (-3, -1, 0, 1, 3, 5, 10, 20):
        print("  %3g y: price impact %4.0f, price support %4.0f, output cost %4.0f; Q episodes %.3f, no-debt twins %s"
              % (yr, at(M["impact"], yr).mean(), at(M["support"], yr).mean(), at(M["cost"], yr).mean(), med(at(M["Q"], yr)),
                 "%.3f" % med(tw(M["Q_none"], yr)) if yr >= 0 else "--"))
    j = np.median(M["Q"], axis=0)
    print("  Q: lowest median %.3f at %.1f years; back above 1 at %.1f years"
          % (j[post].min(), t[post][j[post].argmin()], t[post][np.argmax((j[post] >= 1) & (t[post] > t[post][j[post].argmin()]))]))
    eff = mf.debt_effect(D, "Y")
    print("  output, episode less its no-debt twin, median in %% of mean output: " + "; ".join("%g y %.1f" % (yr, med(tw(eff, yr))) for yr in (0, 1, 3, 5, 10, 20)))
    eff = mf.debt_effect(D, "I")
    print("  investment, episode less its no-debt twin, median in %% of mean investment: " + "; ".join("%g y %.1f" % (yr, med(tw(eff, yr))) for yr in (0, 0.5, 1, 2.5, 3, 4.5, 5, 10, 20)))

    print("G. The deterministic model at debt capacity (z = 0, risk-free price)")
    al, dK, chi, nu, rho, r, A = (p[k] for k in ("alpha", "delta_K", "chi", "nu", "rho", "r", "A_prod"))
    g0, g1, g2 = p["g0"], p["g1"], p["g2"]
    F = 1 - g2 * (1 - np.exp(p["ztilde"])) if 0 >= p["ztilde"] else 1.0
    dfirst = ((1 - F) / ((g1 - 1) * g0 * F)) ** (1 / g1)
    # (1 - kappa q)(delta + lambda) B / y at the threshold of partial default
    mpd = ((g1 / (g1 - 1)) * (1 - F) * (g0 * g1 * F) ** (1 / (g1 - 1))) ** ((g1 - 1) / g1)
    bhat = mpd / ((1 - p["kappa"]) * (p["delta"] + p["lam"]))
    Ks = (al * A * (1 + (rho - r) * bhat) / (rho + dK)) ** (1 / (1 - al))
    Krho = (al * A / (rho + dK)) ** (1 / (1 - al))
    ys = A * Ks ** al
    Gp = bhat * al * ys / Ks
    pp = 1 - Gp
    cbar = ys - dK * Ks - r * bhat * ys
    Lam = 1 + nu * Ks * pp ** 2 / (chi * cbar)
    rate = lambda cl: rho / 2 - np.sqrt(rho ** 2 / 4 + (1 - al) * (rho + dK) / cl)
    hl = lambda cl: np.log(2) / -rate(cl)
    print("  F(0) %.4f, first default intensity %.3f, debt capacity over output %.3f" % (F, dfirst, bhat))
    print("  K* %.3f (K_rho %.3f), B* %.3f, y(K*) %.3f, consumption %.3f, G'(K*) %.3f, p %.3f, hat b (r + delta_K) %.3f"
          % (Ks, Krho, bhat * ys, ys, cbar, Gp, pp, bhat * (r + dK)))
    print("  Lambda %.2f, chi Lambda %.2f; rate %.4f, half-life %.1f years; with Lambda = 1 %.1f years; as chi -> 0 %.1f years"
          % (Lam, chi * Lam, rate(chi * Lam), hl(chi * Lam), hl(chi), hl(nu * Ks * pp ** 2 / cbar)))
    c0 = A * Krho ** al - dK * Krho          # no access to credit: hat b = 0, so K* = K_rho and p = 1
    print("  with no access to credit (hat b = 0): Lambda %.2f, half-life %.1f years" % (1 + nu * Krho / (chi * c0), hl(chi + nu * Krho / c0)))
    print("  lowest productivity on the grid %.3f against the threshold of the fixed cost %.3f; grid half-width over the s.d. of z %.2f"
          % (np.exp(sol["z"][0]), np.exp(p["ztilde"]), sol["z"][-1] / p["sd_z"]))


if __name__ == "__main__":
    main()
