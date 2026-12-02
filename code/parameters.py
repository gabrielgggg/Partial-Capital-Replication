"""parameters.py -- the reported calibration, the targets of the calibration, and the settings of the solver.

Every value here is the one behind the paper; solve.py turns them into the command line of the solver.
"""
import math

# Calibrated parameters (Table 1). ztilde is the log of the threshold y* of the fixed default cost.
CALIBRATED = dict(
    rho=0.05309786604373105,         # discount rate
    g0=0.031811663440375344,         # variable default cost, level
    g1=3.653321936240816,            # variable default cost, curvature
    g2=0.04021829497103916,          # fixed default cost, slope
    ztilde=-0.34324757463625893,     # fixed default cost, threshold: y* = exp(ztilde) = 0.709
    rho_z=0.7948205742340414,        # persistence of productivity
    sig_eps=0.059799819170148795,    # s.d. of the innovation to productivity
    chi=1.8287655469151465,          # capital adjustment cost
)

# Underwriting standard: the lowest level on a menu with steps of 0.025 (0.300, 0.325, ..., 0.900) at which the
# solution is admissible (see ADMISSIBLE).
STANDARD = 0.4

# Fixed parameters. The solver sets risk aversion nu = 2 and r = lambda = ln 1.04 itself.
FIXED = dict(kappa=0.70, delta=-math.log(0.88), alpha=0.32, delta_K=0.10)
NU, R = 2.0, math.log(1.04)

# Grid: debt, capital, productivity. Debt runs from 0 to 1; capital from 0.3 to 2.4 times the frictionless steady
# state alpha / (rho + delta_K); productivity covers the ergodic distribution (set by the solver).
GRID = (81, 41, 33)
B_MAX = 1.0
K_RANGE = (0.30, 2.40)

# Numerical settings: the band over which the standard takes effect, the time steps, the tolerances on the
# value function and the bond price, the step limit, and the Monte Carlo behind the moments of Table 1 (16 paths of
# 25,000 years; the solver seeds path i with 1 + 1000 (i - 1)).
SOLVER = dict(qband=0.03, lband=0.1, dt0=0.04, dtmax=0.2,
              tolV=1e-6, tolq=1e-6, maxit=20000, paths=16, years=25000)

# Admissibility of a level of the standard: mass on the last two debt nodes, mass on nodes where debt rises in full
# default, and mass on the two lowest and the two highest capital nodes, all on the ergodic distribution.
ADMISSIBLE = dict(top_B=1e-10, fd_issuing=1e-6, ends_K=1e-6)

# Targets of the calibration: (moment, data, weight). Arellano, Mateos-Planas, and Rios-Rull (2023), Table 4, with
# the weights of their loss, and the s.d. of log investment relative to that of log output (Uribe and Schmitt-Grohe
# 2017, Table 1.1: 3.14 across countries, annual data).
TARGETS = [
    ("pd_freq", 0.36, 1.0), ("pd_mean_cond", 0.38, 1.0), ("pd_sd_cond", 0.22, 1.0),
    ("debt_y_mean", 0.32, 1.0), ("debt_y_sd", 0.18, 1.0), ("ds_y_mean", 0.036, 1.0), ("ds_y_sd", 0.021, 1.0),
    ("dd_y_mean", 0.049, 3.0), ("spread_sd", 0.041, 1.25), ("y_persist", 0.89, 1.0), ("y_sd", 0.10, 1.0),
    ("log_i_sd_rel", 3.1, 1.0),
]


def loss(mc):
    """Weighted sum of squared proportional deviations of the model moments from the targets."""
    return sum(w * ((mc[k] - t) / t) ** 2 for k, t, w in TARGETS)


def solver_args(standard=STANDARD, grid=GRID):
    """Command-line arguments of the solver at the reported calibration."""
    x, f, s = CALIBRATED, FIXED, SOLVER
    k_star = f["alpha"] / (x["rho"] + f["delta_K"])
    a = ["--nB", grid[0], "--nK", grid[1], "--nz", grid[2], "--Bmax", B_MAX,
         "--Kmin", K_RANGE[0] * k_star, "--Kmax", K_RANGE[1] * k_star,
         "--kappa", f["kappa"], "--delta", f["delta"], "--alpha", f["alpha"], "--delta-K", f["delta_K"],
         "--rho", x["rho"], "--g0", x["g0"], "--g1", x["g1"], "--g2", x["g2"], "--ztilde", x["ztilde"],
         "--rho-z", x["rho_z"], "--sig-eps", x["sig_eps"], "--chi", x["chi"],
         "--qfloor", standard, "--qband", s["qband"], "--lband", s["lband"],
         "--dt0", s["dt0"], "--dtmax", s["dtmax"], "--tolV", s["tolV"], "--tolq", s["tolq"],
         "--maxit", s["maxit"], "--paths", s["paths"], "--years", s["years"], "--print-every", 100]
    return [repr(v) if isinstance(v, float) else str(v) for v in a]


def admissible(meta):
    """(True, "") if the solution converged and the standard is admissible, else (False, the reason)."""
    s, e = meta["solver"], meta["ergodic"]
    if not s["converged"]:
        return False, "not converged (residuals %.0e, %.0e)" % (s["resV"], s["resq"])
    if e["mass_B_top2"] > ADMISSIBLE["top_B"]:
        return False, "mass %.1e on the last two debt nodes" % e["mass_B_top2"]
    if e["mass_fd_issuing"] > ADMISSIBLE["fd_issuing"]:
        return False, "mass %.1e where debt rises in full default" % e["mass_fd_issuing"]
    if max(e["mass_K_lo2"], e["mass_K_hi2"]) > ADMISSIBLE["ends_K"]:
        return False, "mass at the ends of the capital grid (%.1e, %.1e)" % (e["mass_K_lo2"], e["mass_K_hi2"])
    return True, ""
