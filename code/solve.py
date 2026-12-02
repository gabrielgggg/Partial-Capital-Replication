"""solve.py -- solve the model at the reported calibration, from a cold start.

Builds the solver if code/bin has no executable, runs it at the parameters of parameters.py, and writes to OUT:
  solution.bin, grids.bin   the solution (value, bond price, drifts of debt and capital, consumption, default,
                            investment, ergodic density) and the grids, read by episodes.load
  meta.json                 parameters, solver diagnostics, ergodic and Monte Carlo moments
  log.txt                   the console output of the solver
  calibration.json          parameters, standard, targets, Monte Carlo moments, and the loss, read by make_tables.py

The solver starts from its own initial guess (bond price one), first on a coarse grid.

  python code/solve.py [--out data/recomputed] [--threads N]      (run from the folder of the package)
"""
import argparse
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import parameters as P

CODE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(CODE)
WINDOWS = os.name == "nt"
EXE = os.path.join(CODE, "bin", "partial_capital.exe" if WINDOWS else "partial_capital")


def build():
    """Compile the solver: build.bat on Windows, the Makefile elsewhere."""
    print("building the solver", flush=True)
    cmd = ["cmd", "/c", os.path.join(CODE, "build.bat")] if WINDOWS else ["make", "-C", CODE]
    if subprocess.run(cmd).returncode or not os.path.exists(EXE):
        raise SystemExit("the build failed; see the README for the compiler it needs")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=os.path.join("data", "recomputed"))
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1), help="OpenMP threads")
    args = ap.parse_args()
    if not os.path.exists(EXE):
        build()
    out = args.out
    os.makedirs(out, exist_ok=True)
    for f in ("solution.bin", "grids.bin", "meta.json", "calibration.json"):   # no stale results on a failure
        if os.path.exists(os.path.join(out, f)):
            os.remove(os.path.join(out, f))
    runner = [os.path.join(CODE, "run_solver.bat")] if WINDOWS else [EXE]
    cmd = runner + P.solver_args() + ["--out", out.replace("\\", "/")]
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads), MKL_NUM_THREADS="1")
    env.pop("NoDefaultCurrentDirectoryInExePath", None)
    print("solving on %s with %d threads; progress in %s" % (
        "x".join(map(str, P.GRID)), args.threads, os.path.join(out, "log.txt")), flush=True)
    t0 = time.time()
    with open(os.path.join(out, "log.txt"), "w") as log:
        code = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, env=env).returncode
    if code or not os.path.exists(os.path.join(out, "meta.json")):
        raise SystemExit("the solver failed (exit code %d); see %s" % (code, os.path.join(out, "log.txt")))
    with open(os.path.join(out, "meta.json")) as fh:
        meta = json.load(fh)
    ok, why = P.admissible(meta)
    mc = meta["mc"]
    cal = dict(loss=P.loss(mc), level=P.STANDARD, x=P.CALIBRATED, fixed=P.FIXED, grid=list(P.GRID),
               targets=[list(t) for t in P.TARGETS], mc=mc, ergodic=meta["ergodic"], solver=meta["solver"])
    with open(os.path.join(out, "calibration.json"), "w", newline="\n") as fh:
        json.dump(cal, fh, indent=1)
    s = meta["solver"]
    print("%s in %d steps, %.0f s; residuals %.1e (value), %.1e (price); loss %.4f; standard %g %s" % (
        "converged" if s["converged"] else "NOT converged", s["iters"], time.time() - t0, s["resV"], s["resq"],
        cal["loss"], P.STANDARD, "admissible" if ok else "not admissible: " + why), flush=True)
    if not (s["converged"] and ok):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
