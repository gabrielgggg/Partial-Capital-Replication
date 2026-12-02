"""Replicate the exhibits of "Arrears, Investment, and the Persistence of Crises".

    python run_all.py              exhibits from the solution stored in data/solution/      -> output/
    python run_all.py --solve      solve the model at the reported calibration into data/recomputed/, compare it
                                   with the stored solution, then the exhibits from it       -> output/

Options:
    --threads N    OpenMP threads of the solver (default: the number of cores, at most 8)

The console output of every step goes to logs/<step>.txt. Nothing in data/solution/ is ever overwritten.
"""
import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT, LOGS = "output", "logs"

ap = argparse.ArgumentParser(description="Replicate the exhibits of the paper.")
ap.add_argument("--solve", action="store_true", help="solve the model at the reported calibration first")
ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1), help="OpenMP threads of the solver")
args = ap.parse_args()
os.chdir(ROOT)                                    # every path below is relative to the package
os.makedirs(LOGS, exist_ok=True)
os.makedirs(OUT, exist_ok=True)


def run(name, script, *script_args, stdout_to=None):
    """Run code/<script> with its arguments, with its console output in logs/<name>.txt (or in stdout_to, with
    the errors in the log). Stop on failure."""
    t0 = time.time()
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    with open(os.path.join(LOGS, name + ".txt"), "w") as log:
        target = open(stdout_to, "w", newline="\n") if stdout_to else log
        code = subprocess.run([sys.executable, os.path.join("code", script), *map(str, script_args)], env=env,
                              stdout=target, stderr=log if stdout_to else subprocess.STDOUT).returncode
        if stdout_to:
            target.close()
    print(f"  {name:20s} {'ok' if code == 0 else 'FAILED, see logs/' + name + '.txt'}  {time.time() - t0:6.0f}s",
          flush=True)
    if code:
        raise SystemExit(1)


def exhibits(solution):
    """Table 1, the number macros, the four figures, and the numbers quoted in the text, into output/."""
    print(f"exhibits from {solution}", flush=True)
    run("make_tables", "make_tables.py", f"{solution}/calibration.json", "--out", OUT)
    run("make_figures", "make_figures.py", solution, "--out", OUT)
    run("text_numbers", "text_numbers.py", solution, stdout_to=os.path.join(OUT, "text_numbers.txt"))


T0 = time.time()
if args.solve:
    print(f"solution ({args.threads} threads)", flush=True)
    run("solve", "solve.py", "--out", "data/recomputed", "--threads", args.threads)
    run("compare", "compare.py", "data/solution", "data/recomputed")
    exhibits("data/recomputed")
else:
    exhibits("data/solution")
print(f"done in {time.time() - T0:.0f}s; exhibits in output/", flush=True)
