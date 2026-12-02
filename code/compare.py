"""compare.py -- how close a recomputed solution is to the stored one.

Compares, node by node, the bond price, the value function, and the policies of two solutions on the same grid,
and lists the moments of Table 1 and the loss for both.

  python code/compare.py [data/solution] [data/recomputed]
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import episodes as ep
import parameters as P

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    a_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data", "solution")
    b_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "data", "recomputed")
    a, b = ep.load(a_dir), ep.load(b_dir)
    print("stored:     %s\nrecomputed: %s\n" % (a_dir, b_dir))
    for k in ("B", "K", "z"):
        if a[k].shape != b[k].shape or np.abs(a[k] - b[k]).max() > 1e-12:
            raise SystemExit("the two solutions are on different grids (%s)" % k)
    g = a["g"] / a["g"].sum()                     # ergodic density of the stored solution, for weighted gaps
    print("%-28s %12s %12s" % ("field, |recomputed - stored|", "largest", "mean, ergodic"))
    for k, name in (("q", "bond price q"), ("V", "value V, relative"), ("d", "default intensity d"),
                    ("inv", "investment rate"), ("c", "consumption, relative"), ("SB", "drift of debt"),
                    ("SK", "drift of capital")):
        gap = np.abs(b[k] - a[k])
        if "relative" in name:
            gap = gap / np.abs(a[k])
        print("%-28s %12.1e %12.1e" % (name, gap.max(), (g * gap).sum()))

    def cal(d):
        with open(os.path.join(d, "calibration.json")) as fh:
            return json.load(fh)
    ca, cb = cal(a_dir), cal(b_dir)
    print("\n%-16s %8s %10s %10s" % ("moment", "data", "stored", "recomputed"))
    for k, t, _ in P.TARGETS:
        print("%-16s %8.3f %10.4f %10.4f" % (k, t, ca["mc"][k], cb["mc"][k]))
    print("%-16s %8s %10.4f %10.4f" % ("loss", "", P.loss(ca["mc"]), P.loss(cb["mc"])))
    sb = b["meta"]["solver"]
    print("\nrecomputed solution: %s in %d steps, residuals %.1e (value), %.1e (price)" % (
        "converged" if sb["converged"] else "NOT converged", sb["iters"], sb["resV"], sb["resq"]))


if __name__ == "__main__":
    main()
