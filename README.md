# Arrears, Investment, and the Persistence of Crises

Replication package for Gabriel Mihalache, *Arrears, Investment, and the Persistence of Crises*.

Author: Gabriel Mihalache, The Ohio State University, [gmihalache.com](https://gmihalache.com/),
[mihalache@gmail.com](mailto:mihalache@gmail.com). The paper is at
[gmihalache.com/docs/M_arrears_investment.pdf](https://gmihalache.com/docs/M_arrears_investment.pdf).

The package reproduces every exhibit of the paper and its online appendix, and every computed number quoted in the
text. It can do so in two ways:

| Command | What it does | Time |
|---|---|---|
| `python run_all.py` | builds the exhibits from the solution stored in `data/solution/` | 2 minutes |
| `python run_all.py --solve` | solves the model at the reported parameters from a cold start, compares the new solution with the stored one, then builds the exhibits from the new solution | 8 minutes on 4 cores |

Every result in the paper comes from one solution of the model, at one set of parameters. Figures 1 to 3, Figure
OA.1, and the numbers quoted in the text come from simulations of that solution; Table 1 comes from the moments
the solver computes.

The model, in brief. A sovereign borrows with long-term bonds, invests in capital that is costly to adjust, and
can default partially: it withholds a share of its debt service (the default intensity), and the missed payments
are added to its debt as arrears. It keeps access to the bond market while in default. Lenders do not buy new
bonds below a floor on their price, the underwriting standard. Productivity follows a mean-reverting diffusion.
The state is debt, capital, and productivity, and the solution is the value function of the sovereign, the price
of its bonds, and its policies on a grid of these three variables. The ergodic set is where the stationary
distribution of the state puts mass. The paper has the details.

## Requirements

For both commands:

- Python 3.10 or later, with the packages in `requirements.txt`:
  ```bash
  pip install -r requirements.txt
  ```
- A LaTeX distribution with `pdflatex` on the `PATH` and the packages `mathpazo` (psnfss), `amsmath`, and
  `amssymb`. Matplotlib renders the figures through `pdflatex` (pgf backend), so that they use the font of the
  paper.

For `--solve`, in addition, a Fortran compiler and MKL:

- Windows: the Intel oneAPI HPC Toolkit (the `ifx` compiler and MKL) and the Visual Studio Build Tools with the C++
  workload, which `ifx` uses to link. `code/oneapi_env.bat` looks for oneAPI in its default folder, or in the folder
  that the environment variable `ONEAPI_ROOT` names.
- Linux: the same toolkit, with its environment loaded (`source /opt/intel/oneapi/setvars.sh`, or a module on a
  cluster) and `make`.

`run_all.py --solve` compiles the solver the first time it runs (`code/build.bat` on Windows, `code/Makefile`
elsewhere) into `code/bin/`. To compile it by hand: `code\build.bat` on Windows, `make -C code` on Linux.

Tested with Python 3.14, numpy 2.4, matplotlib 3.11, MiKTeX, and Intel oneAPI 2026.1 with Visual Studio 2026 Build
Tools, on Windows 11 with a 4-core Intel i5-1145G7.

## Layout

| Path | Contents |
|---|---|
| `run_all.py` | the driver |
| `code/` | the solver (Fortran), its build scripts, and the Python scripts |
| `data/solution/` | the stored solution behind every exhibit, with the calibration in `calibration.json` |
| `output/` | the exhibits (created by `run_all.py`) |
| `logs/` | console output of each step (created by `run_all.py`) |

Every script starts with a description of what it computes, reads, and writes.

## 1. Exhibits from the stored solution

```bash
python run_all.py
```

reads `data/solution/` and writes the exhibits to `output/`. It solves nothing. `data/solution/` holds what
`code/solve.py` writes at the reported parameters (Section 2). The `.tex` files hold the body of Table 1 and four
macros for the numbers of the calibration quoted in the text; the paper reads both with `\input`.

| Exhibit | File in `output/` | Script |
|---|---|---|
| Table 1 | `tab_calibration.tex` | `make_tables.py` |
| Figure 1 | `episodes.pdf` | `make_figures.py` |
| Figure 2 | `experiments.pdf` | `make_figures.py` |
| Figure 3 | `mechanism.pdf` | `make_figures.py` |
| Figure OA.1 | `state.pdf` | `make_figures.py` |
| Text: the calibration (loss, standard, grid, share of the ergodic set where the standard binds) | `numbers.tex` | `make_tables.py` |
| Text: everything else | `text_numbers.txt` | `text_numbers.py` |

`text_numbers.txt` lists every number the text quotes that is not in Table 1 or `numbers.tex`, in sections
labeled A to H: default episodes, debt, investment and output, the experiments of Figure 2, and the return to
capital.

The figures and `text_numbers.txt` come from one simulation: 2,000 paths of 300 years, the first 100 years of each
discarded, with seed 11 (`episode_data` in `code/make_figures.py`, which calls `code/episodes.py`). A default
episode is a spell of default that follows at least three years of full repayment. It ends once the sovereign has
repaid in full for a year. `make_figures.py` and `text_numbers.py` each run the simulation, which takes about 30
seconds.

To run the three steps by hand:

```bash
python code/make_tables.py data/solution/calibration.json --out output
python code/make_figures.py data/solution --out output
python code/text_numbers.py data/solution > output/text_numbers.txt
```

## 2. Solving the model

```bash
python run_all.py --solve [--threads N]
```

solves the model at the reported parameters into `data/recomputed/`, compares the new solution with the stored one
(`logs/compare.txt`), and builds the exhibits from the new solution into `output/`. `N` is the number of OpenMP
threads of the solver (default: the number of cores, at most 8). Nothing in `data/solution/` is overwritten.

The parameters, the grid, and the settings of the solver are in `code/parameters.py`. `code/solve.py` passes them
to the solver on its command line. The solver starts from its own initial guess, with the bond price equal to one
everywhere. It first solves on a coarse grid and carries that solution over to the full grid of
81 x 41 x 33 = 109,593 nodes in debt, capital, and productivity. It stops when the largest change in the value
function and in the bond price over a time step are both below 1e-6. It then computes the ergodic distribution and
simulates 16 paths of 25,000 years for the moments of Table 1. The Monte Carlo simulation draws from the MKL random
number generator with a fixed seed for each path, so its moments depend only on the solution.

| Step | Writes | Time on 4 cores |
|---|---|---|
| `solve.py` | `data/recomputed/`: `solution.bin`, `grids.bin`, `meta.json`, `log.txt`, `calibration.json` | 5.5 minutes |
| `compare.py` | `logs/compare.txt` | seconds |
| the exhibits, as in Section 1 | `output/` | 2 minutes |

What to expect. The solver converges after 1,953 time steps (`data/recomputed/log.txt`). On the machine above,
the recomputed solution is identical to the stored one, node by node, and so are the exhibits. With another
compiler, processor, or number of threads, expect differences at the tolerance of the solver. `logs/compare.txt`
reports the largest difference in each field and the moments of Table 1 for both solutions.

### The solver

`code/partial_capital.f90` solves the Hamilton–Jacobi–Bellman equation of the sovereign and the pricing equation
of the bond on a three-dimensional grid with an upwind finite-difference scheme, by implicit time-stepping. It
uses OpenMP across nodes and MKL for random numbers. Its options are on the command line, and `solve.py` sets all
of them that affect the solution.

The output files:

- `solution.bin`: eight fields in double precision, each on the grid with productivity varying fastest, then
  capital, then debt: the value function, the bond price, the drift of debt, the drift of capital, consumption,
  the default intensity, the investment rate, and the ergodic density. `load` in `code/episodes.py` reads it.
- `grids.bin`: the grids of debt, capital, and productivity, one after the other.
- `meta.json`: the parameters, diagnostics of the solver, moments computed from the ergodic distribution, and
  moments from the Monte Carlo simulation (`mc`), which Table 1 reports.
- `log.txt`: the console output, with the moments and the mass of the ergodic distribution at the edges of the
  grid.
- `calibration.json`, written by `solve.py`: the calibrated parameters (`x`), the level of the standard (`level`),
  the fixed parameters, the targets with their weights, the Monte Carlo moments, and the loss.

## 3. The calibration

Eight parameters are calibrated: the four parameters of the cost of default, the discount rate, the persistence
and the volatility of productivity, and the adjustment cost of capital. The recovery rate, the maturity, the share
of capital, and the rate of depreciation are fixed. The twelve targets are the eleven moments of Arellano,
Mateos-Planas, and Rios-Rull (2023), with the weights of their loss, and the standard deviation of investment
relative to output. The loss is the weighted sum of squared proportional deviations from the targets
(`loss` in `code/parameters.py`). At the reported parameters it is 0.436.

The level of the underwriting standard, a bond price, is not a free parameter. It is the lowest level, on a menu
from 0.300 to 0.900 in steps of 0.025, at which the solution is admissible (`admissible` in `code/parameters.py`):
the solver converges, and the stationary distribution puts no more than 1e-10 on the last two nodes of the debt
grid, no more than 1e-6 on states where the sovereign in full default still issues debt, and no more than 1e-6 on
the two lowest and the two highest capital nodes. At the reported parameters the level is 0.4. `solve.py` checks
that the solution at this level is admissible.

## Data

The package contains no empirical data. The published numbers it uses are typed into the code, each with its
source:

- The targets of Table 1, in `code/parameters.py`: Arellano, Mateos-Planas, and Rios-Rull (2023), Table 4, and,
  for investment, Uribe and Schmitt-Grohé (2017), Table 1.1. The data for the two untargeted moments of Table 1
  that have one, the mean spread and the volatility of consumption relative to output, are in
  `code/make_tables.py`.
- The published estimates drawn in Figure 1, in `BENCH` in `code/make_figures.py`: Kuvshinov and Zimmermann
  (2019), Tables 4 and 7; Farah-Yacoub, Graf von Luckner, and Reinhart (2024); Gordon and Guerrón-Quintana (2018),
  Figure 1; and Arellano, Mateos-Planas, and Rios-Rull (2023), Table 1. The comment next to each value gives the
  table or page it comes from.

## References

- Arellano, Cristina, Xavier Mateos-Planas, and José-Víctor Ríos-Rull. 2023. "Partial Default." *Journal of
  Political Economy* 131 (6): 1385–1439.
- Farah-Yacoub, Juan P., Clemens M. Graf von Luckner, and Carmen M. Reinhart. 2024. "The Social Costs of Sovereign
  Default." NBER Working Paper 32600.
- Gordon, Grey, and Pablo A. Guerrón-Quintana. 2018. "Dynamics of Investment, Debt, and Default." *Review of
  Economic Dynamics* 28: 71–95.
- Kuvshinov, Dmitry, and Kaspar Zimmermann. 2019. "Sovereigns Going Bust: Estimating the Cost of Default."
  *European Economic Review* 119: 1–21.
- Uribe, Martín, and Stephanie Schmitt-Grohé. 2017. *Open Economy Macroeconomics*. Princeton University Press.

## License

Everything in this package is dedicated to the public domain under
[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). See `LICENSE`.
