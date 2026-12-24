# Paper experiments

Reproduction files for Section 5 of *A priori bounds for certified Krawczyk
homotopy tracking*. The directory numbers follow the original repository.
Use the following mapping for the revised paper.

| Paper | Directory | Archived inputs and results in `results/` |
| --- | --- | --- |
| 5.1, Table 1 | [03_two_variable_validation](03_two_variable_validation/) | `paper_table.csv` contains the counts, lengths and ratios for the positive diagonal branch |
| 5.2, Table 2 and Figure 2 | [01_benchmark_examples](01_benchmark_examples/) | `paper_table.csv` and `paper_boxplot_statistics.csv` use the same path records as 5.4 |
| 5.3, Figure 3 and Table 3 | [02_predictor_order_tradeoff](02_predictor_order_tradeoff/) | `paper_paths.csv` contains all 28 measurements and `paper_table_3_6.csv` reports the six-variable system |
| 5.4, Table 4 | [04_computational_efficiency](04_computational_efficiency/) | `paper_paths.csv` contains 720 records and `paper_table.csv` reports means or lower bounds and censoring counts |

## Check the paper without rerunning the trackers

From the repository root on the `complexity-experiment` branch, use Python
3.9 or later with its standard library.

```sh
p=experiments/paper_experiments
python3 "$p/reproduce.py" --check
python3 "$p/reproduce.py"
```

The first command checks the archived measurements, table calculations and
boxplot statistics. It also reports paired comparisons on completed paths.
The second writes fresh CSVs in each `results/generated/` directory. Figure 3
uses the `q,steps` columns of the cubic measurements grouped by `n`. The
archived inputs are never overwritten. The script rejects incomplete grids,
duplicate records, unexpected seeds and unrecognized run statuses.

## Rerun the experiments

Use a clone of this branch, including `src/internals/linear_algebra.jl`.
The experiment environment pins Nemo, AbstractAlgebra and FLINT separately
from the package environment. We used Julia 1.12.4 for Sections 5.2–5.4.
The two-variable comparison also runs on Julia 1.10.10 using only the
standard library.

```sh
p=experiments/paper_experiments
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
julia --project="$p" -e 'using Pkg; Pkg.instantiate()'
julia --project="$p" "$p/common/test_bounds.jl"

# Table 1, including the numerical projective path length
julia "$p/03_two_variable_validation/run.jl"
python3 "$p/reproduce.py" --rerun 5.1

# Short checks
julia --project="$p" "$p/01_benchmark_examples/run.jl"
CHT_ONLY_Q=3 julia --project="$p" "$p/02_predictor_order_tradeoff/run.jl"
CHT_ONLY_FAMILY=katsura julia --project="$p" "$p/04_computational_efficiency/run.jl"

# Full runs can take many hours. Section 5.4 also regenerates Section 5.2.
CHT_FULL=1 julia --project="$p" "$p/02_predictor_order_tradeoff/run.jl"
python3 "$p/reproduce.py" --rerun 5.3
CHT_FULL=1 julia --project="$p" "$p/04_computational_efficiency/run.jl"
python3 "$p/reproduce.py" --rerun 5.4
```

To regenerate just Section 5.2, run `01_benchmark_examples/run.jl` with
`CHT_FULL=1`, then use `--rerun 5.2`. The benchmark scripts also accept
`CHT_ONLY_N`, `CHT_ONLY_FAMILY=katsura|random_dense`, `CHT_START_PATH`,
`CHT_MAX_PATHS` and `CHT_ONLY_METHOD`. The cubic script accepts `CHT_ONLY_N`
and `CHT_ONLY_Q`. Each invocation replaces its own generated measurements,
so copy any partial run you want to keep before starting another one.
Only complete grids are summarized.

## Reading the records

- **5.1.** The system is `(x1*x2-h, x1-x2)` with `h=1+(m-1)t`. Both coordinates
  coincide. The two Krawczyk predictors and HL use outward-rounded integer
  intervals. The projective counts (`DMS`) agree in Float64 and 128-bit
  arithmetic. The projective length is integrated numerically in log(x).
- **5.2 and 5.4.** Each row identifies a family, dimension, method and
  one-based start path. The seeds are `10000+n` for Katsura and `20000+n`
  for dense quadratics. The paper uses `diagonal_start`. The methods are
  `adaptive` and `constant` for adaptive and a priori constant prediction,
  and `hermite` and `order3` for adaptive Hermite and a priori Taylor prediction.
  Section 5.2 averages per-path summaries over completed paths only (166
  constant and 180 Taylor). Figure 2 uses path 1 for the constant predictor.
  The five log statistics summarize the individual step sizes on a path.
  Blank fields indicate unavailable measurements. The archive contains
  path summaries, not the complete step sequences.
- **5.3.** Each dimension uses path 1 of a fixed dense cubic system with seed
  `20240626+n`. The Jacobian expansion includes all terms through degree
  `2q+1` for cubic systems. Timings are single measurements in seconds,
  excluding compilation warm-up and final endpoint refinement. The six
  positive orders for n=6 use the recorded sequential run. Times depend on
  the machine. The n=4, q=0 run stopped after 50,000 steps, plotted at the
  cutoff and marked `max_iterations`.
- **5.4.** Of 720 records, 613 reached the endpoint and 107 stopped at 50,000
  steps (93 adaptive and 14 a priori constant). Five earlier runs finished
  above that cutoff. Their observed counts are retained, and `step_limit`
  identifies those paths for replay. Use `status`, not a step-count threshold.
  For a group with censored paths we sum completed counts and the recorded
  cutoffs, divide by the full group size and round down to two decimals.
  The resulting strict lower bound is prefixed with `>`. The BL column
  comes from the original comparison and is carried forward unchanged.
  The external BL tracker is not included.

The shared benchmark file combines 450 local measurements with 270 records
from [GitHub Actions run 50348641548](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/50348641548).
The `source` column identifies the local runs or the corresponding artifact.
The polynomial routines in `common/` use the corrections from the
[rerun revision](https://github.com/klee669/CertifiedHomotopyTracking.jl/commit/509c2db1c686274c57e7ca0bc6b69dab80f1615b).
The original `03_univariate_validation/` and `archived_order3_run/`
remain available for historical comparisons only.
