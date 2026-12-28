# Sections 5.2 and 5.6: 44 inputs, 3,332 paired starts

This is a secondary analysis of existing records, not a new benchmark.
The two sources are GitHub Actions runs
[51547636712](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51547636712)
and [51599105699](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51599105699)
(only the three seed-1 ED cases). GL26 is excluded, not counted as a success
or a numerical failure. The results are conditional on this paired sample.
The four total-degree dense inputs alone account for 1,604 paths.
Path-level statistics are not system averages. The original results group
by input source; [the paper tables](../tables/) regroup by problem family.

## Reuse

For a new measurement instead of an archive audit, see the
[driver guide](../drivers/README.md). The optional main study requires algpath.

Run python3 -IB analyze.py from this directory. No Julia, Rust, network
access or additional Python packages are needed. The optional figure is
built with pdflatex -halt-on-error -output-directory=results bounds.tex.
The archives in tables/ are the original measurement tables, not the
certificate files themselves. sources.json records the archive hashes,
revision IDs and source runs. starts.json lists expected input counts.
The full archives with witnesses are in raw/; see ../raw.json for hashes.

- results/paths.csv: one record per (system, root). Unprefixed counters refer
  to Lazy. The direct methods are Julia (jl) and algpath in Arb mode (arb),
  with homogenization off/on. B for these methods is *accepted steps*.
  Rust trials and Rust Julia allocations are not available.
- system.csv, family.csv and subsets.csv: counts, sums and ratios of sums.
  The All row is a total, not an extra system. Subsets overlap.
- distributions.csv: equally weighted paths, with linearly interpolated
  percentiles at index (n-1)p in sorted order; one maximizer is identified.
- T_above_2B.csv: all 20 counterexamples to the empirical threshold T <= 2B.
- T.csv, C.csv: distinct plot coordinates with their multiplicities.

## Conventions

318 warm-up rows were removed from the source archives. The main cohort
omits the second Katsura-6 input (gl16; 64 starts) and two single-start
Newton controls (gl36, gl37). All 39,984 included measured rows (two rounds in
reverse order, six methods per start) report success. Times and allocations
are medians of two values per method and start before taking ratios or sums.
Both post methods use a shared HC trace per round, coarsening enabled,
affine coordinates, 256 bits, max depth 8, and one thread. Setup and
serialization are excluded. Six CPU models appear across jobs.
The 44 system totals reproduce the original paper/report.py table for
all six methods at its reporting precision. Counts agree across rounds.
The post endpoint regions agree exactly between policies. The Julia direct
regions overlap the post regions; no such test was logged for algpath.
These are consistency checks, not independent certificate replay.

N = accepted HC steps. B = accepted tubes. D = binary splits. M = B-D
advances on the original mesh. W = rejected nonadjacent trials. T = B+D+W.
C = C_HC + D counts distinct certified HC nodes plus midpoint certifications.
This C corresponds to C+D in notes using C for HC nodes alone. Eager has
C = N+1+D. Only Lazy uses the output-sensitive node bound. A trial is a
candidate tube, not a single arithmetic operation or a preconditioner attempt.

## Results

| Lazy | Ratio of sums | Path median | p95 | Maximum |
|---|---:|---:|---:|---:|
| B/N | 0.327 | 0.307 | 0.642 | 2.053 |
| T/N | 0.573 | 0.515 | 1.000 | 3.737 |
| C/N | 0.468 | 0.448 | 0.833 | 2.132 |
| T/B | 1.753 | 1.727 | 1.941 | 2.136 |
| C/B | 1.433 | 1.455 | 1.812 | 2.000 |
| D/B | 0.023 | 0 | 0 | 0.654 |
| W/B | 0.730 | 0.714 | 0.938 | 1.130 |
| Certification time / HC time | 5.059 | 4.589 | 38.648 | 2044.585 |

Both policies gave the same B, T, D, W and maximum depth on each path.
They need not give the same tube radii or certify the same point data.
The sums are N=130785, B=42752, T=74959, D=978, W=31229 and M=41774.
In Lazy, C=61270 includes 46084 final boundary nodes; Eager C=135095.
There are 39420 links per policy. 3241 starts have T <= N.
See results/subsets.csv for sums, maxima and all threshold counts,
and results/distributions.csv for quantiles and maximizing starts.

| Sum across starts | Lazy | Eager |
|---|---:|---:|
| Certification only, s | 1652.42 | 1733.60 |
| With HC, s | 1979.06 | 2060.24 |
| Serialized bytes (first round only) | 15781236 | 37423982 |
| Allocated GiB, certification only | 661.30 | 707.32 |
| Allocated GiB, with HC | 752.45 | 798.47 |

Allocations are cumulative Julia allocations, not process RSS or native
memory. Lazy and Eager store different node coverage. Their size difference
is not lossless compression of identical data.

The generated output-sensitive-plot.tex is the manuscript TikZ fragment.
It uses the same counts as results/T.csv and results/C.csv. Overlapping
observations are drawn once (289 and 397 distinct points respectively).
The grouped figure bounds.tex is an alternative view.
