# Sections 5.2 and 5.6: 47 inputs, 3,398 paired starts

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

318 warm-up rows were removed. All 40,776 measured rows (two rounds in
reverse order, six methods per start) report success. Times and allocations
are medians of two values per method and start before taking ratios or sums.
Both post methods use a shared HC trace per round, coarsening enabled,
affine coordinates, 256 bits, max depth 8, and one thread. Setup and
serialization are excluded. Six CPU models appear across jobs.
The 47 system totals reproduce the original paper/report.py table for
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
| B/N | 0.326 | 0.306 | 0.635 | 2.053 |
| T/N | 0.572 | 0.515 | 1.000 | 3.737 |
| C/N | 0.467 | 0.447 | 0.827 | 2.132 |
| T/B | 1.755 | 1.727 | 1.941 | 2.136 |
| C/B | 1.431 | 1.455 | 1.810 | 2.000 |
| D/B | 0.023 | 0 | 0 | 0.654 |
| W/B | 0.733 | 0.727 | 0.938 | 1.130 |
| Certification time / HC time | 5.093 | 4.669 | 38.616 | 2044.585 |

Both policies gave the same B, T, D, W and maximum depth on each path.
They need not give the same tube radii or certify the same point data.
The sums are N=134809, B=43955, T=77157, D=990, W=32212 and M=42965.
In Lazy, C=62920 consists of 47353 required final boundaries and 15567
other nodes. In Eager, C=139197. There were 40557 tube links per policy.
The maximum observed W/(M-1) for M>1 was 1.2, compared with the bound 3.
Summing W and 3(M-1) separately gives 27.14% utilization.

| Lazy bound | Actual / sum of bounds | Largest per-path fraction for B>1 |
|---|---:|---:|
| T <= 4B-3 | 77157 / 165626 | 34/61, dense4d4 #10 |
| C <= 4B-2 | 62920 / 169024 | 16/30, dense5d4 #342 |
| T <= 4B-2D-3 | 77157 / 163646 | 142/207, seed4-m7 #1 |
| C <= 4B-3D-2 | 62920 / 166054 | 16/30, dense5d4 #342 |

96 Wilkinson starts had B=N=T=1 and C=2, attaining both bounds.
Of the other 3302 paths, the largest T/B was 47/22 (dense4d4 #137).
T-2B = W-M; 20 paths have W>M, of which 18 have D=0.
3254 paths never split. The maximum depth was 3.
The ratios are observations, not universal improvements to the theorem.
In particular, on seed4-m7 the 38 HC steps correspond to 78 accepted
tubes, 51 splits, 13 other rejections and 142 trials. Its certification
time is 8.33 s against only 4.08 ms for HC.

| Sum across starts | Lazy | Eager |
|---|---:|---:|
| Certification only, s | 1669.13 | 1751.14 |
| With HC, s | 1996.85 | 2078.86 |
| Serialized bytes (first round only) | 16357403 | 38871096 |
| Allocated GiB, certification only | 671.52 | 718.02 |
| Allocated GiB, with HC | 762.93 | 809.42 |

Allocations are cumulative Julia allocations, not process RSS or native
memory. Julia direct off/on allocated 5189.10/3535.27 GiB. The post
time reduction with HC is 3.94% (4.06% on 3348 starts without recorded
post or HC JIT). This comparison does not measure replay time. The Lazy
and Eager files encode different node coverage, so the size reduction
is not lossless compression of identical data.
