# Section 5.5: polynomial preconditioning

One paired ablation on the 12 Section 5.3 traces. This sample is purposive, not
the full benchmark. The identifiers starting with gl are file keys only;
results.csv uses the problem labels.

- [Experiment](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/a4b901c3f702974b3b3e5a66d241a342a8848dca), [Linux run](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51920408310).
- Parent b04374770476e54720bc23b7f15a361e6827cea6 has the same CHT source as
  4b2fee9. Original archives: [simple, Katsura](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51780196904),
  [dense, geometry](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51781413277).
  Only the raw numerical meshes and adaptive witnesses were taken from the
  earlier experiments; the old times in baseline.csv are not used for comparison.
- The Julia harness checks that reconstructing the standard adaptive run from
  every saved trace yields exactly the original certificate bytes. No HC calls.

## Design

The normalized parameter v runs from 0 to 1 on each proposed interval. Use
the constant inverse at 1/2 (fixed), interpolate at 0 and 1 (linear), at
0,1,1/2 (quadratic), or use the original quadratic with one cubic retry at
0,1,1/2,1/4 if needed (adaptive). The inverses are sampled on the cubic
Hermite curve. This is not an optimization over all constant complex matrices.
The standard proposal, higher-column refinement, strict interval bounds and
endpoint tests are the same, including on rejected attempts. Each variant
gets its own radius search. Bernstein bounds use actual polynomial degree.

1. Frozen: compare each of the 424 attempts reconstructed from the original
   adaptive controller, including inserted midpoint candidates. Reuse both
   certified boundary nodes. Recompute and assert bitwise equality of all
   Hermite polynomials and radius floors. Include curve construction, inverse,
   radius search and approval in time; exclude node preparation. The 245
   originally accepted intervals define a fixed partition, not a balanced
   random sample. 'kept' counts these passes, 'rescued' counts passes on the
   other 179. 'complete' means every interval on that exact partition still
   passes without any subdivision. No minimum-cover inference.
2. Path: same raw HC coordinates with a fresh lazy node cache, standard
   adaptive coarsening and bisection to depth 8, affine, 256 bits. A
   different decision can change all later proposals. Time includes node
   certification, retries, discarded proposals, bisection and linkage, not
   HC, compilation of the input, serialization or independent replay.
   B=accepted, T=all candidates, R=T-B, D=inserted midpoints, C=certified HC
   nodes plus D. Each interval counts once; the adaptive retry is charged in
   time and not a new interval. Cubic counts successful retries only.
   For failures B,T,R and time are for the attempted prefix, never a full path.
   Compare speeds on the common successful cases. A rejection or depth limit
   is not an impossibility proof.

Within case, one pinned Linux core, Julia 1.12.6, one BLAS and Julia thread.
Warm each combination, then four orders 1243/2314/3421/4132. Full GC before
each timed run, outside its timer. Check exact equality of signatures including
times, radii, decisions and degrees across repetitions. Check all links, exact
starting centers and endpoint enclosures; separately load and verify every
complete chain, with a branch-only extension for degrees 0 and 1. This checker
does not call the generator's radius search but shares the input and arithmetic.
Do not use the experimental degree-0/1 files with a stock degree-2/3 reader.

## Reproduce

In the release-based snapshot use `python3 -B paper/drivers/run.py moving`
from the repository root. The driver sets up the ablation copy automatically.
The commands below describe only the original historical checkout.

At the linked experiment revision, after instantiation as in .github/workflows/toms-moving.yml,
run in separate processes, one core each, each with an empty out/ folder:

    julia -t1 --project=. --startup-file=no paper/moving.jl gl36 gl2 wilk20:12
    julia -t1 --project=. --startup-file=no paper/moving.jl kat6 kat7 gl9
    julia -t1 --project=. --startup-file=no paper/moving.jl gl37 dense4d3 dense5d3
    julia -t1 --project=. --startup-file=no paper/moving.jl seed4-m5 lines27-green-1
    julia -t1 --project=. --startup-file=no paper/moving.jl seed4-m7

For the bundled data, run python3 -IB analyze.py --complete here. The script reads the ZIPs, not
code from the archives. results.csv gives path medians, timings.csv gives
individual trials, candidates.csv gives the exact paired outcomes, and
the two totals tables sum per-path medians, not concurrent elapsed time.
Runner CPUs can differ across paths, never across methods on one path.

## Observations

On the 424 adaptive proposals, 40 passed under all four variants, 35 under
linear/quadratic/adaptive only, 149 under quadratic/adaptive only, 21 under
adaptive only, and 179 under none. Each accepted set was nested on this
sample, not a theorem. In particular, a cheap rejection on a frozen interval
does not measure the cost of covering it.

|Path set|Policy|Success|Accepted|Rejected|Inserted|Seconds|
|---|---|---:|---:|---:|---:|---:|
|Non-ED|Fixed|10/10|198|160|61|1.403|
|Non-ED|Linear|10/10|119|77|11|0.937|
|Non-ED|Quadratic|10/10|101|61|3|0.943|
|Non-ED|Adaptive|10/10|97|57|2|1.087|
|ED|Fixed|0/2|1633*|1599*|1589*|379.543*|
|ED|Linear|2/2|454|424|384|33.427|
|ED|Quadratic|2/2|165|139|111|12.709|
|ED|Adaptive|2/2|148|122|95|12.608|

Starred entries count two **failed prefixes** at depth 8, with left boundary
t=0.8860646173 and 0.9586677301, not completed paths. All 46 completed
chains passed separate replay (1,282 tubes, 1,236 links) and exact endpoint
comparison. No compilation was recorded in the 384 timed calls. The four
round-wise sums range from 13.43 to 14.00 s for quadratic and 12.99 to
14.35 s for adaptive; no overall timing advantage is resolved between them.
The adaptive policy used fewer tubes on five paths and tied on the other seven.
The two ED examples contribute 17 of its 21 tubes saved vs quadratic.
The linear strategy on the 10 non-ED cases used fewer tubes and had a
smaller time median than the midpoint inverse on every case.

Use comparison.csv for publication tables: it separates failed prefixes.
The rows labelled all_attempts in path_totals.csv include work to failure.
The ZIP files in this directory are the original artifacts, not edited
repackagings. If nightly.link is unavailable, use the artifacts in the GitHub
run linked at the top. The analysis checks the local archive digests.
