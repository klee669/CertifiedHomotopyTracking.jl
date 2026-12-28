# Section 5.3: fixed-trace coarsening study

This is a separate, purposive sample, not an extension of the 3,332-instance
sum in Section 5.2. The selected inputs cover short and long meshes, two
Newton homotopies and two ED paths requiring substantial bisection. Input
keys starting with "gl" are file identifiers only; comparison.csv gives
the mathematical labels. The base ED surface is from T. Duff, Example 5,
https://arxiv.org/pdf/2503.17884#page=18 (exponent 3). The two paths here
use the modified exponents 5 and 7.

## What is varied

One HC trace is generated in the benchmark process for each starting root.
All three policies receive that same trace, with a fresh lazy node cache per
call. All use affine 256-bit certification, the same cubic construction,
preconditioner, radii, tube test, start and link tests, and depth limit 8.

- Consecutive: try each adjacent HC pair. A failed pair can still bisect.
- Whole: try both ends first. After rejection divide at the interior HC
  point nearest the time midpoint (earlier in a tie); recurse left then
  right. Use the package bisection routine for a failed adjacent pair.
- Adaptive: use the standard nearest-node controller in CertifyTrace.

Lazy certification proves the connected chain, not inclusion of every
skipped numerical sample. C counts distinct refined HC nodes plus the D
inserted midpoints. T counts all tube attempts. W = T - B - D is the
number of rejected non-adjacent proposals. The whole-first tree satisfies
T = 2B - 1. Smaller B need not imply smaller T or lower wall time.

## Timing

Within each case, one Julia thread and one BLAS thread on the same pinned
logical CPU. After warm-up, run all six orders of the three policies.
Report per-path median certification time and cumulative Julia allocations
(not RSS); min/max and maximum recorded JIT time are in summary.csv.
Timing includes node refinement, unsuccessful attempts, bisection and chain
assembly. It excludes HC generation, preparation, explicit GC between
calls, post-run checks, serialization and the exhaustive graph experiment.
Do not add HC timings from a different run. CPU models vary by job.

## Checks and files

Each chain must cover [0,1] and pass all links, with exactly the same
start center and endpoint enclosure as the public API reference in that
job. All repetitions must match the policy's sequence of endpoints,
decisions, preconditioner degrees and radii. A serialized witness for
each policy is in the corresponding archive. This is not an independent
arithmetic replay of each witness.

For N <= 36, test every pair of original HC nodes using the same lazy tube
test. Compute the shortest chain on accepted edges by dynamic programming.
Reconstruct it and check its links and endpoint. shortest.csv gives the
zero-based HC indices. The minimum is conditional on this fixed candidate
constructor and grid, not the mathematical minimum over all certificates.
The nonprefix_rows column counts starting nodes with a rejected pair
followed by an accepted pair at a later end time.
The decreasing_pairs column counts drops in the furthest accepted index
as the left endpoint advances, using the current index if none passes.
If this count is zero, taking the furthest accepted index at each step
reaches at least as far as any other path with the same step budget,
by induction. This is an observation about a finite table, not a general
monotonicity assertion about the tube test. The farthest columns are an
untimed diagnostic using the full table, not a fourth timed algorithm.

Run `python3 -IB analyze.py --complete` in this folder. The offline
analysis checks archive digests, exact endpoint records and counts. It
also replays controller choices from the pair tables and independently
computes distances by breadth-first search. reference.csv records the
original benchmark counts and first lazy witness hashes. Those come from
separate HC runs; same_as_main tests byte equality of the exported witness,
not equality of the full HC meshes. The Boolean is not a correctness test.

## Provenance

- [Benchmark source](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/b04374770476e54720bc23b7f15a361e6827cea6).
  Package source, Project and Manifest match CHT 4b2fee9. Julia 1.12.6;
  HC 2.21.0.
- [First run](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51780196904):
  simple and katsura completed. Two jobs could not install the GAP
  dependency CrISP and stopped before timing.
- [Retry](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51781413277):
  only dense and geometry, with the versioned CrISP 1.4.8 download URL,
  same verified archive and tree hashes. The benchmark driver was unchanged.
- downloads.json lists the four result archives and checksums. Local analysis only
  needs the four result archives, downloads.json, reference.csv and analyze.py.

In this snapshot use `python3 -B paper/drivers/run.py coarsening` at the root.
From the historical checkout with the locked environment instantiated, run
the following in four separate Julia processes, each on one logical CPU:

```sh
julia -t1 --project=. --startup-file=no paper/coarsening.jl gl36 gl2 wilk20:12
julia -t1 --project=. --startup-file=no paper/coarsening.jl kat6 kat7 gl9
julia -t1 --project=. --startup-file=no paper/coarsening.jl gl37 dense4d3 dense5d3
julia -t1 --project=. --startup-file=no paper/coarsening.jl lines27-green-1 seed4-m5 seed4-m7
```
