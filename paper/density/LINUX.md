# Trace density: paired Linux experiment

## Results

[Combined table](four_paths.tsv) | [Per-call records and witnesses](linux-17751310045.zip)

The runner reported AMD EPYC 9V45, logical CPU 0. The timed Julia process
(including startup and warm-up, excluding the separate installation process)
peaked at 3,000,184 KiB. Julia reported zero compile time in all measured HC
and certification calls. All 96 certifications succeeded. Every paired
attempt sequence matched, and the 24 saved witnesses passed the structural
and endpoint checks. Radii need not match: at the highest density, 0/5
GL36 tubes and 51/79 ED tubes had identical radius vectors across policies.

On GL36, increasing N from 18 to 512 left (B,T,C_lazy)=(5,6,6) at all
six densities. At N=512, eager/lazy certification time was 290.44/36.16
ms; adding HC gave 338.95/84.67 ms. On ED, N increased from 39 to 512,
D fell from 44 to 11 and W rose from 14 to 60. B rose from 70 to 79 and
T from 128 to 150. At N=512, C fell from 524 (eager) to 86 (lazy) but
median certification times were 3.179 vs 3.161 s. The lazy policy was
faster in 24/24 GL36 pairs and 12/24 ED pairs. Neither path establishes
a general asymptotic time law. CHT still prepares a mesh from all N+1 points.
The plot shows min to max around the median, using distinct vertical scales.

The raw archive is GitHub artifact 17751310045, SHA-256
6eb1fd705324ac089e339bf082dcb8ce8231559c745b2ca9ae9f2db2b8161ed3.

[GitHub run 51541997723](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51541997723)
uses [experiment revision 3a1615e](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/3a1615e374851e01b5b854cc4a3453280ba4d978/bench_density),
with package source, Project and Manifest pinned to dev revision 4b2fee9.
No Apple Silicon pilot is pooled with this run.
This is one supplied start per system and one machine allocation; repeats are
timings of the same path, not independently sampled systems.

## Design

GL36 and ED seed 4, m=5. One pinned CPU on Ubuntu 24.04, Julia 1.12.6,
one Julia thread, one BLAS thread, 256-bit Acb, affine, maximum depth 8,
coarsening enabled. Each policy gets one full warm-up per system. For each
upper step limit (unrestricted or 1/k, k=32,64,128,256,512), build one
trace through the package on a prepared plan and share it across all
certifications. This changes HC's own steps; it is not resampling a fixed
polygonal line. Density changes the candidate boundary locations too.

Record four pairs per condition. Alternate the within-pair order across
rounds and conditions, and reverse density traversal on even rounds.
Compare certification medians; show the range of four observations, not a
confidence interval. GC inside the call is charged. Explicit between-call GC,
preparation, warm-up, serialization, counters collected by the driver after
the call, and auditing are excluded. The separate HC time includes starting
point refinement and homotopy construction on the prepared input, and has
only one observation per condition. HC-inclusive totals are that observation
plus the certification median. They are not independent end-to-end trials.

- N = accepted HC steps, samples = N+1.
- B = accepted tubes. T = all tube candidates, including failures.
- D = midpoint splits. W = rejections shortened at existing HC samples.
  On these successful serial paths T = B + D + W, M = B - D.
- C_HC = certified original HC nodes, including boundaries tested and later
  rejected. C = C_HC + D counts all certified nodes including new midpoints.
  This differs from the older Stage 8 column called C, which counts C_HC.
- Eager certifies and checks membership of all refined trace nodes; lazy
  certifies candidate boundaries. Both require a linked path on [0,1].
  A successful lazy run alone says nothing about skipped trace points.

## Reproduce

In a fresh checkout of the experiment revision, run the shell commands below,
or use the exact workflow in .github/workflows/trace-density.yml.

    export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=2
    julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate(;allow_autoprecomp=false); import CertifiedHomotopyTracking'
    cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
    taskset -c "$cpu" julia --project=. --startup-file=no -t1 bench_density/run.jl

Use a fresh output folder for each run. Against the downloaded raw/ folder,
run these commands from the directory containing this note:

    python3 -B audit.py gha-51541997723/raw
    cd gha-51541997723
    gnuplot ../density.gp

The audit checks the recorded trace and attempt digests; reconstructs B, T,
W, D and node counts from the visited intervals; matches the sequence of
approved intervals and degrees to the witness; checks the eager interior
node times; and compares endpoints using exact rational arithmetic. It tests
containment of the contracted node boxes within the default isolation boxes
at the two ends. This is a consistency check on successful CHT runs, not an
independent re-evaluation of the Rouché inequalities. Same mesh means same
ordered attempted intervals, last inverse degree and decisions, not equality
of all certificate coefficients or radii.
