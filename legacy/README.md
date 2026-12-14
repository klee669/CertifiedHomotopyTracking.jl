# Regression reference only

This tree freezes the pre-migration module (including the former Krawczyk
posteriori and direct trackers) and its tests. It is not included by the
package, registered as a backend, or loaded by the ordinary test suite.
The examples/ directory here archives the original scripts and results.
Some predate even this snapshot and use older APIs or write files. For
interactive use see [the current examples](../examples/README.md).

Run the old tests in their own Julia process from the repository root:

    julia --project=. --startup-file=no legacy/test/runtests.jl

The port reference in reference/ is taken from the Julia-only experimental
snapshot a838f8a64560bb5fadd1dfb23770c997a7a3051f. The paired comparison
uses that snapshot's direct step policy and the frozen Rouché implementation,
not the retired public track_path. Run:

    julia --project=. --startup-file=no -t1 test/regression.jl

Both sides prepare the input and warm up before timing. Measurements include
HC trace generation for posteriori. They exclude preparation, compilation of
the test harness, and the forced GC between samples. Do not optimize this
reference: all active development belongs in src/.

The optional ED graph test is separate from the performance comparison:

    julia --project=. --startup-file=no test/ed_monodromy.jl 1 57 4

It compares the certified permutations to the historical GAP lists in
`legacy/examples/irreducible_surface_optimization/surface_optimization_8.txt`.
The labels vary with the graph and discovery order. The test checks group
equality up to a relabeling, not equality of the individual loop generators.

## Migration baseline

[Linux paired run](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/49135783739)
at 34c3042, Julia 1.12.6, one pinned AMD EPYC 7763 core, one BLAS thread.
See the paired job; the separate ED graph job was not part of these
timings. The subsequent solver change only affects vertex matching.
Medians of 6 warm trials per side (4 for the long direct path), alternating
AB and BA. MB counts Julia-allocated bytes divided by 10^6, not peak RSS.

| Problem | Engine | Reference ms | Package ms | Reference MB | Package MB |
| --- | --- | ---: | ---: | ---: | ---: |
| Polynomial n=2 d=3 | Direct | 0.607 | 0.471 | 0.294 | 0.284 |
| Polynomial n=2 d=3 | Posteriori | 2.419 | 2.488 | 0.549 | 0.549 |
| Polynomial n=4 d=4 | Direct | 1.129 | 0.930 | 0.731 | 0.712 |
| Polynomial n=4 d=4 | Posteriori | 6.331 | 6.093 | 2.272 | 2.270 |
| Rational n=2 d=3 | Direct | 0.980 | 0.823 | 0.546 | 0.535 |
| Rational n=2 d=3 | Posteriori | 6.671 | 6.889 | 3.863 | 3.862 |
| ED seed 4 m=5 | Direct | 23899.649 | 21376.104 | 6208.686 | 6099.599 |
| ED seed 4 m=5 | Posteriori | 3293.986 | 3281.104 | 977.167 | 977.169 |

Each comparison first checked the endpoint enclosures with `isequal`.
For ED, both direct runs took 20658 steps and ended at 69 bits; both
posteriori runs accepted 70 tubes, rejected 58 candidates and split 44
times, with identical links. ED timings ranged from 23.203 to 24.492 s
before and 20.559 to 22.386 s after for direct, 3.109 to 3.387 s before
and 3.147 to 3.473 s after for posteriori. These are not speed guarantees.
The ED monodromy graph is a different problem (m=3, five vertices).

## ED graph check

[Linux graph run](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/49137704714)
at 57c6952: 466 package tests passed. Each graph had 8 isolated roots
at each of 5 vertices, 10 complete edge bijections, and 6 loop
permutations. GAP checked transitivity, order 1152 and conjugacy to
S4 wr S2 in S8. A separate exact permutation closure check on the logs
found the following relabelings to the historical group:

| RNG seed | Certified correspondences | Transport attempts | New labels mapped to old labels |
| --- | ---: | ---: | --- |
| 1 | 80/80 | 80 | 1 4 2 3 6 5 7 8 |
| 4 | 80/80 | 86 | 1 2 3 4 6 5 7 8 |
| 57 | 80/80 | 80 | 1 2 4 3 6 5 8 7 |

Six directed transports on seed 4 failed during HC tracing. Their
correspondences were proved from the opposite direction along the same
edges, not inferred by permutation completion. Transport counts exclude
internal HC retries.
