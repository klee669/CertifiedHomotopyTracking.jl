# A posteriori certification of homotopy paths: reproduction guide

The package in this snapshot is [CHT v2.1.0](https://github.com/klee669/CertifiedHomotopyTracking.jl/releases/tag/v2.1.0).
The experiment records have **two time origins**. Sections 5.2-5.6 and
certificate generation in Section 5.7 reuse the measurements underlying the
preprint. Only loading and verification in Section 5.7 were retimed on
[Linux with v2.1.0](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/52348822072).
Both versions of Table 7 refer to exactly the same files. The original
[paper-experiments-v1](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/paper-experiments-v1/paper)
archives are unchanged; that tag summarized a larger cohort.

## Read the results

| Section | Table or figure | Inputs, logs and methodology |
|---|---|---|
| 5.1 Setup | [CPU models](tables/5.1-hardware.csv) | [44 problems](benchmark/starts.json), [inputs](inputs/) |
| 5.2 Numerical tracking | [Table 2: examples](tables/5.2-examples.csv), [totals](tables/5.2-cost.csv), [Figure 4: TikZ](benchmark/output-sensitive-plot.tex) | [Per-path data](benchmark/results/paths.csv), [work per tube](benchmark/README.md) |
| 5.3 Coarsening | [Table 3](tables/5.3-coarsening.csv) | [12 traces](coarsening/README.md) |
| 5.4 Trace density | [Table 4](tables/5.4-density.csv) | [All 24 settings](density/four_paths.tsv), [design](density/README.md) |
| 5.5 Preconditioning | [Table 5](tables/5.5-preconditioning.csv) | [12 paths and 424 frozen candidates](preconditioning/README.md) |
| 5.6 Direct trackers | [Table 6](tables/5.6-trackers.csv) | [All systems](benchmark/results/system.csv), [timing](benchmark/README.md) |
| 5.7 Verification | [Table 7: preprint](tables/5.7-verification-arxiv.csv), [v2.1.0](tables/5.7-verification.csv) | [6,664 records](verification/v2.1.0/per_file.csv), [method](verification/README.md) |
| 7 Outlook | [Theorem](lean/Demo.lean), [output](lean/Demo.log) | [Lean instructions](lean/README.md), [two-tube example](lean/two.wit) |

## Reproduction levels

From the repository root, Python 3.10+ (standard library, assertions on)
and the system patch utility suffice for the offline audit:

```sh
sh paper/check.sh
```

This command checks saved data and hashes, regenerates the tables and
Figure 4 data, audits coverage and endpoints, tests the driver comparison
code, and applies the ablation patch to a disposable copy. It does not
execute Julia, Rust, or Lean and is not a new proof of the enclosures.
It creates derived witness/, replay/ and paper/density/gha-*/ directories.
Use a clean source copy; the scripts regenerate tracked summaries in place.
For a quick reformat of existing summaries use python3 -IB paper/tables.py.

**To actually verify a stored pair or repeat a full experiment**, follow
[the driver instructions](drivers/README.md). Each study is opt-in. New
measurements go under runs/, never into the archived tables. Lean is an
independent, single-example project and does not need the benchmark files.

## Cohort

* 48 original input directories: the eight-variable sampled cubic
  (gl26) timed out and is not a success or a numerical failure. The
  archived 47 completed inputs contain 3,398 paired starts. For the main
  tables remove the second Katsura-6 input (gl16, 64 starts) and two Newton
  controls (gl36 and gl37, one each). The retained Katsura-6 key is kat6.
  No starts are dropped within a retained input.
* This leaves 3,332 **path instances** across 44 problems. gl24 and gl25
  contain 100 draws with replacement each, not 100 distinct roots (54
  and 95 distinct input lines). ED is grouped by exponent over four seeds,
  and both cubic surfaces share one row. The 34 comparison rows cover
  exactly the same 3,332 instances as Table 2 and both versions of Table 7.
* The individual examples in Table 2 use the separate Table 3 study.
  In particular gl36-1 has N=19 there and N=18 in the density sweep;
  do not substitute a trace from a different experiment.
* gl1-gl6 identify dense degrees 10,20,30,40,50,100; gl9-gl11 are dense
  bivariate degrees 5,10,20; gl15 and gl17 are Katsura 4 and 8. gl24
  and gl25 are cubics in 4 and 6 variables, gl36 and gl37 their
  dimension-matched Newton controls. A case suffix is a one-based root ID.
* In Table 5, blanks indicate incomplete runs, not zero cost. The fixed
  matrix reaches the depth limit on both ED paths. The adaptive strategy
  (cubic retry) tries quadratic first.

## Provenance and timing

The root source, Project.toml and Manifest.toml match v2.1.0
(df70e54175ba1a24a9aed886ecaa8421c794e066); see the [source digests](drivers/release.sha256).
The original standard runs use the [4b2fee9 snapshot](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/4b2fee9084f1e93eb161c872455169630c2d622c),
not the registered v2.0.1 despite its historical project version field.
Relative to it, the v2.1.0 production src changes are confined to the
verifier's Jacobian implementation and its module include. The locked
dependency versions are unchanged. Section 5.5 additionally uses an
experiment-only preconditioning variant. Section 7 uses its own witness.

The main paired run used Julia 1.12.6, HC 2.21.0, Ubuntu 24.04, one pinned
logical CPU, and two reverse-order post-warm-up rounds per start. Sum
per-start medians before rounding. Compare trackers within each paired
run. The CPU varies across jobs and the separate verification campaign
is **not** paired by CPU with generation or the earlier replay.
The two archive sets (full witnesses and small timing tables) overlap
intentionally: the small set independently records each original digest.
