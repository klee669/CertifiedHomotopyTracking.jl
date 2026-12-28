# A posteriori path certification: research data

This branch collects the experiments in Section 5 and the Lean example in
Section 7. It is based on the [replay driver](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/5e0b78c80a751b40cd7e3cec8cd194a5d74bd203).
The package source, Project and Manifest reproduce the experimental snapshot
[4b2fee9](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/4b2fee9084f1e93eb161c872455169630c2d622c).
The small Lean example uses its own historical witness. Neither the timing
data nor the witness should be attributed to a later release.

## Read the results

| Section | Displayed data | Records and method |
| --- | --- | --- |
| 5.1 Setup | [CPU models and counts](tables/5.1-hardware.csv) | [47 inputs used](benchmark/starts.json), [systems and starts](inputs/) |
| 5.2 Numerical tracking | [Individual paths](tables/5.2-examples.csv), [family totals](tables/5.2-cost.csv) | [Per-path data](benchmark/results/paths.csv), [work per tube](benchmark/README.md) |
| 5.3 Coarsening | [12 paths](tables/5.3-coarsening.csv) | [Fixed traces and endpoint choices](coarsening/README.md) |
| 5.4 Trace density | [Six settings](tables/5.4-density.csv) | [All 24 settings](density/four_paths.tsv), [design](density/README.md) |
| 5.5 Polynomial preconditioning | [Four strategies](tables/5.5-preconditioning.csv) | [Paths and 424 frozen candidates](preconditioning/README.md) |
| 5.6 Direct trackers | [34 comparison rows](tables/5.6-trackers.csv) | [All 47 inputs](benchmark/results/system.csv), [timing conventions](benchmark/README.md) |
| 5.7 Verification | [Lazy and eager](tables/5.7-verification.csv) | [6,796 files](verification/per_file.csv), [verification records](verification/README.md) |
| 7 Outlook | [Theorem](lean/Demo.lean), [output](lean/Demo.log) | [Lean instructions](lean/README.md), [compact witness](lean/two.wit) |

## Reproduce the tables

In a clean checkout, from the repository root, run:

```sh
sh paper/check.sh
```

Python 3.10+ with the standard library suffices. The script uses the bundled
archives, checks digests and coverage, and recomputes the summaries. It
extracts witnesses to `witness/`, builds `replay/files.tsv` and extracts
the density archives under `paper/density/gha-*/`. These intermediate files
are ignored. Use `git diff -- paper/tables` to compare the regenerated tables.
To update just the displayed CSV files from the included summaries, run
`python3 -IB paper/tables.py`.

This analysis does not execute Julia or Rust, retime paths or prove the
numerical inequalities anew. To run the Julia verifier, see the
[replay instructions](verification/README.md). For the formal proof, use
the separate [Lean project](lean/README.md). No Lean installation is needed
for the table analysis, and no benchmark archive is needed for Lean.

## Scope and provenance

* The main benchmark uses 3,398 **path instances**, not necessarily distinct
  roots. Of 48 input directories, one (`gl26`) did not finish and is excluded.
  The two sampled cubic inputs contain 100 starts each, including repetitions.
  The main benchmark uses two measured rounds after warm-up, reversed within
  each pair. Reported totals sum per-instance medians before rounding.
* A run is pinned to one logical CPU, not to one CPU model across all jobs.
  The generation jobs used six CPU models and the verification jobs seven.
  The Xeon 6975P-C accounts for 1,091 of 3,398 generation instances.
  The density rows for dense (5,4) and ED use EPYC 9V74 and 9V45, respectively.
* The three individual examples in Section 5.2 come from the adaptive column
  of the separate Section 5.3 study. In particular the four-variable cubic
  is a **Newton** path (`gl36-1`, N = 19); its main benchmark trace has N = 18.
  Do not add these three examples to the family totals. The family called
  "Dense univariate" pools the 250 random dense and 275 Wilkinson instances.
* Section 5.6 lists 3,332 starts. The second Katsura-6 input (`gl16`, 64)
  and two Newton paths (`gl36`, `gl37`) are not listed there, but count
  toward the totals in Sections 5.2 and 5.7. Section 5.6's Katsura-6 is
  `kat6`, not `gl16`.
  ED is grouped by exponent over four seeds, and the two lines problems
  share one row. Time for the a posteriori method includes tracing here.
* Input keys are preserved for matching files. In order, `gl1` through
  `gl6` are dense degrees 10, 20, 30, 40, 50, 100; `gl9` through `gl11`
  are bivariate degrees 5, 10, 20. `gl15`, `gl16`, `gl17` are Katsura
  4, 6, 8. `gl24` and `gl25` are sampled cubics in 4 and 6 variables;
  `gl36` and `gl37` are their dimension-matched Newton examples.
  In the coarsening files the final suffix is the one-based start index.
* Empty entries in Section 5.5 are incomplete paths, not zero cost. The fixed
  preconditioner reached the depth limit on both ED paths. Frozen candidates
  and full paths answer different questions. The adaptive policy is the
  quadratic strategy with a cubic retry.

The unmodified archives and their manifests preserve the run IDs, CPU
records and revisions. Each study links to its own generation workflow;
the historical auxiliary Julia drivers need their linked revisions.
The 24 smaller benchmark archives and the 24 full archives intentionally
overlap: the former give an independent record of the witness hashes.
