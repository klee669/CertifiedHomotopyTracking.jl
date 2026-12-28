# Reproduction commands

Run commands at the repository root. The experiment programs read trusted
Julia input files from this source tree. They do not execute archive contents.
Keep Python assertions on and start with a clean output directory. The
standard Python scripts require Python 3.10 or newer; no pip packages.
See [the table map](../README.md) for the archived results.

## No computation (recommended first)

```sh
sh paper/check.sh
python3 -B paper/drivers/run.py main --list
python3 -B paper/drivers/run.py replay --list
```

The audit checks 62 source/environment hashes, archive digests, raw
coverage and discrete comparisons. It also compares the regenerated
Tables 2-7 with the [frozen preprint digests](preprint-tables.sha256).
The updated Table 7 is separate and tested against the release logs.
The audit does not import Julia or execute
Lean. The optional figure can be compiled with TeX Live and pgfplots:

```sh
(cd paper/benchmark && pdflatex -halt-on-error -output-directory=results bounds.tex)
```

## Install once

Use Julia 1.12.6 and the included locked environment. Set JULIA to the
preferred executable if not on PATH. The first installation requires
network access. Run without updating the Manifest.

```sh
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
```

The [Linux setup](../../.github/workflows/toms-replay.yml) includes the
verified alternative for a CrISP download if GAP mirrors are unavailable.
The timings in the paper exclude installation, setup, warm-up and explicit
GC between calls. The script sets Julia, BLAS and OpenMP threads to one.
Where available it requests one logical CPU via taskset. Mac runs without
Linux affinity; the optional GNU time memory column is blank without gtime.
The direct algpath comparison requires a compatible Linux x86-64-v3 system
or a suitable local build; the remaining studies do not depend on algpath.

## Only replay existing certificates (Section 5.7)

```sh
python3 -B paper/drivers/run.py replay --batch lines
python3 -B paper/drivers/run.py replay --output runs/full
```

The first run reads 4 witnesses (two examples, two policies);
the second is a separate full replay (6,664 witnesses). Use one command,
not both, to avoid rechecking the first batch. No numerical tracker is
invoked. One system warm-up per batch, then two rounds per file in
reverse policy order. The batch list follows the original tracker order;
replay.jl itself processes systems within each batch in sorted order.
A fresh run writes unaggregated TSVs to
`<output>/replay/<batch>/replay/`; compare with the matching release ZIP
in [verification](../verification/v2.1.0/). The driver checks each row
and exits nonzero on disagreement. Times are not expected to be identical.
Use the following to make a separate table for a full fresh run:

```sh
python3 -IB paper/verification/summarize.py runs/full/replay
```

## Optional new experiments (not needed to reproduce the archived tables)

```sh
python3 -B paper/drivers/run.py coarsening
python3 -B paper/drivers/run.py density
python3 -B paper/drivers/run.py moving
```

* Section 5.3: [coarsening.jl](../coarsening.jl) (b043747), 4 batches.
  Each case generates a fresh numerical trace shared by all three
  controllers. Cases with at most 36 steps include the exhaustive DAG.
* Section 5.4: [run.jl](../../bench_density/run.jl) (3a1615e and 07099bd),
  two pairs, 6 caps per path. Preserve the original order within each
  pair. Table 4 selects only two paths and three caps.
* Section 5.5: [moving.jl](../moving.jl) (a4b901c), 5 batches.
  Each uses [frozen inputs](../preconditioning/frozen/) from 5.3.
  A system patch utility is needed. The historical diff against b043747
  for four CHT source files is applied **only** to an isolated copy
  of the release in the batch folder. This enables otherwise unavailable
  fixed/linear controls and loading degree 0/1 experiments. The reference
  adaptive witness must agree byte-for-byte. Two fixed-policy ED runs are
  expected to stop at the depth limit; compare their prefixes separately.
  Never install the patched project or use it to measure Section 5.7.

Each study can be restricted with `--batch ID` (use `--list` for choices).
The output directory defaults to runs/. Existing batch directories cause
a failure before launch. Choose a new `--output` for a repeat. Auxiliary
TSVs are saved in `<output>/<study>/<batch>/out/`. Each driver automatically
checks per-case counts against the timing archives; see [compare.py](compare.py).
A different numerical trace can cause discrete differences: inspect such
runs rather than silently discarding or mixing them with historical results.

## Optional paired tracking and direct comparisons (Sections 5.2, 5.6)

The comparison uses the uninstrumented algpath binary, not the operation-count
variant. The original [build](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/47826951958)
used upstream af0f7d891710f9ac097fefc7138b34198f4365a9, release mode and
x86-64-v3. Original executable SHA-256:
`bfc3a7689eff20f662cf65589d1504f31423022e79a2ae15903ed41e4f8e1d9a`.
Rebuilds with different compilers or dependency resolutions may have different
hashes. The driver records the binary digest. No third-party binary is bundled.

Use Git, Rust/Cargo, a C/C++ toolchain and the build dependencies
libgmp-dev, libmpfr-dev, libclang-dev, autoconf, automake and libtool on
Ubuntu 24.04. Set ALGPATH to an absolute executable path instead of the
first command to reuse an available installation.

```sh
sh paper/drivers/build-algpath.sh
python3 -B paper/drivers/run.py main
```

The full command is expensive (23 batches serially). For the two cubic
surface cases alone use `main --batch lines` instead. Julia and algpath
run on identical starts, including duplicate draws, in two reverse orders
after warm-up. algpath is measured in Arb mode with homogenization off/on.
Post times include HC, also recorded separately. The standalone reports
in each out/ folder use the median per start. The pinned archives remain
the reference for the paper; these optional commands do not replace them.

Section 7 has [independent Lean instructions](../lean/README.md).
