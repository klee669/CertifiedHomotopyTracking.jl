![alt text](logo/transparent.png "Logo Title Text 1")

[![Stable documentation](https://img.shields.io/badge/docs-stable-blue.svg)](https://klee669.github.io/CertifiedHomotopyTracking.jl/stable/)
[![Development documentation](https://img.shields.io/badge/docs-dev-orange.svg)](https://klee669.github.io/CertifiedHomotopyTracking.jl/dev/)

**CertifiedHomotopyTracking.jl** provides interval-certified tools for tracking
polynomial homotopy paths, certifying numerical traces a posteriori, exploring
monodromy graphs, and building certified local approximations of algebraic
varieties. It uses ACB/Arb interval arithmetic through
[Nemo.jl](https://github.com/Nemocas/Nemo.jl), and integrates with
[HomotopyContinuation.jl](https://www.juliahomotopycontinuation.org/) and
[GAP](https://www.gap-system.org/) where those tools are useful.

**Upgrading from 1.x?** See the [migration guide](docs/src/migration.md)
and [2.0 release notes](CHANGELOG.md) before running an older script.


## Table of Contents
* [Features](#features)
* [Quick Start](#quick-start)
  * [Direct and posteriori paths](#direct-and-posteriori-paths)
  * [Certified monodromy](#certified-monodromy)
  * [Regression checks](#regression-checks)
* [How to cite](#how-to-cite)


## Features

* `track_path`: validated direct tracking with Taylor predictors, Arb and Krawczyk tests.
* `certify_posteriori`: certify an HC trace with connected Rouché tubes. The default
  merges intervals and certifies candidate boundaries. A failed proof never supplies an endpoint.
* `solve_monodromy`: transport isolated roots using the posteriori engine by default.
* `certified_variety_approximation`: certify local boxes on a variety.

## Quick Start

[Interactive Julia examples](examples/README.md) are plain scripts. Run the
expressions in order with Shift+Enter and inspect the resulting variables.

### Direct and posteriori paths

```julia
using CertifiedHomotopyTracking

@variables x y
F = [x^2 + 3y - 4, y^2 + 3]
G = [x^2 - 1, y^2 - 1]
H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im)
start = [1, -1]
direct = track_path(H, start)
post = certify_posteriori(H, start)

for result in (direct, post)
    @show result.status result.statistics
    if success(result)
        @show solution(result)           # numerical midpoint
        @show certified_region(result)   # enclosing complex intervals
    end
end
```

Ordinary numbers, including complex and rational numbers, are accepted. An
explicit `AcbField` is optional. Use `precision=256` on the input constructor
for posteriori arithmetic (default 256), or on `track_path` for fixed precision.
By default direct tracking adapts from 53 bits. Supply exact integers or
rationals for exact input: raising precision cannot recover lost input digits.

For several starts on the same path family, reuse the prepared objects:

```julia
input = CircuitInput(H)
tracker = prepare_tracker(input)
certifier = prepare_certifier(input)
direct = track_path(tracker, start; precision=128)
trace = collect_hc_trace(certifier, start)
post = certify_posteriori(certifier, start; trace, coarsen=true)
```

`CircuitInput` selects the specialized polynomial engine where possible.
Other supported circuits, including variable denominators, stay affine.
Use `chart=:projective` on the direct tracker or `prepare_tracker` to allow
chart changes for polynomials. Posteriori `chart=:auto` first tries affine
certification, then retries eligible failures in projective charts while
requiring a finite affine path. The default `node_policy=:lazy` certifies the
connected path. Use `node_policy=:eager` to also check that all refined HC
nodes belong to it, or `posteriori_options=(; node_policy=:eager)` for monodromy.

For direct visualization use `store_boxes=true` or `visualize="path.tex"`.
Posteriori results retain the tubes. For an affine path,
`export_path_tikz(post, "post.tex")` draws the moving tube in time and
the first real coordinate. Pass `geometry=:boxes` for rectangular outer
enclosures. [Certificate replay](docs/src/posteriori/certificates.md) checks
affine polynomial paths without repeating the search. It uses the caller's
compiled system and the same ball arithmetic as the generator.

### Certified monodromy

```julia
@variables x p
compiled = compile_edge_homotopy([x^2-p], [x], [p])
vertices = [vertex([1], [1]), vertex([im]), vertex([-1-im])]
result = solve_monodromy(compiled, vertices; max_roots=2)
if result.success
    @show get_permutations(2, result)
    @show build_gap_group(2, result)
end
```

Use fresh vertices for a new run. Set `method=:direct` to switch trackers.
Set `max_roots` to the expected fiber size (the default is 20).
Completing all edge bijections
is not a proof that the degree bound is correct. The
[ED example](examples/irreducible_surface_optimization/surface_optimization.jl)
computes the group on eight sheets. The [ED regression test](test/ed_monodromy.jl)
checks it against the expected wreath product and historical permutations.

### Regression checks

Run `julia --project=. test/runtests.jl`. Historical trackers are not part of
the package API. See [legacy](legacy/README.md) for isolated comparisons.

## How to cite

If you use `CertifiedHomotopyTracking.jl` in your research, please cite
Kisun Lee, *A posteriori certification of homotopy paths*,
[arXiv:2612.45168](https://arxiv.org/abs/2612.45168) (2026).

```bibtex
@misc{lee2026aposteriori,
  author        = {Lee, Kisun},
  title         = {A posteriori certification of homotopy paths},
  year          = {2026},
  eprint        = {2612.45168},
  archivePrefix = {arXiv},
  primaryClass  = {math.AG},
  url           = {https://arxiv.org/abs/2612.45168}
}
```

## Usage of AI

AI coding assistants were used during parts of the development for
implementation support, refactoring, and documentation drafting. All code changes
are reviewed by a human maintainer, and the package documentation is written and
curated by humans.
