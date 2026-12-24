# Projective Certification

Use the same affine `PolynomialInput` and finite affine HC samples. Only
the certification stage changes coordinates. The automatic policy groups
adjacent intervals in the same chart before coarsening. At a switch, the
two charts must identify the same isolated root by interval containment.
The polynomial method defaults to `certification_chart=:auto`. It keeps a
successful affine result unchanged. If refinement fails or the subdivision
limit is reached, it retries once on the same trace when a non-affine chart
is available. The retry uses the same depth limit and node policy, and
requires a finite affine solution throughout. This is a fallback, not a
prediction of which chart will be faster.

Use `:affine` to guarantee an exportable witness on success, or `:projective` to
skip the initial affine attempt. Check `path.certification_chart` for the
actual method. After a retry, `path.counts` describes the final attempt
and `path.affine_cert.counts` records the work spent on the first one.
Use a prepared plan to reuse the node evaluators for different starts.

```@example polynomial_chart
using CertifiedHomotopyTracking
@variables x t
problem = PolynomialInput(compile_homotopy([x-8t], [x], t); precision=128)
tr = (; success=true, trace=[(; t=s, x=ComplexF64[8s]) for s in 0:1//16:1])
plan = TubePlan(problem)
path = certify_posteriori(plan, [0]; trace=tr, certification_chart=:projective)
@assert path.success && path.affine_certified
path.charts, path.switches, path.counts, certified_region(path)
```

On success, `counts.accepted` is the number of tubes in the chain, not
the number of HC intervals. `counts.trials` includes rejected candidates.
Chart 1 fixes the homogenizing coordinate to one. Chart 2 fixes the first
original coordinate to one, and so on. Tube centers and radii use the local
coordinates in order with the fixed coordinate omitted. The endpoint region
is converted to affine coordinates only if interval division is safe.

## Allowing points at infinity

The separate `certify_projective_posteriori(plan, start; projective_chart=:auto,
require_affine=false)` also accepts a fixed chart index and by default
allows a path through infinity. For example,
`(1-2t)x-1=0` has the projective solution `[1-2t:1]`. Success in chart 2
does not prove an affine path. A false `affine_certified` can also mean
the enclosure was too wide. Use `require_affine=true` to require a proof
that every tube avoids infinity. Projective results cannot be saved as
affine [certificates](certificates.md).

```@docs
certify_projective_posteriori
```
