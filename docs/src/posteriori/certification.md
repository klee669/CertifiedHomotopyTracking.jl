# Certification

The high-level entry point is [`certify_posteriori`](@ref). It first
collects a numerical HomotopyContinuation.jl trace and then certifies the trace
with CHT interval checks. By default, each trace segment is certified in an
adaptively chosen local parameter: CHT may use `t`, `Re(x_i)`, or `Im(x_i)`
instead of forcing the whole argument to use `t`.

```@setup posteriori_certification
using CertifiedHomotopyTracking
```

```@repl posteriori_certification
@variables x y;
CC = AcbField(128);
F = [x^2 + 3*y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];

H = straight_line_homotopy(F, G, [x, y]; CCRing=CC, gamma=CC(0.5, 0.5));
cert = certify_posteriori(H, [CC(1), CC(-1)]; max_step_size=Inf, max_depth=6)

cert.success
success(cert)
solution(cert)
certified_region(cert)
cert.total_boxes
cert.failed_segments
```

For a successful result, [`certified_region`](@ref) returns the certified
endpoint enclosure stored in the a posteriori result. [`solution`](@ref) returns
the midpoint of that enclosure as a `Vector{ComplexF64}` for display and
downstream numerical use.

```@docs
certify_posteriori
PosterioriPathResult
solution(::PosterioriPathResult)
certified_region(::PosterioriPathResult)
```

## Threading

Start Julia with multiple threads before enabling threaded certification:

```bash
julia --threads=4 --project
```

or:

```bash
JULIA_NUM_THREADS=4 julia --project
```

Then pass `threading=true`. `ntasks` controls the maximum number of concurrent
segment-certification tasks used by CHT.

```julia
cert = certify_posteriori(
    H,
    [CC(1), CC(-1)];
    threading=true,
    ntasks=4,
)
```

## Diagnostics

Set `diagnostics=:basic` to record certification counters and local-parameter
choices. Use `:timing` to include timing fields as well.

```@repl posteriori_certification
cert = certify_posteriori(
    H,
    [CC(1), CC(-1)];
    max_step_size=Inf,
    max_depth=6,
    diagnostics=:basic,
);

cert.diagnostics
cert.diagnostics.local_parameter_choices
```

With `diagnostics=:timing`, the same summary includes timing fields such as
`time_in_refinement`, `time_in_validation`, and
`time_in_local_parameter_search`.

## Polynomial path certificates

Use a `PolynomialInput` for the affine polynomial tube method. The
specialized time degree must be at most one. This method accepts an
optional HC `trace`, `node_policy` and `max_depth`; it does not use the local-parameter
or threading options above.

```julia
using CertifiedHomotopyTracking
@variables x t
problem = PolynomialInput(compile_homotopy([x^2-1-t], [x], t), AcbField(128))
start = [1]
path = certify_posteriori(problem, start)
@assert path.success
save_certificate(path, "path.wit")

# A separate process needs just the problem, start and file.
check = verify_certificate(problem, start, "path.wit")
@assert check.success
check.tubes, check.links, check.max_q, check.endpoint_region
```

The caller supplies the trusted system and start approximation, not a function
loaded from the file. Use the same precision or higher. The first isolated
box must contain the specified start. The default format includes all saved
interior nodes; `include_interior=false` stores only the shared boundaries.
Both verify the connected path from time zero to one. Only the former also
checks the listed interior boxes. Neither authenticates an external HC trace.

With the default `node_policy=:eager`, all refined HC nodes must belong to
the certified chain. To use the trace only to select candidate boundaries:

```julia
lazy = certify_posteriori(problem, start; trace=path.hc_trace, node_policy=:lazy)
@assert lazy.success
lazy.certified_hc_nodes, lazy.counts.splits
save_certificate(lazy, "boundaries.wit")
@assert verify_certificate(problem, start, "boundaries.wit").success
```

Lazy mode still certifies the start, each boundary and the entire path.
An intermediate HC point on a different branch can go unnoticed if it is
skipped. Only candidate endpoints are refined, once per trace index,
including candidates subsequently rejected. Their number is
`certified_hc_nodes`; new certified midpoints count separately as
`counts.splits`. Only accepted boundaries are saved. Explicitly requesting
`include_interior=true` on a lazy result is an error.

Version 1 stores rational times, exact dyadic center proposals, node half-widths,
inverse interpolation degrees and tube radii. The checker uses the original
system evaluators and Nemo, but recomputes the node tests, interpolation,
polynomial substitution and Bernstein bounds separately from the generator.
It does not run HC or search for radii. A failure can mean insufficient
precision or an inconclusive bound; it does not establish nonexistence.

```@docs
PolynomialInput
TubePlan
save_certificate
load_certificate
verify_certificate
```

## Projective polynomial tubes

Use the same affine `PolynomialInput` and finite affine HC samples. Only
the certification stage changes coordinates. The automatic policy groups
adjacent intervals in the same chart before coarsening. At a switch, the
two charts must identify the same isolated root by interval containment.
The polynomial method defaults to `certification_chart=:affine`. Choosing
`:projective` here still requires a finite affine solution throughout.
Use a prepared plan to reuse the node evaluators for different starts.

```julia
using CertifiedHomotopyTracking
@variables x t
problem = PolynomialInput(compile_homotopy([x-8t], [x], t), AcbField(128))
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

The separate `certify_projective_posteriori(plan, start; projective_chart=:auto,
require_affine=false)` also accepts a fixed chart index and by default
allows a path through infinity. For example,
`(1-2t)x-1=0` has the projective solution `[1-2t:1]`. Success in chart 2
does not prove an affine path. A false `affine_certified` can also mean
the enclosure was too wide. Use `require_affine=true` to require a proof
that every tube avoids infinity. Projective results cannot be saved as
affine v1 certificates.

```@docs
certify_projective_posteriori
```
