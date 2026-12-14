# Migrating from 1.x

Version 2 changes both path engines. Run the examples below with the new
package in a fresh Julia session. To reproduce an old experiment exactly,
keep its original environment and package version.

## Direct tracking

For an affine polynomial homotopy, a typical 1.x script selected the chart
when constructing the homotopy and again during tracking:

```julia
# 1.x only
CC = AcbField(256)
H = straight_line_homotopy(F, G, [x,y]; CCRing=CC, projective=true)
r = track_path(H, [CC(1), CC(-1)]; projective=true)
```

In 2.0 build the ordinary affine system once. Pass the chart choice to the
tracker. Ordinary Julia numbers are converted to the working field.

```@example migration
using CertifiedHomotopyTracking
@variables x y
F = [x^2 + 3y - 4, y^2 + 3]
G = [x^2 - 1, y^2 - 1]
H = straight_line_homotopy(F, G, [x,y]; gamma=0.5+0.5im)
pt = [1,-1]
r = track_path(H, pt; chart=:projective, precision=256)
@assert success(r) && !near_infinity(r) # hide
r.status, r.accepted_steps, certified_region(r)
```

Use the same `gamma` and coefficients for comparisons. Omitting `precision`
enables adaptive tracking (53 to 1024 bits by default). The old
`precision_rejection_threshold` option is gone. The tracker can increase
precision on node refinement failure. See [Path Tracking](tracking/path-tracking.md)
for the step budget, storage and progress options.

## Numerical traces and certification

Remove `diagnostics=:basic` and the old `local_parameter_variables` and
`local_parameter_method` keywords. The new engine certifies moving tubes,
not local-parameter endpoint boxes. A projective chart change is not a
substitute for changing the continuation parameter.

```@example migration
plan = prepare_certifier(H)
tr = collect_hc_trace(plan, pt)
post = certify_posteriori(plan, pt; trace=tr)
@assert success(post) && all(post.links) # hide
post.status, post.original_segments, post.total_boxes, post.statistics
```

- `prepare_posteriori_tracker` still exposes numerical HC objects. Use
  `prepare_certifier` for certification. To set `max_step_size`, pass it
  to the [low-level HC call](posteriori/low-level.md) and supply its trace.
- `post.total_boxes` counts accepted tubes, not HC steps. `coarsen=false`
  disables merging. `max_depth=0` separately disables new midpoint splits.
  Neither restores the 1.x engine.
- Use `chart=:affine` if you need a [replayable polynomial witness](posteriori/certificates.md).
  The default `:auto` can retry eligible failures in projective charts.
  For a fixed chart see [Projective Certification](posteriori/projective.md).
- Use `visualize="path.tex"` and `visualize_options=(; axes=(:t,1))` in
  place of separate filename and axis keywords. To recover the rectangular
  plot use `export_path_tikz(post, "boxes.tex"; geometry=:boxes)`.

In both engines, check `success(result)` before using the target.
`solution(result)` is a numerical approximation, not an enclosure. Use
`certified_region(result)` for the affine enclosure when available.
See [Troubleshooting](troubleshooting.md) for the new status codes.

## Monodromy

The default transport is now `method=:posteriori`. To keep direct
transport, use `solve_monodromy(compiled, vertices; method=:direct, max_roots=8)`
for an eight-sheet example. Pass engine options in `posteriori_options`
or `track_options`, respectively. Use fresh vertices for each run and
check `result.success` and `result.diagnostics` before interpreting the
[permutations](monodromy/gap.md).
