# Numerical Trace

## Reuse the same trace

A trace is a sequence of numerical samples, not an enclosure. From a
prepared certifier, `collect_hc_trace` chooses the correct time direction.
Keep the same system and start when reusing it. The plan-based call first
tries to refine the starting point using interval arithmetic. On a large
system the first call can compile both H and its Jacobian. The low-level
HC call below skips this refinement. Neither call certifies the path.

```@example reuse_trace
using CertifiedHomotopyTracking
@variables x y t
H = compile_homotopy([x^2 - 1 - t, y + x], [x,y], t)
pt = [1,-1]
plan = prepare_certifier(H; precision=128)
trace = collect_hc_trace(plan, pt)
@assert trace.success
merged = certify_posteriori(plan, pt; trace)
single = certify_posteriori(plan, pt; trace, coarsen=false)
@assert success(merged) && success(single) # hide
@assert all(merged.links) && all(single.links) # hide
@assert all(Nemo.overlaps.(certified_region(merged), certified_region(single))) # hide
(length(trace.trace)-1, merged.total_boxes, single.total_boxes)
```

The last two counts can agree. Without coarsening, each HC interval
requires at least one tube on success. Either policy can split an
interval when necessary.

To test whether the existing mesh suffices, pass `max_depth=0`.
For one independent tube per HC interval, use **both** `coarsen=false`
and `max_depth=0`. These options do not control the progress display.

```@example reuse_trace
fixed = certify_posteriori(plan, pt; trace, coarsen=false, max_depth=0)
@assert !success(fixed) || (fixed.total_boxes == length(trace.trace)-1 && fixed.counts.splits == 0) # hide
(fixed.status, fixed.total_boxes, fixed.counts.splits, fixed.max_depth)
```

## Inspect the HC tracker

Use `prepare_posteriori_tracker` to access the numerical HC objects.
It is distinct from `prepare_certifier`, which prepares the interval
checks. To request a denser mesh, set `max_step_size` on the HC call,
not on `certify_posteriori`.

```@repl posteriori_low_level
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + 3*y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=0.5+0.5im);

tracker = prepare_posteriori_tracker(H);
H_hc = posteriori_hc_homotopy(tracker);
trace = collect_hc_trace(H_hc, ComplexF64[1, -1]; t_start=0.0, t_target=1.0, max_step_size=1/32);

trace.success
trace.status
trace.accepted_steps
trace.rejected_steps
length(trace.trace)
trace.trace[1]
trace.trace[end]
```

```@setup posteriori_low_level
@assert trace.success && first(trace.trace).t == 0 && last(trace.trace).t == 1
```

In this example HC time runs from 0 to 1. For a parameter edge built
with `make_edge_system`, HC uses 1 to 0 and CHT maps it back to 0 to 1.
Pass the trace as returned; do not reverse it or transform the times.
A supplied trace is never retracked by `certify_posteriori`. A custom
trace needs a `success` flag and a `trace` vector of points with `t` and
`x` fields. Cover both endpoints, use strictly monotone times and keep
coordinates in the system's variable order. See the
[explicit sample example](rational.md).

```@docs
CertifiedHomotopyTracking.PosterioriTracker
prepare_posteriori_tracker
posteriori_hc_system
posteriori_hc_homotopy
collect_hc_trace
```
