# Path Tracking

The certified tracking implementation follows Krawczyk-based homotopy tracking
ideas from [duff2024certified,guillemot2024validated](@cite).

Use [`track_path`](@ref) to validate steps while following the path.
It takes a start point at `t = 0` and targets `t = 1` by default.
No numerical HC trace is required. For a trace you already have, use
[a posteriori certification](../posteriori/certification.md) instead.

## Basic Usage

```@repl path_tracking_example
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + 3y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im);

tracker = prepare_tracker(H);
res = track_path(tracker, [1,-1]; precision=256)
success(res)
solution(res)
evaluate_H(H, certified_region(res), H.CC(1))
```

```@setup path_tracking_example
@assert success(res) && res.final_precision == 256
@assert all(z -> Nemo.contains(z, 0), evaluate_H(H, certified_region(res), H.CC(1)))
```

The first step uses the tangent. Once a previous point is available, the
tracker uses the two refined points and their tangents to extrapolate a
cubic Hermite predictor. It checks a Taylor enclosure over the proposed
step. Rejected lengths count as trials, not advances.

## Live progress

In the Julia REPL (including VS Code), long runs show a short progress
bar with accepted steps and current precision. The percentage measures
certified time relative to `t_end`, not estimated running time.
Use `track_path(H, [1,-1]; show_display=false)` to hide it.
In a terminal script, opt in with `show_display=true`.
Runs shorter than 0.3 seconds, redirected output and CI stay quiet.
Evaluating a result in the REPL prints a separate summary; a trailing
semicolon suppresses that summary, not the progress display.

## Choosing a tracker

For one path, `track_path(H, [1,-1])` prepares the tracker automatically.
For several starts, reuse `tracker` above on the same homotopy. The
precision of the input and the arithmetic used to track it are separate:

| Call option | Meaning |
|:---|:---|
| No precision option | Start at 53 bits and increase on refinement failure, up to 1024 bits. |
| `precision=256` | Use a fixed 256-bit budget. |
| `min_precision=128, max_precision=512` | Set the range for adaptive tracking. |
| `max_steps=500_000` | Default limit on accepted advances. |
| `t_end=1` | Stop at a positive time at most 1 on the `2^-46` grid, for example `0.5`. Success refers to this target. |
| `chart=:auto` | Affine for direct tracking. Select `:projective` explicitly for polynomials. |
| `show_display=isinteractive()` | Show live progress in a terminal. |
| `store_boxes=false` | Set to `true` to retain enclosures for [export](../visualization.md). |
| `visualize=false` | Use `true` to retain the boxes or pass an output filename. |
| `visualize_options=(;)` | Export settings such as `(; axes=(:t,1,(1,:imag)))`. |

The direct tracker stays affine by default. Pass `chart=:projective`
to `prepare_tracker` (or to `track_path` with an unprepared polynomial
system) to allow changes of chart. This option does not require
recompiling with `projective=true`.

```@repl path_tracking_example
projective = prepare_tracker(H; chart=:projective);
other = track_path(projective, [1,-1]; precision=256)
other.statistics.switches
```

```@setup path_tracking_example
@assert success(other)
@assert all(Nemo.overlaps.(certified_region(res), certified_region(other)))
```

See [Tracking Results](results.md) for how to distinguish a certified
projective endpoint from an affine enclosure. For a failed run, look up
`res.status` in [Troubleshooting](../troubleshooting.md).

```@docs
prepare_tracker
track_path
```

The archived plot illustrates a box projection. The partition can differ
with the tracker and precision.

[Open example path PDF](../assets/path2.pdf)

```@example
assets = get(ENV, "CI", "false") == "true" ? "../../assets" : "../assets" # hide
Base.HTML("""<object data="$assets/path2.pdf" type="application/pdf" width="100%" height="520"></object>""") # hide
```

## References

```@bibliography
Pages = [@__FILE__]
```
