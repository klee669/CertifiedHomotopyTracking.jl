# Tracking Results

## Result Accessors

```@repl tracking_results_example
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + 3y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; gamma=0.5+0.5im);
res = track_path(H, [1,-1]);
res.status
res.statistics
input_start(res)
refined_start(res)

success(res)
solution(res)
certified_region(res)
approximate_solution(res; digits=5)
```

```@setup tracking_results_example
@assert success(res) && res.statistics.accepted == res.accepted_steps
@assert res.statistics.trials == res.accepted_steps + res.rejected_steps
```

`input_start(res)` is the supplied point converted to the initial field.
`refined_start(res)` is the first refined center in affine coordinates
when available. For the initial enclosure use `res.start_region`.

`solution(res)` returns floating-point midpoints. Use
`certified_region(res)` for interval computations. `approximate_solution`
only rounds the displayed numbers.

| Field | Meaning |
|:---|:---|
| `accepted_steps`, `rejected_steps` | Advances and rejected step lengths. |
| `statistics.trials`, `statistics.builds` | Lengths tested and Taylor models built. One model can test multiple lengths. |
| `initial_precision`, `final_precision`, `statistics.raises` | Starting bits, final bits and precision changes. |
| `statistics.switches`, `patch_idx` | Number of chart changes and index of the final chart. |
| `final_t`, `final_h` | Last certified time and length of the last accepted step. |

## When the endpoint is unavailable

A failed path can have a certified prefix, but it has no certified target.
See [Troubleshooting](../troubleshooting.md) for the status codes.
Setting a zero step budget illustrates the distinction:

```@repl tracking_results_example
limited = track_path(H, [1,-1]; max_steps=0);
limited.status, limited.final_t
success(limited), isempty(certified_region(limited))
```

```@setup tracking_results_example
@assert !success(limited) && isempty(certified_region(limited))
```

For a successful **projective** run, `projective_solution(res)` includes
the fixed coordinate. If `near_infinity(res)` is true, CHT could not safely
convert that enclosure to affine coordinates. This alone does not prove
the root is at infinity.

A posteriori results instead report
[tube counts and links](../posteriori/certification.md).

```@docs
TrackResult
```
