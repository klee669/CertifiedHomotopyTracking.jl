# Troubleshooting

Start with the return status. A failed proof does not imply a singular
path, a missing root or a pole. Never treat a partial chain as an endpoint
certificate.

## Loading and first calls

| Symptom | Check first |
|:---|:---|
| `prepare_certifier` is undefined | Run `pathof(CertifiedHomotopyTracking)` and `Base.active_project()`. Select the matching checkout and restart Julia. See [Getting Started](getting-started.md). |
| No progress display | Short calls (under 0.3 seconds), redirected output and CI stay quiet. In a terminal script use `show_display=true`. Calling `collect_hc_trace` alone does not start the certification display. |
| The first trace is slow | Time `prepare_certifier` separately, then call `collect_hc_trace(plan, pt)` twice. The first call can compile the starting H and Jacobian. Reuse the plan and pass `trace=tr` for repeated certification of the same path. |
| Extra threads seem idle | Check `Threads.nthreads()` and `threading=true`. HC is sequential. Short spans need not create multiple certification blocks. |
| A precision keyword is rejected | For a specialized edge set the field in `make_edge_system`. For a compiled direct homotopy use `prepare_certifier(compiled; precision=256)`. `track_path` takes its own tracking precision. |

## Direct tracking

```@repl limited_path
using CertifiedHomotopyTracking
@variables x t;
H = compile_homotopy([x^2-1-t], [x], t);
limited = track_path(H, [1]; max_steps=0);
limited.status, limited.final_t, limited.accepted_steps
success(limited), isempty(certified_region(limited))
```

```@setup limited_path
@assert limited.status == :step_limit && !success(limited)
@assert isempty(certified_region(limited))
```

| `result.status` | Interpretation and next step |
|:---|:---|
| `:uncertified_start` | The initial point was not validated. Check the root at time zero, the variable order and the starting system. Improve the approximation. |
| `:node_failed` | Refinement or linkage did not succeed within the precision budget. Inspect `final_t` and `final_precision`. Try a larger budget or a projective tracker for a polynomial system. |
| `:step_limit` | The accepted-step budget was exhausted. Inspect `final_t` before increasing `max_steps`. |
| `:grid_exhausted` | Even the smallest time increment failed. More steps do not refine the time grid. Check scaling, chart and regularity near `final_t`. |

A successful projective path may have no affine endpoint enclosure.
Check `near_infinity(result)` and [Tracking Results](tracking/results.md).

## A posteriori certification

Check the numerical trace first. Even if `tr.success` is true, the
certifier can reject the proposed path. This example deliberately pairs
the positive branch with the wrong starting root:

```@example wrong_start
using CertifiedHomotopyTracking
@variables x t
H = compile_homotopy([x^2-1-t], [x], t)
plan = prepare_certifier(H)
tr = collect_hc_trace(plan, [1])
bad = certify_posteriori(plan, [-1]; trace=tr)
@assert tr.success && bad.status == :start_mismatch # hide
good = certify_posteriori(plan, [1]; trace=tr)
@assert success(good) && all(good.links) # hide
(tr.success, bad.status, good.status)
```

| `result.status` | Interpretation and next step |
|:---|:---|
| `:hc_failed` | Inspect `result.hc_trace.status`. Check the numerical start and parameters. Request a [finer trace](posteriori/low-level.md) if needed. |
| `:incomplete_trace` | Check that the trace contains both endpoints, in the correct time convention. Repeated or nonmonotone times can raise an argument error. |
| `:start_mismatch` | The supplied start lies outside the first isolated box. Check the root, parameter direction and trace identity before adjusting precision. |
| `:node_refinement_failed` | A required HC sample could not be isolated. Improve the samples or rebuild the input at higher precision. A larger subdivision budget alone does not repair this node. |
| `:max_depth` | An adjacent interval or a descendant remained unresolved. Try a larger `max_depth`, or a denser HC trace. Check `result.counts.splits` and `result.max_depth`. |
| `:midpoint_failed` | The proposed midpoint could not be isolated. Obtain numerical samples closer to the difficulty before allowing more subdivisions. |
| `:chart_denominator`, `:chart_link_failed` | A coordinate conversion or chart transition was not certified. Inspect the chart choice and the samples near the switch. |
| `:disconnected` | The accepted pieces failed a final chain check. Do not use the endpoint. Preserve the input and trace for a reproducible report. |

Check `result.certification_chart`. After an automatic retry,
`haskey(result, :affine_cert)` lets you distinguish the original affine
failure from the final result. See [Projective Certification](posteriori/projective.md).
The default `node_policy=:lazy` makes no claim about skipped samples.
Use `node_policy=:eager` to check all refined HC nodes against the chain.

## Saved witnesses and monodromy

For [replay](posteriori/certificates.md) inspect `check.status` and
`check.failed_tube`. Check the file format, system, parameter values and
start before trying more precision. A `:bound_failed` result means the
checker did not establish the strict bound. It is not a proof that no
other enclosure can work.

For [monodromy](monodromy/results.md), `:stagnant` means the graph did not
reach the requested fiber size. Inspect `result.diagnostics.failures` and
the counts at each vertex. With zero failed transports, try different loops
or additional known roots. Use fresh vertices and edges for a new run.
