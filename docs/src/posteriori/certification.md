# Certification

The default `certify_posteriori` builds a numerical HC trace and certifies
a connected chain of Rouché tubes. Krawczyk tests isolate boundary roots;
they do not validate the tube interiors. The default coarsening controller
may span several HC intervals. It shortens at existing HC points before
bisecting a failed adjacent pair. A successful numerical trace alone is
not a certificate.

```@repl posteriori_certification
using CertifiedHomotopyTracking
@variables x y;
F = [x^2 + 3*y - 4, y^2 + 3];
G = [x^2 - 1, y^2 - 1];
H = straight_line_homotopy(F, G, [x, y]; precision=128, gamma=0.5+0.5im);
plan = prepare_certifier(H);
cert = certify_posteriori(plan, [1,-1])
cert.status
cert.statistics
solution(cert)
certified_region(cert)
```

```@setup posteriori_certification
@assert success(cert) && cert.method == :rouche
@assert all(cert.links) && length(cert.links) == cert.total_boxes-1
```

Plain integer, rational and complex starting points are converted internally.
Use `precision=128` on the homotopy constructor or on
`prepare_certifier(compiled; precision=128)` to choose the posteriori
working field. Specifying `precision` on `track_path` instead fixes the
direct tracker's arithmetic. Conversion cannot recover lost input digits.

## Options

Use `certify_posteriori(plan, pt; ...)`. Prepare the field **before** this
call: set `precision` on `prepare_certifier(compiled; precision=256)` for a
direct homotopy, or on `make_edge_system` for a parameter edge.

| Keyword | Default | Effect |
|:---|:---|:---|
| `trace` | `nothing` | Run HC, or supply a [trace](low-level.md) of this path. |
| `coarsen` | `true` | Try merging adjacent HC intervals. Turning it off does not disable subdivision. |
| `max_depth` | `8` | Maximum recursive bisection depth within an original interval. Zero forbids new midpoints. |
| `node_policy` | `:lazy` | Isolate candidate boundaries. `:eager` also checks all refined interior HC nodes. |
| `chart` | `:auto` | Start affine; eligible polynomial failures can trigger a [projective retry](projective.md). Circuits stay affine. |
| `certification_chart` | `chart` | Explicit policy, taking precedence over `chart`. |
| `threading` | `false` | Allow independent blocks on long traces. |
| `ntasks` | `Threads.nthreads()` | Limit workers when threading is enabled. |
| `show_display` | `isinteractive()` | Show progress in a terminal. |
| `store_boxes` | `false` | Cache rectangular outer boxes. The result already retains the tubes. |
| `visualize` | `false` | Use `true` for plot data or a filename for export. |
| `visualize_options` | `(;)` | Named tuple of [plot settings](visualization.md), e.g. `(; axes=(:t,1), show_trace=true)`. |

With `:lazy` a successful chain still proves the path, but does not
check that every skipped HC sample leads to the same branch.
See [Certificates and Replay](certificates.md)
for what can be saved and verified.

## Reading a certificate

Interactive Julia terminals show the HC trace phase, then a map of the
original HC intervals. Passing an existing trace skips the first phase.
Set `show_display=false` to hide progress or `show_display=true` to
enable it in a terminal script. Short calls, CI and redirected output
do not animate. The result summary is independent of this setting.

```text
Certification  [██████████][··········][    ][    ]  33.3%  0.8s
  1 tube · 6 HC intervals
```

An empty segment is pending. Dots mark a candidate being tested; its
span can shrink after rejection. A filled segment represents accepted
coverage. A subdivided interval is only filled after all of its pieces
pass. Long traces compress into at most 48 columns, where mixed bins
are shaded. Progress is measured by HC interval count, not by elapsed
parameter length. Parallel blocks can fill out of order. Retrying a
span clears its discarded work. Only a connected successful chain
finishes at 100%. Always check `success(cert)`.

A numerical trace suggests endpoints, not a partition that must be kept.
CHT refines the candidate endpoints and constructs a cubic Hermite curve
from their positions and tangents. Around it, each coordinate has its
own radius. A quadratic or cubic matrix polynomial approximates the
inverse Jacobian along the curve. The final interval check includes
all transverse orders, even when the radius search starts with only
the low-order terms.

```@repl posteriori_certification
cert.original_segments, cert.total_boxes
cert.statistics.rejected, cert.statistics.splits
all(cert.links)
tube = first(cert.tubes);
tube.a.t, tube.b.t, tube.r
```

`original_segments` counts numerical intervals. `total_boxes` counts
accepted tubes. `rejected` counts failed candidates; `splits` counts new
midpoints introduced by subdivision. A failed long candidate can be
shortened to an existing node without a split. `max_depth=0` disables
midpoint insertion, not shortening. See [Numerical Trace](low-level.md)
to try two policies on identical points.

The argument `max_depth` is a limit; `cert.max_depth` is the deepest
subdivision actually used. `cert.statistics` and `cert.counts` refer to the
same counters. For example, on one Alt path 168 HC intervals became
62 tubes. Of 125 candidate checks, 63 failed, but the solver inserted just
one midpoint (depth 1). The other rejections cost work, not new nodes.
See [Algorithms](../algorithms.md) for the decision rule.

Check `success(cert)` first: even an empty chain can satisfy
`all(cert.links)`. A failure has no certified target. Inspect
`cert.status` and `cert.failed_segments`; an unsuccessful proof need not
mean the path is singular. See [Troubleshooting](../troubleshooting.md).

In older scripts, remove `diagnostics=:basic` and use `cert.statistics`.

## Parallel certification

Start Julia with `julia --project=. --threads=4` to use multiple workers
on one long path. The default remains serial.

```julia
parallel = certify_posteriori(plan, [1,-1]; threading=true, ntasks=4)
parallel.blocks, parallel.counts, parallel.discarded_trials
```

HC trace generation is sequential. Within each chart, CHT partitions the
trace by number of HC intervals, not by parameter length. The worker count
is capped by the available threads and the trace length. Short spans stay
serial. Each block merges independently, with one shared certified node
at each boundary. The final partition can differ from the serial one.
With `node_policy=:lazy`, block boundaries are still certified.

If a block fails, CHT retries the original span serially on the same trace.
`blocks` counts the blocks used across chart spans, not the number of threads.
For the total number of candidate checks in this chart policy, add
`discarded_trials` to `counts.trials`. After an automatic projective retry,
also count the initial attempt stored in `affine_cert`.
For several starts, [monodromy](../monodromy/solving.md) gives priority to
parallel paths.

```@docs
certify_posteriori
prepare_certifier
PosterioriPathResult
solution(::PosterioriPathResult)
certified_region(::PosterioriPathResult)
```

## Choosing a circuit input

Use `CircuitInput(compiled; precision=256)` for a direct homotopy, or
`CircuitInput(sys)` after specializing an edge with `make_edge_system`.
Both accept square, affine systems. The constructor selects a concrete
input once, so the tracking code does not reclassify the equations:

* A polynomial in the unknowns and time uses the `PolynomialInput`
  backend. It supports `TubePlan`, projective retry and
  v1 certificate export. A numeric coefficient like `1//3` is not a pole.
* A variable denominator or negative power selects
  [affine circuit bounds](rational.md). No denominators are cleared.
  Unsupported functions such as `sin` are rejected.

The type test `input isa PolynomialInput` identifies the polynomial backend.
Use `PolynomialInput` explicitly to require that backend.

## Polynomial path certificates

To save, load and independently check a successful affine polynomial
path, see [Certificates and Replay](certificates.md). Choose `:affine`
when you need an exportable witness.

## [Rational circuits (experimental)](@id rational-circuits)

See [Rational Circuits](rational.md) for an example with a variable
denominator, the domain of the compiled expression and the reciprocal test.

## Projective polynomial tubes

See [Projective Certification](projective.md) for automatic retry, fixed
charts and the distinction between a projective path and a finite affine path.
