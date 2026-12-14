# CertifiedHomotopyTracking.jl

A homotopy connects a start system at `t = 0` to a target system at
`t = 1`. Given a starting solution, CertifiedHomotopyTracking.jl can
certify a single path in two ways:

| Starting information | Call | What is checked |
|:---|:---|:---|
| A system and a starting point | [`track_path`](tracking/path-tracking.md) | Each step as the tracker advances, using Taylor enclosures and Krawczyk tests. |
| The same input, optionally with an HC trace | [`certify_posteriori`](posteriori/certification.md) | A chain of Rouché tubes with certified boundary roots. The numerical trace is generated if omitted. |

For a graph of parameter values, [monodromy](monodromy/solving.md) uses
the second method by default. [Variety approximations](variety-approximations.md)
cover a local part of a real variety with boxes instead of following a path.

Here HC means HomotopyContinuation.jl. Its trace is a sequence of
numerical samples, not a proof that the path exists.

## Quick Start

New to the package? [Getting Started](getting-started.md) covers installation,
selecting the local project in VS Code and running a first path. The
[Examples Gallery](examples.md) links to the Julia scripts used in this version.

```@repl quick_start
using CertifiedHomotopyTracking
@variables x y t;
gamma = 1 + im;
compiled = compile_homotopy([(1 - t) * gamma * (x^3 - 1) + t * (x^3 + 2y - 2),
                             (1 - t) * gamma * (y^2 - 1) + t * (y^2 + x - 2)],
                            [x, y], t);
pt = [1, 1];
res = track_path(compiled, pt)
success(res)
solution(res)
```

To use the same equations and starting point with numerical tracking
followed by certification:

```@repl quick_start
post = certify_posteriori(compiled, pt)
post.statistics
certified_region(post)
```

```@setup quick_start
@assert success(res) && success(post) && all(post.links)
@assert all(Nemo.overlaps.(certified_region(res), certified_region(post)))
```

Check `success` before using a result. `solution` gives a numerical midpoint;
`certified_region` gives enclosing complex intervals. Neither call enumerates
the other roots of the target system.

Next: [construct a system](homotopies-and-systems.md), [reuse a numerical
trace](posteriori/low-level.md), [inspect a Krawczyk test](krawczyk-test.md),
[draw Rouché tubes](posteriori/visualization.md), or [export path boxes](visualization.md).

For the difference between a validated step and a certified tube, see
[Algorithms](algorithms.md). To check a saved chain without rerunning HC,
see [Certificates and Replay](posteriori/certificates.md). If a run stops
early, look up the returned status in [Troubleshooting](troubleshooting.md).

## Updating an existing script

See [Migrating from 1.x](migration.md) for example replacements and
the change in default monodromy transport.

| Task | Current API |
|:---|:---|
| Supply a starting point | Pass `[1,-1]` or a vector of complex approximations. The high-level calls convert it to the working field. |
| Fix the tracking precision | Use `track_path(H, pt; precision=256)`. Omit `precision` to adapt it. |
| Certify a numerical path | Use `certify_posteriori(H, pt)` or pass `trace=trace` to reuse an existing trace. |
| Select a monodromy engine | `solve_monodromy` defaults to `method=:posteriori`. Use `method=:direct` for validated steps. |

The low-level [Krawczyk](krawczyk-test.md) and [variety](variety-approximations.md)
examples still use explicit interval fields.
