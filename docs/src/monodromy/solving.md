# Solving Monodromy

Build a compiled parameter homotopy, seed one vertex with known solutions, and
run monodromy tracking. The basic workflow only needs vertices: if no explicit
edge list is supplied, [`solve_monodromy`](@ref) tracks the complete graph on
those vertices. The graph-based monodromy workflow follows the computational
monodromy framework of [duff2019solving](@cite), with certified homotopy-graph
ideas from [duff2026certifying](@cite).

## Start with one solution

Give one root at the first vertex and parameters only at the others.
The solver tries to discover more roots by transporting the ones it knows.

```@repl monodromy_solving
using CertifiedHomotopyTracking
@variables x y p q;
F = [p*x^2 + 3y - 4, y^2 + q];
compiled = compile_edge_homotopy(F, [x, y], [p, q]);

v1 = vertex([1, -1], [1, 1]);
points = [[cis(0.2k), cis(0.3k)] for k in 1:3];
vertices = [v1; vertex.(points)];
length(vertices)
discovery = solve_monodromy(compiled, vertices; max_roots=4)
discovery.status
discovery.diagnostics
[length(v.solutions) for v in vertices]
```

Here each loop returns to the known root. A `:stagnant` result with
zero failed paths means the transports succeeded but the graph did not
discover four roots. It does not disprove the existence of the other three.

```@setup monodromy_solving
@assert discovery.status == :stagnant && discovery.diagnostics.total_failed_paths == 0
@assert all(v -> length(v.solutions) == 1, vertices)
```

The default `method=:posteriori` uses the Rouché certifier with lazy node
certification. Use `posteriori_options=(; node_policy=:eager)` to also check
all refined interior HC nodes. Both policies require certified endpoint matches.
A failed
numerical proposal can be retried on the same edge with smaller HC steps.
`method=:direct` uses `track_path`. A root arriving at a vertex must be
linked to an isolated root there. Do not pass a single precomputed trace
for several starts. Use fresh vertices for independent runs.

## Start with the whole fiber

The chosen loops need not discover every root. To separate transport
from discovery, start with all four solutions at `p=1, q=-1`: for
`y=1` take `x=±1`, and for `y=-1` take `x=±sqrt(7)`. The solver
refines and isolates the supplied seeds. See [GAP Computations](gap.md)
for a loop that exchanges two roots.

```@repl monodromy_solving
starts = [[1,1], [-1,1], [sqrt(7),-1], [-sqrt(7),-1]];
vertices = [vertex([1,-1], starts); vertex.(points)];
result = solve_monodromy(compiled, vertices; max_roots=4)
length(result.edges)
result.success
result.diagnostics
[length(v.solutions) for v in vertices]
```

```@setup monodromy_solving
@assert result.success && length(result.edges) == 6
@assert all(v -> length(v.solutions) == 4, vertices)
@assert all(e -> sort(reverse.(e.correspondence12)) == sort(e.correspondence21), result.edges)
```

A successful solve completes a bijection of the requested size on each
edge. It does not prove the chosen degree bound or that the loops generate
the full monodromy group.

Pass options for one path engine through `posteriori_options` or
`track_options`. To try direct tracking on the same graph:

```@example monodromy_solving
fresh = [vertex([1,-1], starts); vertex.(points)]
direct = solve_monodromy(compiled, fresh; method=:direct, max_roots=4,
                         track_options=(; precision=256))
@assert direct.success # hide
direct.diagnostics
```

For parallel paths on an edge, start Julia with multiple threads (for
example, `julia --project=. --threads=4`). `ntasks` controls how many
workers can transport different roots. With a single remaining start in
a batch, the posteriori solver can instead use those workers for blocks
of the trace. It never splits one tube across threads or starts nested
worker pools for multiple roots.

```julia
fresh = [vertex([1,-1], starts); vertex.(points)]
result = solve_monodromy(
    compiled,
    fresh;
    max_roots=4,
    posteriori_options=(; max_depth=12),
    threading=true,
    ntasks=4,
)
```

Use [Homotopy Graph](graph.md) when you want to inspect vertices and edges as
data structures or supply a custom graph instead of the complete graph.

## Options

| Keyword | Default | Effect |
|:---|:---|:---|
| `max_roots` | `20` | Target number of roots per fiber. Set this explicitly for your problem. |
| `method` | `:posteriori` | Use Rouché tubes, or choose `:direct` for validated steps. |
| `posteriori_options` | `(;)` | [Certification options](../posteriori/certification.md#Options), e.g. `(; max_depth=12)`. |
| `track_options` | `(;)` | [Direct options](../tracking/path-tracking.md#Choosing-a-tracker), e.g. `(; precision=256)`. Each transport must reach `t=1`. |
| `threading` | `false` | Parallelize transports first, then blocks for a single posteriori path. |
| `ntasks` | `Threads.nthreads()` | Maximum workers for this solve. |
| `show_display` | `isinteractive()` | Show the correspondence table in a terminal. |
| `return_result` | `true` | Return the result and diagnostics. With `false` return only the edges. |

If no new correspondences are found in a sweep, the solver stops.
For an incomplete graph, inspect [Results](results.md) before changing
the target count or trying a different graph.

## Live progress

The REPL updates an in-place table of confirmed correspondences.
An edge advances only after certified root matching, once per pair
regardless of direction. Results are registered in source order, so
a slow path may delay the display of later pairs. Large graphs show
the current edge and overall count. Individual path displays stay off.

Set `show_display=false` to disable progress, or `show_display=true`
to opt in for a script running in a terminal. The older `show_progress`
keyword is still accepted; explicit `show_display` takes precedence.

```@docs
solve_monodromy
```

## References

```@bibliography
Pages = [@__FILE__]
```
