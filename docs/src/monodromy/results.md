# Results

`solve_monodromy` returns a `MonodromyResult` by default. It stores the mutated
vertices and edges, success/status metadata, iteration counts, and a summary
of attempted transports. The two quadratic equations from
[Solving Monodromy](solving.md) give a four-sheet example. Here we inspect
the same fields on the two sheets of `x^2 = p`.

```@repl monodromy_results
using CertifiedHomotopyTracking
@variables x p;
compiled = compile_edge_homotopy([x^2 - p], [x], [p]);
vertices = [vertex([1], [1]), vertex([im]), vertex([-1-im])];
result = solve_monodromy(compiled, vertices; max_roots=2)
result.success, result.status
result.iterations, result.stagnant_iterations
length(result.vertices), length(result.edges)
result.diagnostics
```

An edge stores pairs of **indices** into its two vertices' solution lists.
If `(i,j)` occurs in `correspondence12`, then `(j,i)` occurs in
`correspondence21`. In particular, the reverse correspondence does not
require a second successful track.

```@repl monodromy_results
e = result.edges[1]
e.correspondence12
e.correspondence21
length(result)
first(result)
```

```@setup monodromy_results
@assert result.success && length(result) == 3
@assert sort(reverse.(e.correspondence12)) == sort(e.correspondence21)
```

`result.status == :stagnant` means no new correspondences could be added.
It is not evidence that the fiber has fewer roots. In
`result.diagnostics.failures`, a key `(edge_index, forward, root_index)`
identifies the edge, direction and source root. A failure in one direction
may coexist with a complete edge obtained from the other direction.
For next steps see [Troubleshooting](../troubleshooting.md).

```@docs
MonodromyResult
```
